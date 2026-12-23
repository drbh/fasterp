//! Streaming S3 reads and multipart uploads.
use anyhow::{bail, Context, Result};
use aws_sdk_s3::primitives::ByteStream;
use aws_sdk_s3::Client as S3Client;
use std::io::{Read, Write};
use std::sync::Arc;
use tokio::runtime::Runtime;

/// Parse an S3 URI into bucket and key
/// Format: s3://bucket/key/path
fn parse_s3_path(path: &str) -> Result<(String, String)> {
    let path = path.strip_prefix("s3://").context("Invalid S3 path")?;
    let mut parts = path.splitn(2, '/');
    let bucket = parts
        .next()
        .context("Missing bucket in S3 path")?
        .to_string();
    let key = parts.next().context("Missing key in S3 path")?.to_string();

    if bucket.is_empty() {
        bail!("Empty bucket name in S3 path");
    }
    if key.is_empty() {
        bail!("Empty key in S3 path");
    }

    Ok((bucket, key))
}

/// S3 streaming reader that wraps GetObject response
pub struct S3Reader {
    runtime: Arc<Runtime>,
    byte_stream: Option<ByteStream>,
    buffer: Vec<u8>,
    buffer_pos: usize,
}

impl S3Reader {
    /// Create a new S3Reader from an S3 path
    pub fn new(path: &str) -> Result<Self> {
        let (bucket, key) = parse_s3_path(path)?;

        // Create tokio runtime for blocking on async operations
        let runtime = Runtime::new().context("Failed to create tokio runtime")?;

        // Load AWS config and create S3 client
        let config = runtime.block_on(aws_config::load_defaults(
            aws_config::BehaviorVersion::latest(),
        ));

        // Check for custom endpoint (e.g., for Cloudflare R2)
        let client = if let Ok(endpoint) = std::env::var("AWS_ENDPOINT_URL_S3") {
            let s3_config = aws_sdk_s3::config::Builder::from(&config)
                .endpoint_url(&endpoint)
                .force_path_style(true)
                .build();
            S3Client::from_conf(s3_config)
        } else if let Ok(endpoint) = std::env::var("AWS_ENDPOINT_URL") {
            let s3_config = aws_sdk_s3::config::Builder::from(&config)
                .endpoint_url(&endpoint)
                .force_path_style(true)
                .build();
            S3Client::from_conf(s3_config)
        } else {
            S3Client::new(&config)
        };

        // Start GetObject request
        eprintln!("Streaming from s3://{bucket}/{key}...");
        let response = runtime
            .block_on(async { client.get_object().bucket(&bucket).key(&key).send().await })
            .context(format!("Failed to get S3 object: s3://{bucket}/{key}"))?;

        Ok(Self {
            runtime: Arc::new(runtime),
            byte_stream: Some(response.body),
            buffer: Vec::new(),
            buffer_pos: 0,
        })
    }
}

impl Read for S3Reader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        // If we have buffered data, return it first
        if self.buffer_pos < self.buffer.len() {
            let available = self.buffer.len() - self.buffer_pos;
            let to_copy = available.min(buf.len());
            buf[..to_copy]
                .copy_from_slice(&self.buffer[self.buffer_pos..self.buffer_pos + to_copy]);
            self.buffer_pos += to_copy;
            return Ok(to_copy);
        }

        // Get next chunk from S3 stream
        let byte_stream = match self.byte_stream.as_mut() {
            Some(stream) => stream,
            None => return Ok(0), // Stream exhausted
        };

        let chunk = self
            .runtime
            .block_on(async { byte_stream.try_next().await })
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e.to_string()))?;

        match chunk {
            Some(data) => {
                // Store chunk in buffer
                self.buffer = data.to_vec();
                self.buffer_pos = 0;

                let to_copy = self.buffer.len().min(buf.len());
                buf[..to_copy].copy_from_slice(&self.buffer[..to_copy]);
                self.buffer_pos = to_copy;
                Ok(to_copy)
            }
            None => {
                // Stream exhausted
                self.byte_stream = None;
                Ok(0)
            }
        }
    }
}

// S3Reader is Send because it owns all its data
unsafe impl Send for S3Reader {}

/// S3 streaming writer using multipart upload
pub struct S3Writer {
    runtime: Arc<Runtime>,
    client: S3Client,
    bucket: String,
    key: String,
    upload_id: String,
    buffer: Vec<u8>,
    part_number: i32,
    completed_parts: Vec<aws_sdk_s3::types::CompletedPart>,
    min_part_size: usize, // Minimum part size for multipart upload (5MB)
}

impl S3Writer {
    /// Create a new S3Writer for streaming uploads
    pub fn new(path: &str) -> Result<Self> {
        let (bucket, key) = parse_s3_path(path)?;

        // Create tokio runtime
        let runtime = Runtime::new().context("Failed to create tokio runtime")?;

        // Load AWS config and create S3 client
        let config = runtime.block_on(aws_config::load_defaults(
            aws_config::BehaviorVersion::latest(),
        ));

        // Check for custom endpoint (e.g., for Cloudflare R2)
        let client = if let Ok(endpoint) = std::env::var("AWS_ENDPOINT_URL_S3") {
            let s3_config = aws_sdk_s3::config::Builder::from(&config)
                .endpoint_url(&endpoint)
                .force_path_style(true)
                .build();
            S3Client::from_conf(s3_config)
        } else if let Ok(endpoint) = std::env::var("AWS_ENDPOINT_URL") {
            let s3_config = aws_sdk_s3::config::Builder::from(&config)
                .endpoint_url(&endpoint)
                .force_path_style(true)
                .build();
            S3Client::from_conf(s3_config)
        } else {
            S3Client::new(&config)
        };

        // Start multipart upload
        eprintln!("Starting multipart upload to s3://{bucket}/{key}...");
        let create_response = runtime
            .block_on(async {
                client
                    .create_multipart_upload()
                    .bucket(&bucket)
                    .key(&key)
                    .send()
                    .await
            })
            .context(format!(
                "Failed to create multipart upload: s3://{bucket}/{key}"
            ))?;

        let upload_id = create_response
            .upload_id()
            .context("No upload ID returned")?
            .to_string();

        Ok(Self {
            runtime: Arc::new(runtime),
            client,
            bucket,
            key,
            upload_id,
            buffer: Vec::with_capacity(8 * 1024 * 1024), // 8MB initial capacity
            part_number: 1,
            completed_parts: Vec::new(),
            min_part_size: 5 * 1024 * 1024, // 5MB minimum for S3
        })
    }

    /// Upload buffered data as a part
    /// If `force` is true, upload whatever is in the buffer (for final part)
    /// Otherwise, only upload if buffer has exactly min_part_size bytes
    fn upload_part(&mut self, force: bool) -> std::io::Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }

        // For non-final parts, only upload when we have exactly min_part_size
        // This ensures all non-trailing parts have the same size (R2 requirement)
        if !force && self.buffer.len() < self.min_part_size {
            return Ok(());
        }

        let data = if force {
            // Final part - take everything
            std::mem::take(&mut self.buffer)
        } else {
            // Take exactly min_part_size bytes, keep the rest
            let remaining = self.buffer.split_off(self.min_part_size);
            std::mem::replace(&mut self.buffer, remaining)
        };

        let part_number = self.part_number;

        let response = self
            .runtime
            .block_on(async {
                self.client
                    .upload_part()
                    .bucket(&self.bucket)
                    .key(&self.key)
                    .upload_id(&self.upload_id)
                    .part_number(part_number)
                    .body(ByteStream::from(data))
                    .send()
                    .await
            })
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e.to_string()))?;

        let e_tag = response.e_tag().unwrap_or_default().to_string();

        let completed_part = aws_sdk_s3::types::CompletedPart::builder()
            .part_number(part_number)
            .e_tag(e_tag)
            .build();

        self.completed_parts.push(completed_part);
        self.part_number += 1;

        Ok(())
    }

    /// Complete the multipart upload
    pub fn finish(mut self) -> Result<()> {
        // Upload any remaining data (force=true for final part)
        if !self.buffer.is_empty() {
            self.upload_part(true)
                .context("Failed to upload final part")?;
        }

        // Complete multipart upload
        let completed_upload = aws_sdk_s3::types::CompletedMultipartUpload::builder()
            .set_parts(Some(self.completed_parts.clone()))
            .build();

        self.runtime
            .block_on(async {
                self.client
                    .complete_multipart_upload()
                    .bucket(&self.bucket)
                    .key(&self.key)
                    .upload_id(&self.upload_id)
                    .multipart_upload(completed_upload)
                    .send()
                    .await
            })
            .context(format!(
                "Failed to complete multipart upload: s3://{}/{}",
                self.bucket, self.key
            ))?;

        eprintln!("Upload completed: s3://{}/{}", self.bucket, self.key);

        Ok(())
    }
}

impl Write for S3Writer {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.buffer.extend_from_slice(buf);

        // Upload parts while buffer has enough data
        // Each part will be exactly min_part_size bytes
        while self.buffer.len() >= self.min_part_size {
            self.upload_part(false)?;
        }

        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        // Don't upload on flush - wait until buffer is full or finish is called
        Ok(())
    }
}

// S3Writer is Send because it owns all its data
unsafe impl Send for S3Writer {}
