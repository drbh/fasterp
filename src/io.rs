//! Input/output handling with compression support
//!
//! This module provides I/O abstraction with automatic compression detection:
//! - `CompressionFormat`: Detect compression from file extension or magic bytes
//! - `open_input()`: Open input with auto-decompression (gzip support)
//! - `OutputWriter`: Wrapper for `BufWriter` with optional compression
//! - `open_output()`: Open output with optional compression
//!
//! Note: This module requires the `native` feature. URLs and S3 also need `remote`.

use crate::gzip::Gzip;
use anyhow::{bail, Context, Result};
use flate2::bufread::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use gzp::par::compress::{ParCompress, ParCompressBuilder};
use gzp::ZWriter;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use zstd::stream::read::Decoder as ZstdDecoder;
use zstd::stream::write::Encoder as ZstdEncoder;

#[cfg(feature = "remote")]
mod s3;
#[cfg(feature = "remote")]
pub use s3::{S3Reader, S3Writer};

/// Check if a path is a URL
fn is_url(path: &str) -> bool {
    path.starts_with("http://") || path.starts_with("https://")
}

/// Check if a path is an S3 URI
pub(crate) fn is_s3_path(path: &str) -> bool {
    path.starts_with("s3://")
}

/// Detect compression format from file extension or magic bytes
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum CompressionFormat {
    None,
    Gzip,
    Zstd,
}

impl CompressionFormat {
    /// Detect from file path
    #[allow(clippy::case_sensitive_file_extension_comparisons)]
    pub(crate) fn from_path(path: &str) -> Self {
        if path == "-" {
            return CompressionFormat::None; // stdin/stdout defaults to uncompressed
        }

        // path_lower is already lowercased, so comparison is case-insensitive
        let path_lower = path.to_lowercase();
        if path_lower.ends_with(".gz")
            || path_lower.ends_with(".gzip")
            || path_lower.ends_with(".bgz")
            || path_lower.ends_with(".bgzf")
        {
            CompressionFormat::Gzip
        } else if path_lower.ends_with(".zst") || path_lower.ends_with(".zstd") {
            CompressionFormat::Zstd
        } else {
            CompressionFormat::None
        }
    }

    /// Detect from magic bytes (for future auto-detection)
    #[allow(dead_code)]
    pub(crate) fn from_magic_bytes(bytes: &[u8]) -> Option<Self> {
        if bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b {
            Some(CompressionFormat::Gzip)
        } else if bytes.starts_with(&[0x28, 0xb5, 0x2f, 0xfd]) {
            Some(CompressionFormat::Zstd)
        } else {
            None
        }
    }
}

/// Bounded decompression for regular local files. Paired inputs can decode concurrently.
struct PrefetchInput {
    receiver: Option<crossbeam_channel::Receiver<std::io::Result<Vec<u8>>>>,
    recycle: crossbeam_channel::Sender<Vec<u8>>,
    worker: Option<std::thread::JoinHandle<()>>,
    buffer: Vec<u8>,
    position: usize,
    finished: bool,
    /// Gzip members whose CRC32 and length are checked here, on the consumer
    /// thread, rather than on the decoding thread: `(crc, isize, bytes)` for
    /// each member, sent before the member's last buffer.
    trailers: Option<crossbeam_channel::Receiver<Trailer>>,
    trailer: Option<Trailer>,
    hasher: libdeflater::Crc,
    hashed: u64,
}

/// A member's CRC32, ISIZE and decompressed length.
type Trailer = (u32, u32, u64);

impl PrefetchInput {
    /// Read gzip input ahead on a worker thread, which inflates members one
    /// at a time without crossing a member end in a buffer. This side checks
    /// each member's CRC32 and length, keeping that work off the thread the
    /// pipeline waits on.
    fn new_gzip(input: BufReader<Box<dyn Read + Send>>) -> Self {
        let (sender, receiver) = crossbeam_channel::bounded(2);
        let (recycle, reused) = crossbeam_channel::bounded::<Vec<u8>>(2);
        let (trailer_tx, trailer_rx) = crossbeam_channel::unbounded::<Trailer>();
        let worker = std::thread::spawn(move || {
            if let Err(e) = inflate_members(input, &sender, &reused, &trailer_tx) {
                let _ = sender.send(Err(e));
            }
        });
        Self {
            receiver: Some(receiver),
            recycle,
            worker: Some(worker),
            buffer: Vec::new(),
            position: 0,
            finished: false,
            trailers: Some(trailer_rx),
            trailer: None,
            hasher: libdeflater::Crc::new(),
            hashed: 0,
        }
    }

    /// Hash a buffer of gzip input and verify the member's trailer once all
    /// of its bytes are in. Buffers never cross a member end, and the worker
    /// sends a member's trailer before its last buffer, so it is waiting by
    /// the time that buffer arrives.
    fn hash(&mut self, buffer: &[u8]) -> std::io::Result<()> {
        let Some(trailers) = &self.trailers else {
            return Ok(());
        };
        let bad = |m: &str| std::io::Error::new(std::io::ErrorKind::InvalidData, m.to_string());
        if buffer.is_empty() {
            // End of input: nothing may be left unverified.
            return if self.hashed == 0 && self.trailer.is_none() {
                Ok(())
            } else {
                Err(bad("corrupt gzip stream: missing member trailer"))
            };
        }
        self.hasher.update(buffer);
        self.hashed += buffer.len() as u64;
        if self.trailer.is_none() {
            self.trailer = trailers.try_recv().ok();
        }
        match self.trailer {
            Some((crc, isize, bytes)) if self.hashed == bytes => {
                let hasher = std::mem::replace(&mut self.hasher, libdeflater::Crc::new());
                self.hashed = 0;
                self.trailer = None;
                if hasher.sum() != crc || bytes as u32 != isize {
                    return Err(bad("corrupt gzip stream does not have a matching checksum"));
                }
                Ok(())
            }
            Some((_, _, bytes)) if self.hashed > bytes => Err(bad("corrupt gzip stream")),
            _ => Ok(()),
        }
    }
}

/// Gzip input read ahead and checked member by member, as local files that
/// cannot be split are read.
pub(crate) fn read_gzip_ahead(input: BufReader<Box<dyn Read + Send>>) -> Box<dyn BufRead + Send> {
    Box::new(PrefetchInput::new_gzip(input))
}

/// Bytes per buffer of decompressed gzip input.
const BUFFER: usize = 1024 * 1024;

/// Inflate gzip members from `input`, sending buffers that never cross a
/// member end and, before each member's last buffer, its trailer values. An
/// empty buffer marks the end of input.
fn inflate_members(
    input: BufReader<Box<dyn Read + Send>>,
    sender: &crossbeam_channel::Sender<std::io::Result<Vec<u8>>>,
    reused: &crossbeam_channel::Receiver<Vec<u8>>,
    trailers: &crossbeam_channel::Sender<Trailer>,
) -> std::io::Result<()> {
    let bad = |m: &str| std::io::Error::new(std::io::ErrorKind::InvalidData, m.to_string());
    let mut input = crate::pgzip::Carry::new(input);
    let mut regions = crate::pgzip::ExactRegions::new();
    loop {
        // Member header (RFC 1952). At a clean end of input, stop.
        let mut header = [0u8; 10];
        let first = input.fill_buf()?;
        if first.is_empty() {
            break;
        }
        input.read_exact(&mut header)?;
        // Reserved flag bits must be zero.
        if header[0] != 0x1f || header[1] != 0x8b || header[2] != 8 || header[3] & 0xe0 != 0 {
            return Err(bad("invalid gzip header"));
        }
        // The optional header CRC covers every header byte before it.
        let mut header_crc = crc32fast::Hasher::new();
        header_crc.update(&header);
        let flags = header[3];
        if flags & 0x04 != 0 {
            let mut len = [0u8; 2];
            input.read_exact(&mut len)?;
            let mut extra = vec![0u8; u16::from_le_bytes(len) as usize];
            input.read_exact(&mut extra)?;
            header_crc.update(&len);
            header_crc.update(&extra);
        }
        for flag in [0x08, 0x10] {
            if flags & flag != 0 {
                let mut text = Vec::new();
                input.read_until(0, &mut text)?;
                if text.last() != Some(&0) {
                    return Err(bad("invalid gzip header"));
                }
                header_crc.update(&text);
            }
        }
        if flags & 0x02 != 0 {
            let mut crc = [0u8; 2];
            input.read_exact(&mut crc)?;
            if u16::from_le_bytes(crc) != header_crc.finalize() as u16 {
                return Err(bad("invalid gzip header checksum"));
            }
        }
        // Deflate stream, in exact regions.
        regions.start();
        let mut member_bytes = 0u64;
        // One buffer is held back until the next read shows whether it is
        // the member's last, which must follow the trailer.
        let mut held: Option<Vec<u8>> = None;
        loop {
            let mut buffer = reused.try_recv().unwrap_or_default();
            let ended = regions.next(&mut input, &mut buffer)?;
            member_bytes += buffer.len() as u64;
            if !buffer.is_empty() {
                if let Some(full) = held.replace(buffer) {
                    if sender.send(Ok(full)).is_err() {
                        return Ok(());
                    }
                }
            }
            if ended {
                break;
            }
        }
        let mut trailer = [0u8; 8];
        input.read_exact(&mut trailer)?;
        let crc = u32::from_le_bytes(trailer[..4].try_into().unwrap());
        let isize = u32::from_le_bytes(trailer[4..].try_into().unwrap());
        if member_bytes == 0 {
            // No buffer carries this member: check it here.
            if crc != 0 || isize != 0 {
                return Err(bad("corrupt gzip stream does not have a matching checksum"));
            }
        } else if trailers.send((crc, isize, member_bytes)).is_err() {
            return Ok(());
        }
        if let Some(last) = held {
            if sender.send(Ok(last)).is_err() {
                return Ok(());
            }
        }
    }
    let _ = sender.send(Ok(Vec::new()));
    Ok(())
}

/// The total size of the gzip member starting at `data`, from a size subfield
/// in its extra field (fasterp's `FP`, or BGZF's `BC`), or `None` when it has
/// none. Needs the member's first 12 bytes plus its extra field.
fn indexed_member_size(data: &[u8]) -> Option<usize> {
    if data.len() < 12 || data[..3] != [0x1f, 0x8b, 8] || data[3] & 4 == 0 {
        return None;
    }
    let xlen = usize::from(u16::from_le_bytes([data[10], data[11]]));
    let mut extra = data.get(12..12 + xlen)?;
    while extra.len() >= 4 {
        let len = usize::from(u16::from_le_bytes([extra[2], extra[3]]));
        let field = extra.get(4..4 + len)?;
        match (&extra[..2], len) {
            (id, 4) if id == crate::gzip::MEMBER_SIZE_ID => {
                return Some(u32::from_le_bytes(field.try_into().unwrap()) as usize)
            }
            (b"BC", 2) => return Some(usize::from(u16::from_le_bytes([field[0], field[1]])) + 1),
            _ => extra = &extra[4 + len..],
        }
    }
    None
}

enum MemberJob {
    /// Whole gzip members, back to back, and their total decompressed size.
    Members(Vec<u8>, usize),
    /// Bytes already decompressed by the sequential fallback.
    Plain(Vec<u8>),
    /// A read or decode error, delivered in order.
    Failed(std::io::Error),
}

/// Decompress a gzip file whose members record their sizes on `threads`
/// threads with libdeflate, sending output in order on `sender`. From the
/// first member without a size it falls back to the sequential decoder.
fn decompress_members(
    mut file: File,
    threads: usize,
    sender: crossbeam_channel::Sender<std::io::Result<Vec<u8>>>,
) {
    use std::collections::BTreeMap;
    const JOB_BYTES: usize = 1024 * 1024;
    let (jobs, queue) = crossbeam_channel::bounded::<(usize, MemberJob)>(threads * 2);
    let (done, results) =
        crossbeam_channel::bounded::<(usize, std::io::Result<Vec<u8>>)>(threads * 2);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let (queue, done) = (queue.clone(), done.clone());
            scope.spawn(move || {
                let mut decompressor = libdeflater::Decompressor::new();
                for (seq, job) in queue {
                    let result = match job {
                        MemberJob::Plain(bytes) => Ok(bytes),
                        MemberJob::Failed(error) => Err(error),
                        MemberJob::Members(bytes, size) => {
                            let mut out = vec![0; size];
                            let mut at = 0;
                            let mut written = 0;
                            let mut result = Ok(());
                            while at < bytes.len() {
                                let total = indexed_member_size(&bytes[at..]).unwrap();
                                let member = &bytes[at..at + total];
                                let isize =
                                    u32::from_le_bytes(member[total - 4..].try_into().unwrap())
                                        as usize;
                                match decompressor
                                    .gzip_decompress(member, &mut out[written..written + isize])
                                {
                                    Ok(n) if n == isize => written += n,
                                    other => {
                                        result = Err(std::io::Error::new(
                                            std::io::ErrorKind::InvalidData,
                                            format!("Corrupt gzip member: {other:?}"),
                                        ));
                                        break;
                                    }
                                }
                                at += total;
                            }
                            result.map(|()| out)
                        }
                    };
                    if done.send((seq, result)).is_err() {
                        break;
                    }
                }
            });
        }
        drop((queue, done));
        // Split the file into jobs of whole members.
        scope.spawn(move || {
            let mut buffer: Vec<u8> = Vec::new();
            let mut start = 0;
            let mut eof = false;
            let mut seq = 0;
            let mut fill =
                |buffer: &mut Vec<u8>, start: &mut usize, need: usize| -> std::io::Result<bool> {
                    while buffer.len() - *start < need {
                        if *start > 0 {
                            buffer.drain(..*start);
                            *start = 0;
                        }
                        let old = buffer.len();
                        buffer.resize(old + (8 << 20).max(need), 0);
                        let n = loop {
                            match file.read(&mut buffer[old..]) {
                                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                                other => break other?,
                            }
                        };
                        buffer.truncate(old + n);
                        if n == 0 {
                            return Ok(false);
                        }
                    }
                    Ok(true)
                };
            loop {
                let mut job = Vec::new();
                let mut size = 0;
                let mut fallback = false;
                while size < JOB_BYTES {
                    // Header, extra field and trailer of the next member.
                    match fill(&mut buffer, &mut start, 12) {
                        Ok(true) => {}
                        Ok(false) => {
                            eof = buffer.len() == start;
                            fallback = !eof;
                            break;
                        }
                        Err(e) => {
                            let _ = jobs.send((seq, MemberJob::Failed(e)));
                            return;
                        }
                    }
                    let xlen =
                        usize::from(u16::from_le_bytes([buffer[start + 10], buffer[start + 11]]));
                    if !matches!(fill(&mut buffer, &mut start, 12 + xlen), Ok(true)) {
                        fallback = true;
                        break;
                    }
                    let Some(total) =
                        indexed_member_size(&buffer[start..]).filter(|&t| t >= 18 + 10)
                    else {
                        fallback = true;
                        break;
                    };
                    if !matches!(fill(&mut buffer, &mut start, total), Ok(true)) {
                        fallback = true;
                        break;
                    }
                    let isize = u32::from_le_bytes(
                        buffer[start + total - 4..start + total].try_into().unwrap(),
                    );
                    job.extend_from_slice(&buffer[start..start + total]);
                    size += isize as usize;
                    start += total;
                }
                if !job.is_empty() {
                    if jobs.send((seq, MemberJob::Members(job, size))).is_err() {
                        return;
                    }
                    seq += 1;
                }
                if fallback {
                    // Decode the rest sequentially, exactly as MultiGzDecoder would.
                    let rest = std::io::Cursor::new(buffer.split_off(start)).chain(file);
                    let mut decoder = MultiGzDecoder::new(BufReader::with_capacity(1 << 20, rest));
                    loop {
                        let mut chunk = vec![0; JOB_BYTES];
                        let mut filled = 0;
                        while filled < chunk.len() {
                            match decoder.read(&mut chunk[filled..]) {
                                Ok(0) => break,
                                Ok(n) => filled += n,
                                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                                Err(e) => {
                                    let _ = jobs.send((seq, MemberJob::Failed(e)));
                                    return;
                                }
                            }
                        }
                        chunk.truncate(filled);
                        if filled == 0 || jobs.send((seq, MemberJob::Plain(chunk))).is_err() {
                            return;
                        }
                        seq += 1;
                    }
                }
                if eof {
                    return;
                }
            }
        });
        // Deliver in order.
        let mut pending = BTreeMap::new();
        let mut next = 0;
        for (seq, result) in results {
            pending.insert(seq, result);
            while let Some(result) = pending.remove(&next) {
                let failed = result.is_err();
                if sender.send(result).is_err() || failed {
                    return;
                }
                next += 1;
            }
        }
        let _ = sender.send(Ok(Vec::new()));
    });
}

impl BufRead for PrefetchInput {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        if self.position == self.buffer.len() && !self.finished {
            let next = self.receiver.as_ref().unwrap().recv().map_err(|_| {
                std::io::Error::other("Decompression worker stopped before end of stream")
            })??;
            self.hash(&next)?;
            let old = std::mem::replace(&mut self.buffer, next);
            let _ = self.recycle.try_send(old);
            self.position = 0;
            self.finished = self.buffer.is_empty();
        }
        Ok(&self.buffer[self.position..])
    }

    fn consume(&mut self, amount: usize) {
        self.position = (self.position + amount).min(self.buffer.len());
    }
}

impl Read for PrefetchInput {
    fn read(&mut self, output: &mut [u8]) -> std::io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        let available = self.fill_buf()?;
        let count = output.len().min(available.len());
        output[..count].copy_from_slice(&available[..count]);
        self.consume(count);
        Ok(count)
    }
}

impl Drop for PrefetchInput {
    fn drop(&mut self) {
        // Disconnect first: a reader stopped by --reads_to_process or an output
        // failure must not wait on a decompressor blocked in send(). Only regular
        // local files use this wrapper, so the underlying read can finish.
        drop(self.receiver.take());
        if let Some(worker) = self.worker.take() {
            let _ = worker.join();
        }
    }
}

/// Open input file, URL, S3, or stdin with automatic decompression.
/// Inputs that share the parallel decoding threads, or 0 when large
/// single-member gzip inputs are decoded sequentially.
static SPLIT_DECODING: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// Decode the large single-member gzip inputs opened from now on in parallel
/// regions (`pgzip`), sharing the decoding threads between `inputs` of them,
/// or by one sequential decoder each when `inputs` is 0.
///
/// `compressing` says the run also compresses its output. Compression then
/// sets the pace, not decoding, and regions half the size decode just as
/// fast for the run while holding about 100 MB less.
pub(crate) fn set_split_decoding(inputs: usize, compressing: bool) {
    SPLIT_DECODING.store(inputs, std::sync::atomic::Ordering::Relaxed);
    SPLIT_REGION_SHARES.store(
        inputs * (1 + usize::from(compressing)),
        std::sync::atomic::Ordering::Relaxed,
    );
}

/// How many parts a decoding region's normal size is divided into.
static SPLIT_REGION_SHARES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

pub(crate) fn split_region_shares() -> usize {
    SPLIT_REGION_SHARES.load(std::sync::atomic::Ordering::Relaxed)
}

pub(crate) fn split_decoding_inputs() -> usize {
    SPLIT_DECODING.load(std::sync::atomic::Ordering::Relaxed)
}

/// Decoding threads for each of `inputs` inputs. Two inputs with the full
/// count each were slower than sharing it, and held more regions in memory.
fn split_decoding_threads(cpus: usize, inputs: usize) -> usize {
    cpus.div_ceil(2).clamp(2, 8).div_ceil(inputs.max(1)).max(2)
}

/// Compressed bytes per region when tests force parallel decoding, or 0.
static FORCED_SPLIT_REGION: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// Decode every single-member gzip input in parallel, whatever its size or
/// the run, in regions of `region` compressed bytes; 0 restores the normal
/// choice. For tests, so that small inputs cross many regions.
pub(crate) fn force_split_decoding(region: usize) {
    FORCED_SPLIT_REGION.store(region, std::sync::atomic::Ordering::Relaxed);
}

pub(crate) fn forced_split_region() -> usize {
    FORCED_SPLIT_REGION.load(std::sync::atomic::Ordering::Relaxed)
}

/// Whether `path` is a local gzip file whose first records have binned
/// qualities, judged from its first 256 KiB.
pub(crate) fn binned_gzip_input(path: &str) -> bool {
    let Ok(file) = File::open(path) else {
        return false;
    };
    let mut head = Vec::with_capacity(256 << 10);
    let decoder = MultiGzDecoder::new(BufReader::new(file));
    if decoder.take(256 << 10).read_to_end(&mut head).is_err() {
        return false;
    }
    crate::fqdeflate::kind(&head).is_some_and(|kind| kind.binned)
}

#[cfg(feature = "remote")]
fn open_remote(path: &str) -> Result<Box<dyn Read + Send>> {
    if is_s3_path(path) {
        return Ok(Box::new(S3Reader::new(path)?));
    }
    let response = ureq::get(path)
        .call()
        .with_context(|| format!("Failed to open URL: {path}"))?;
    Ok(response.into_reader())
}

#[cfg(not(feature = "remote"))]
fn open_remote(path: &str) -> Result<Box<dyn Read + Send>> {
    bail!("This build has no remote support (feature `remote`): {path}")
}

pub(crate) fn open_input(path: &str) -> Result<Box<dyn BufRead + Send>> {
    let raw: Box<dyn Read + Send> = if path == "-" || path == "/dev/stdin" {
        Box::new(std::io::stdin())
    } else if is_s3_path(path) || is_url(path) {
        open_remote(path)?
    } else {
        Box::new(File::open(path).with_context(|| format!("Failed to open input file: {path}"))?)
    };
    let mut buffered = buffer_input(raw)?;
    let format = CompressionFormat::from_magic_bytes(buffered.fill_buf()?)
        .unwrap_or_else(|| CompressionFormat::from_path(path));
    match format {
        CompressionFormat::Gzip => {
            // Reuse the compressed-input buffer instead of adding the read
            // decoder's smaller internal buffer and an extra copy.
            let local = std::fs::metadata(path).is_ok_and(|m| m.is_file());
            if local && indexed_member_size(buffered.fill_buf()?).is_some() {
                // Members record their sizes: decompress them in parallel.
                drop(buffered);
                let file = File::open(path)?;
                let threads = num_cpus::get().div_ceil(4).clamp(1, 4);
                let (sender, receiver) = crossbeam_channel::bounded(2);
                let (recycle, _) = crossbeam_channel::bounded::<Vec<u8>>(1);
                let worker = std::thread::spawn(move || decompress_members(file, threads, sender));
                return Ok(Box::new(PrefetchInput {
                    receiver: Some(receiver),
                    recycle,
                    worker: Some(worker),
                    buffer: Vec::new(),
                    position: 0,
                    finished: false,
                    trailers: None,
                    trailer: None,
                    hasher: libdeflater::Crc::new(),
                    hashed: 0,
                }));
            }
            let inputs = split_decoding_inputs();
            let split = forced_split_region() > 0
                || inputs > 0
                    && std::fs::metadata(path).is_ok_and(|m| crate::pgzip::worth_it(m.len()));
            if local && split {
                // One large member: decode regions of it in parallel.
                drop(buffered);
                let threads = split_decoding_threads(num_cpus::get(), inputs);
                let (sender, receiver) = crossbeam_channel::bounded(crate::pgzip::OUTPUT_DEPTH);
                // Finished buffers go back to the decoder for reuse; the
                // channel holds every buffer that can exist, so none is freed.
                let (recycle, returned) = crossbeam_channel::bounded::<Vec<u8>>(
                    crate::pgzip::output_buffers(threads + 2),
                );
                let pool = (recycle.clone(), returned);
                let path = path.to_string();
                let worker = std::thread::spawn(move || {
                    crate::pgzip::decompress(&path, threads, sender, pool)
                });
                return Ok(Box::new(PrefetchInput {
                    receiver: Some(receiver),
                    recycle,
                    worker: Some(worker),
                    buffer: Vec::new(),
                    position: 0,
                    finished: false,
                    trailers: None,
                    trailer: None,
                    hasher: libdeflater::Crc::new(),
                    hashed: 0,
                }));
            }
            if local {
                Ok(Box::new(PrefetchInput::new_gzip(buffered)))
            } else {
                let decoder = MultiGzDecoder::new(buffered);
                Ok(Box::new(BufReader::with_capacity(1024 * 1024, decoder)))
            }
        }
        CompressionFormat::Zstd => Ok(Box::new(BufReader::with_capacity(
            1024 * 1024,
            ZstdDecoder::new(buffered)?,
        ))),
        CompressionFormat::None => Ok(Box::new(buffered)),
    }
}

fn buffer_input(raw: Box<dyn Read + Send>) -> std::io::Result<BufReader<Box<dyn Read + Send>>> {
    let mut buffered = BufReader::with_capacity(1024 * 1024, raw);
    let available = buffered.fill_buf()?.len();
    if available > 0 && available < 4 {
        // A pipe may return only part of the compression magic. Preserve that
        // prefix and obtain enough bytes to detect gzip/zstd before parsing it.
        // Ordinary file reads keep the existing buffer without this wrapper.
        let mut prefix = Vec::with_capacity(4);
        Read::by_ref(&mut buffered)
            .take(4)
            .read_to_end(&mut prefix)?;
        buffered = BufReader::with_capacity(
            1024 * 1024,
            Box::new(std::io::Cursor::new(prefix).chain(buffered)),
        );
    }
    Ok(buffered)
}

#[cfg(test)]
mod input_tests {
    use super::*;

    #[test]
    fn zstd_output_from_several_threads_is_one_standard_stream() {
        let data: Vec<u8> = (0..6_000_000u32)
            .map(|i| b"ACGTN@+!IJ\n"[(i.wrapping_mul(2654435761) >> 27) as usize % 11])
            .collect();
        let temp = tempfile::TempDir::new().unwrap();
        for threads in [1, 4] {
            let path = temp.path().join(format!("out{threads}.fq.zst"));
            let mut writer =
                open_output_with_threads(path.to_str().unwrap(), Some(3), true, threads).unwrap();
            for block in data.chunks(70_001) {
                writer.write_all(block).unwrap();
            }
            writer.finish().unwrap();
            let decoded = zstd::stream::decode_all(File::open(&path).unwrap()).unwrap();
            assert!(decoded == data, "{threads} threads");
        }
    }

    #[test]
    fn paired_inputs_share_the_decoding_threads() {
        for (cpus, one, two) in [(1, 2, 2), (4, 2, 2), (8, 4, 2), (14, 7, 4), (32, 8, 4)] {
            assert_eq!(split_decoding_threads(cpus, 1), one);
            assert_eq!(split_decoding_threads(cpus, 2), two);
            // Tests can force parallel decoding while it is otherwise off.
            assert_eq!(split_decoding_threads(cpus, 0), one);
        }
    }

    fn read_all(path: &std::path::Path) -> std::io::Result<Vec<u8>> {
        let mut out = Vec::new();
        open_input(path.to_str().unwrap())
            .map_err(std::io::Error::other)?
            .read_to_end(&mut out)?;
        Ok(out)
    }

    /// fasterp's own gzip output, written with the parallel compressor.
    fn fasterp_gzip(data: &[u8]) -> Vec<u8> {
        let file = tempfile::NamedTempFile::new().unwrap();
        let mut writer = ParCompressBuilder::<Gzip>::new()
            .num_threads(3)
            .unwrap()
            .from_writer(file.reopen().unwrap());
        writer.write_all(data).unwrap();
        writer.finish().unwrap();
        std::fs::read(file.path()).unwrap()
    }

    fn plain_gzip(data: &[u8]) -> Vec<u8> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::new(6));
        encoder.write_all(data).unwrap();
        encoder.finish().unwrap()
    }

    /// A BGZF member: `BC` subfield holding the member size minus one.
    fn bgzf_member(data: &[u8]) -> Vec<u8> {
        let plain = plain_gzip(data);
        let total = plain.len() + 8;
        let mut out = plain[..3].to_vec();
        out.push(plain[3] | 4);
        out.extend_from_slice(&plain[4..10]);
        out.extend_from_slice(&6u16.to_le_bytes());
        out.extend_from_slice(b"BC");
        out.extend_from_slice(&2u16.to_le_bytes());
        out.extend_from_slice(&((total - 1) as u16).to_le_bytes());
        out.extend_from_slice(&plain[10..]);
        out
    }

    #[test]
    fn sized_members_decompress_in_parallel_and_in_order() {
        let data: Vec<u8> = (0..5_000_000u32)
            .map(|i| b"ACGTN\n@+"[(i.wrapping_mul(2654435761) >> 29) as usize])
            .collect();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("in.fq.gz");
        let ours = fasterp_gzip(&data);
        assert!(
            indexed_member_size(&ours).is_some(),
            "output records member sizes"
        );
        for (name, bytes, expected) in [
            ("fasterp", ours.clone(), data.clone()),
            // Sized members, then a member without a size: the rest is read
            // sequentially.
            (
                "mixed",
                [ours.clone(), plain_gzip(b"tail\n"), fasterp_gzip(b"more\n")].concat(),
                [&data[..], b"tail\n", b"more\n"].concat(),
            ),
            (
                "bgzf",
                data.chunks(60_000).flat_map(bgzf_member).collect(),
                data.clone(),
            ),
            ("empty", fasterp_gzip(b""), Vec::new()),
        ] {
            std::fs::write(&path, &bytes).unwrap();
            assert_eq!(read_all(&path).unwrap(), expected, "{name}");
        }
        // A corrupt member and a truncated file are errors, not short output.
        let mut corrupt = ours.clone();
        let middle = corrupt.len() / 2;
        corrupt[middle] ^= 0xff;
        std::fs::write(&path, &corrupt).unwrap();
        assert!(read_all(&path).is_err(), "corrupt member");
        std::fs::write(&path, &ours[..ours.len() - 100]).unwrap();
        assert!(read_all(&path).is_err(), "truncated file");
    }

    #[test]
    fn sequential_members_check_every_trailer() {
        // Member ends at, just before and just after the decoder's 1 MiB
        // buffer size, plus an empty member, all checked against their CRC.
        let sizes = [BUFFER, 2 * BUFFER, BUFFER - 1, BUFFER + 1, 0, 1, 3 * BUFFER];
        let parts: Vec<Vec<u8>> = sizes
            .iter()
            .enumerate()
            .map(|(m, &n)| (0..n).map(|i| b"ACGT\n"[(i * 7 + m) % 5]).collect())
            .collect();
        let members: Vec<Vec<u8>> = parts.iter().map(|p| plain_gzip(p)).collect();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("in.fq.gz");
        std::fs::write(&path, members.concat()).unwrap();
        assert!(read_all(&path).unwrap() == parts.concat());
        for bad in 0..members.len() {
            let mut corrupt = members.clone();
            let crc = corrupt[bad].len() - 8;
            corrupt[bad][crc] ^= 1;
            std::fs::write(&path, corrupt.concat()).unwrap();
            assert!(read_all(&path).is_err(), "bad CRC in member {bad}");
        }
    }

    #[test]
    fn gzip_headers_are_checked_like_zlib() {
        // Found by fuzzing: reserved flag bits and the optional header CRC
        // were ignored, so damaged headers were accepted.
        let data = b"@r\nACGT\n+\nFFFF\n".repeat(1000);
        let plain = plain_gzip(&data);
        let with_flags = |flags: u8, crc: Option<u16>| {
            let mut out = plain[..10].to_vec();
            out[3] = flags;
            let crc = crc.unwrap_or(crc32fast::hash(&out) as u16);
            out.extend_from_slice(&crc.to_le_bytes());
            out.extend_from_slice(&plain[10..]);
            out
        };
        let good = with_flags(2, None);
        let bad_crc = with_flags(2, Some(crc32fast::hash(&good[..10]) as u16 ^ 1));
        let mut reserved = plain.clone();
        reserved[3] = 0x20;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("in.fq.gz");
        for (name, bytes, ok) in [
            ("header crc", &good, true),
            ("bad header crc", &bad_crc, false),
            ("reserved flag", &reserved, false),
        ] {
            std::fs::write(&path, bytes).unwrap();
            assert_eq!(read_all(&path).is_ok(), ok, "{name}, sequential");
            assert_eq!(
                crate::testing::pgzip(bytes, 1024, 2).is_ok(),
                ok,
                "{name}, parallel"
            );
            if ok {
                assert!(read_all(&path).unwrap() == data);
            }
        }
    }

    struct Fragmented(std::io::Cursor<Vec<u8>>);
    impl Read for Fragmented {
        fn read(&mut self, bytes: &mut [u8]) -> std::io::Result<usize> {
            let count = bytes.len().min(1);
            self.0.read(&mut bytes[..count])
        }
    }

    #[test]
    fn compression_magic_survives_one_byte_reads() {
        let data = b"@read\nACGT\n+\nIIII\n";
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(data).unwrap();
        let gzip = encoder.finish().unwrap();
        let zstd = zstd::stream::encode_all(&data[..], 1).unwrap();
        for (encoded, expected) in [
            (gzip, CompressionFormat::Gzip),
            (zstd, CompressionFormat::Zstd),
        ] {
            let mut input =
                buffer_input(Box::new(Fragmented(std::io::Cursor::new(encoded)))).unwrap();
            assert_eq!(
                CompressionFormat::from_magic_bytes(input.fill_buf().unwrap()),
                Some(expected)
            );
            let mut decoded = Vec::new();
            if expected == CompressionFormat::Gzip {
                MultiGzDecoder::new(input)
                    .read_to_end(&mut decoded)
                    .unwrap();
            } else {
                ZstdDecoder::new(input)
                    .unwrap()
                    .read_to_end(&mut decoded)
                    .unwrap();
            }
            assert_eq!(decoded, data);
        }
    }

    #[test]
    fn short_uncompressed_inputs_are_not_lost() {
        for len in 0..=4 {
            let data = b"@abc"[..len].to_vec();
            let mut input =
                buffer_input(Box::new(Fragmented(std::io::Cursor::new(data.clone())))).unwrap();
            let mut actual = Vec::new();
            input.read_to_end(&mut actual).unwrap();
            assert_eq!(actual, data);
        }
    }
}

/// Wrapper for output writer that ensures proper cleanup
pub enum OutputWriter {
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzEncoder<File>>),
    Zstd(BufWriter<ZstdEncoder<'static, File>>),
    ParGzip(ParCompress<Gzip>),
    Stdout(BufWriter<std::io::Stdout>),
    #[cfg(feature = "remote")]
    S3Plain(S3Writer),
    #[cfg(feature = "remote")]
    S3Gzip(BufWriter<GzEncoder<S3Writer>>),
    #[cfg(feature = "remote")]
    S3Zstd(BufWriter<ZstdEncoder<'static, S3Writer>>),
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            OutputWriter::Plain(w) => w.write(buf),
            OutputWriter::Gzip(w) => w.write(buf),
            OutputWriter::Zstd(w) => w.write(buf),
            OutputWriter::ParGzip(w) => w.write(buf),
            OutputWriter::Stdout(w) => w.write(buf),
            #[cfg(feature = "remote")]
            OutputWriter::S3Plain(w) => w.write(buf),
            #[cfg(feature = "remote")]
            OutputWriter::S3Gzip(w) => w.write(buf),
            #[cfg(feature = "remote")]
            OutputWriter::S3Zstd(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            OutputWriter::Plain(w) => w.flush(),
            OutputWriter::Gzip(w) => w.flush(),
            OutputWriter::Zstd(w) => w.flush(),
            OutputWriter::ParGzip(w) => w.flush(),
            OutputWriter::Stdout(w) => w.flush(),
            #[cfg(feature = "remote")]
            OutputWriter::S3Plain(w) => w.flush(),
            #[cfg(feature = "remote")]
            OutputWriter::S3Gzip(w) => w.flush(),
            #[cfg(feature = "remote")]
            OutputWriter::S3Zstd(w) => w.flush(),
        }
    }
}

impl OutputWriter {
    /// Finish writing and ensure gzip encoder is properly finalized
    pub fn finish(self) -> Result<()> {
        match self {
            OutputWriter::Plain(mut w) => {
                w.flush()?;
                Ok(())
            }
            OutputWriter::Gzip(mut w) => {
                w.flush()?;
                let encoder = w.into_inner().context("Failed to finish gzip writer")?;
                encoder.finish().context("Failed to finish gzip encoding")?;
                Ok(())
            }
            OutputWriter::Zstd(mut w) => {
                w.flush()?;
                let encoder = w.into_inner().map_err(|e| anyhow::anyhow!("{}", e))?;
                encoder.finish()?;
                Ok(())
            }
            OutputWriter::ParGzip(mut w) => {
                // MUST call finish() before ParCompress goes out of scope
                w.flush().context("Failed to flush parallel gzip writer")?;
                w.finish()
                    .context("Failed to finish parallel gzip compression")?;
                Ok(())
            }
            OutputWriter::Stdout(mut w) => {
                w.flush()?;
                Ok(())
            }
            #[cfg(feature = "remote")]
            OutputWriter::S3Plain(w) => {
                w.finish().context("Failed to finish S3 upload")?;
                Ok(())
            }
            #[cfg(feature = "remote")]
            OutputWriter::S3Gzip(mut w) => {
                w.flush()?;
                let encoder = w.into_inner().map_err(|e| {
                    anyhow::anyhow!("Failed to finish gzip writer for S3: {}", e.error())
                })?;
                let s3_writer = encoder
                    .finish()
                    .context("Failed to finish gzip encoding for S3")?;
                s3_writer.finish().context("Failed to finish S3 upload")?;
                Ok(())
            }
            #[cfg(feature = "remote")]
            OutputWriter::S3Zstd(mut w) => {
                w.flush()?;
                let encoder = w.into_inner().map_err(|e| {
                    anyhow::anyhow!("Failed to finish zstd writer for S3: {}", e.error())
                })?;
                let s3_writer = encoder.finish()?;
                s3_writer.finish().context("Failed to finish S3 upload")?;
                Ok(())
            }
        }
    }
}

/// Open output file, S3, or stdout with optional compression
pub(crate) use crate::gzip::threads_per_output;

pub(crate) fn create_file(path: &str) -> Result<Box<dyn Write>> {
    Ok(Box::new(File::create(path)?))
}

pub(crate) fn read_to_string(path: &str) -> Result<String> {
    Ok(std::fs::read_to_string(path)?)
}

pub(crate) fn write_file(path: &str, data: &[u8]) -> Result<()> {
    Ok(std::fs::write(path, data)?)
}

pub(crate) fn open_output(
    path: &str,
    compression_level: Option<u32>,
    parallel: bool,
) -> Result<OutputWriter> {
    open_output_with_threads(
        path,
        compression_level,
        parallel,
        crate::gzip::threads_per_output(1),
    )
}

#[cfg(feature = "remote")]
fn open_s3_output(path: &str, compression_level: Option<u32>) -> Result<OutputWriter> {
    let s3_writer = S3Writer::new(path)?;
    let format = CompressionFormat::from_path(path);

    match format {
        CompressionFormat::Gzip => {
            let level = compression_level.unwrap_or(6);
            let compression = Compression::new(level);
            let encoder = GzEncoder::new(s3_writer, compression);
            let writer = BufWriter::with_capacity(16 * 1024 * 1024, encoder);
            Ok(OutputWriter::S3Gzip(writer))
        }
        CompressionFormat::Zstd => {
            // Zstd supports levels 1-22, default is 3
            let level = compression_level.unwrap_or(3).clamp(1, 22) as i32;
            let encoder = ZstdEncoder::new(s3_writer, level)?;
            let writer = BufWriter::with_capacity(16 * 1024 * 1024, encoder);
            Ok(OutputWriter::S3Zstd(writer))
        }
        CompressionFormat::None => Ok(OutputWriter::S3Plain(s3_writer)),
    }
}

#[cfg(not(feature = "remote"))]
fn open_s3_output(path: &str, _compression_level: Option<u32>) -> Result<OutputWriter> {
    bail!("This build has no remote support (feature `remote`): {path}")
}

pub(crate) fn open_output_with_threads(
    path: &str,
    compression_level: Option<u32>,
    parallel: bool,
    compression_threads: usize,
) -> Result<OutputWriter> {
    if path == "-" {
        // Write to stdout
        let stdout = std::io::stdout();
        // Bound pipeline latency and detect a closed consumer promptly. Packed
        // worker output still writes large contiguous slices through this buffer.
        let writer = BufWriter::with_capacity(256 * 1024, stdout);
        Ok(OutputWriter::Stdout(writer))
    } else if is_s3_path(path) {
        open_s3_output(path, compression_level)
    } else {
        // Create file and detect compression
        let file = File::create(path).context(format!("Failed to create output file: {path}"))?;
        let format = CompressionFormat::from_path(path);

        match format {
            CompressionFormat::Gzip => {
                let level = compression_level.unwrap_or(6); // Default to level 6

                if parallel {
                    let compressor = ParCompressBuilder::<Gzip>::new()
                        .compression_level(gzp::Compression::new(level))
                        .num_threads(compression_threads)
                        .context("Failed to set number of threads for parallel compression")?
                        .from_writer(file);
                    Ok(OutputWriter::ParGzip(compressor))
                } else {
                    // Use standard single-threaded
                    let compression = Compression::new(level);
                    let encoder = GzEncoder::new(file, compression);
                    let writer = BufWriter::with_capacity(16 * 1024 * 1024, encoder);
                    Ok(OutputWriter::Gzip(writer))
                }
            }
            CompressionFormat::Zstd => {
                // Zstd supports levels 1-22, default is 3
                let level = compression_level.unwrap_or(3).clamp(1, 22) as i32;
                let mut encoder = ZstdEncoder::new(file, level)?;
                if parallel && compression_threads > 1 {
                    // zstd splits the input into jobs and compresses them on
                    // its own workers; the output is still one standard frame.
                    encoder.multithread(compression_threads as u32)?;
                }
                let writer = BufWriter::with_capacity(16 * 1024 * 1024, encoder);
                Ok(OutputWriter::Zstd(writer))
            }
            CompressionFormat::None => {
                let writer = BufWriter::with_capacity(16 * 1024 * 1024, file);
                Ok(OutputWriter::Plain(writer))
            }
        }
    }
}
