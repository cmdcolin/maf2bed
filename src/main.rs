use std::{
    collections::HashMap,
    env,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, ErrorKind, Write},
    process::exit,
    str,
};

/// Big enough that `BufReader` bypasses its own buffer and reads straight from
/// the fd, so a 1GB MAF costs thousands of `read`s rather than hundreds of
/// thousands of 8KB ones.
const READ_BUF: usize = 1 << 18;
/// `io::stdout()` is a `LineWriter`, so it flushes on every `\n`. Wrapping it
/// in a `BufWriter` batches whole blocks into one `write`.
const WRITE_BUF: usize = 1 << 18;

fn print_usage() -> ! {
    println!("maf2bed v{}", env!("CARGO_PKG_VERSION"));
    println!("Usage: zcat file.maf.gz | maf2bed hg38 | sort -k1,1 -k2,2n | bgzip > out.bed.gz");
    println!(
        "where e.g. hg38 is the name of which ever genome that you want to use as the reference for the BED file (all data lines with hg38.chr1 will turn into a chr1 line in the BED file)"
    );
    println!();
    println!("Options:");
    println!(
        "  --summary <file>     also write a per-species summary BED, for the MafTabixAdapter"
    );
    println!("                       `summaryAdapter` slot (the track's zoom-out tier). Sort,");
    println!("                       bgzip and tabix it the same way as the main output.");
    println!("  --summary-only       write only that file, not the alignment BED on stdout.");
    println!("                       Needs --summary. Saves producing output you are about to");
    println!("                       discard; it is not faster than redirecting stdout.");
    println!(
        "  --merge-gap <n>      join a species' consecutive blocks into one summary run across"
    );
    println!("                       gaps up to n reference bases (default {DEFAULT_MERGE_GAP})");
    exit(0)
}

fn usage_error(msg: &str) -> ! {
    eprintln!("maf2bed: {msg}");
    exit(1)
}

/// Default `--merge-gap`. A species' consecutive alignment blocks are joined
/// into one summary run across gaps up to this many reference bases, matching
/// UCSC `hgLoadMafSummary -mergeGap=500`.
///
/// Merging is what makes the summary a *tier* rather than a second copy of the
/// index. One row per block per species is only ~5x smaller than the alignment
/// (the row count multiplies by the species count as fast as dropping the
/// sequence shrinks it); merged runs are three orders smaller, which is what
/// lets a whole-chromosome view resolve without downloading every base.
const DEFAULT_MERGE_GAP: u64 = 500;

/// One species' open summary run, extended block by block until a gap, a
/// backwards jump or a new contig closes it.
struct Run {
    chr: Vec<u8>,
    start: u64,
    end: u64,
    /// Reference bases where both this species and the reference have a real
    /// base, and the count of those that match — a length-weighted percent
    /// identity once the run closes.
    classifiable: u64,
    matching: u64,
    /// The last block counted into this run.
    block: u64,
}

/// Accumulates per-species runs across blocks and writes them out as they
/// close. One entry per species, so memory is bounded by the alignment's depth
/// rather than its length.
struct Summary {
    out: BufWriter<File>,
    runs: HashMap<Vec<u8>, Run>,
    merge_gap: u64,
    /// Blocks pushed so far, the current one included.
    blocks: u64,
}

impl Summary {
    fn create(path: &str, merge_gap: u64) -> io::Result<Self> {
        let mut out = BufWriter::with_capacity(WRITE_BUF, File::create(path)?);
        // Named columns, so `BedTabixAdapter` picks them up with no
        // `columnNames` config: it parses names off the `#` header when the
        // slot is unset, and tabix's bed preset skips `#` lines. `chrom` /
        // `chromStart` / `chromEnd` are the names its BED parser strips in
        // favor of the tabix-supplied coordinates.
        writeln!(out, "#chrom\tchromStart\tchromEnd\tsrc\tscore")?;
        Ok(Summary {
            out,
            runs: HashMap::new(),
            merge_gap,
            blocks: 0,
        })
    }

    fn flush_run(out: &mut BufWriter<File>, src: &[u8], run: &Run) -> io::Result<()> {
        out.write_all(&run.chr)?;
        out.write_all(b"\t")?;
        write!(out, "{}\t{}\t", run.start, run.end)?;
        out.write_all(src)?;
        // 0..1, which is the range the display's `summaryBarAlpha` shades over.
        // A run with nothing classifiable (all gap against the reference) still
        // means "present", so it scores 0 rather than being dropped.
        let score = if run.classifiable == 0 {
            0.0
        } else {
            run.matching as f64 / run.classifiable as f64
        };
        writeln!(out, "\t{score:.3}")
    }

    /// Extend this species' run with one block, or close the old one and start
    /// a new one where they cannot be joined. A block counts once per species:
    /// its later copies of a duplicated segment are ignored.
    fn add(
        &mut self,
        src: &[u8],
        chr: &[u8],
        start: u64,
        end: u64,
        classifiable: u64,
        matching: u64,
    ) -> io::Result<()> {
        if let Some(run) = self.runs.get_mut(src) {
            if run.block == self.blocks {
                return Ok(());
            }
            run.block = self.blocks;
            // A backwards jump means the input was not reference-sorted, which
            // maf2bed does not require; closing the run rather than widening it
            // keeps every emitted interval one the alignment actually covers.
            let joinable = run.chr == chr && start >= run.end && start - run.end <= self.merge_gap;
            if joinable {
                run.end = end;
                run.classifiable += classifiable;
                run.matching += matching;
                return Ok(());
            }
            Self::flush_run(&mut self.out, src, run)?;
            run.chr.clear();
            run.chr.extend_from_slice(chr);
            run.start = start;
            run.end = end;
            run.classifiable = classifiable;
            run.matching = matching;
            return Ok(());
        }
        self.runs.insert(
            src.to_vec(),
            Run {
                chr: chr.to_vec(),
                start,
                end,
                classifiable,
                matching,
                block: self.blocks,
            },
        );
        Ok(())
    }

    fn finish(mut self) -> io::Result<()> {
        // Sorted by species so the tail is deterministic; the file still needs
        // the same coordinate `sort` the main BED does.
        let mut srcs: Vec<&Vec<u8>> = self.runs.keys().collect();
        srcs.sort_unstable();
        for src in srcs {
            Self::flush_run(&mut self.out, src, &self.runs[src])?;
        }
        self.out.flush()
    }
}

/// a RefSeq (`NC_000001.11`) or GenBank (`CM000663.2`, `JAHKSE010000001.1`)
/// accession with its version, in the shapes the browser's
/// `VERSIONED_ACCESSION_REGEX` lists
fn is_versioned_accession(src: &[u8]) -> bool {
    let Some(dot) = src.iter().position(|&b| b == b'.') else {
        return false;
    };
    let (accession, version) = (&src[..dot], &src[dot + 1..]);
    let letters = accession
        .iter()
        .take_while(|b| b.is_ascii_uppercase())
        .count();
    let (refseq, digits) = match accession[letters..].strip_prefix(b"_") {
        Some(digits) => (true, digits),
        None => (false, &accession[letters..]),
    };
    let all_digits = |s: &[u8]| !s.is_empty() && s.iter().all(|b| b.is_ascii_digit());
    all_digits(version)
        && all_digits(digits)
        && match (refseq, letters, digits.len()) {
            (true, 2..=3, n) => n >= 4,
            (false, 1, 5) | (false, 2, 6 | 8) | (false, 4..=6, 8..=10) => true,
            _ => false,
        }
}

/// The sample id inside a MAF `genome.sequence` source token.
///
/// This has to agree exactly with the browser's `parseAssemblyAndChr`, because
/// the summary's `src` column is matched against the track's row names by
/// equality and a row that doesn't match is dropped **silently** — a summary
/// keyed on `hg38.chr1` where the rows are named `hg38` renders as no bars at
/// all rather than as an error. It is also the contract UCSC's `bigMafSummary`
/// already follows, whose src is the bare db name.
///
///   - PanSN `sample#haplotype#contig`: `sample#haplotype` (`sample#contig`:
///     `sample`), dots or not
///   - a bare versioned accession, `NC_000001.11`: the whole token
///   - no dot: the whole token
///   - one dot: everything before it
///   - two or more dots with an all-digit middle segment: through the second
///     dot, so the haplotype-suffixed `Species1.1.chr3` keeps its `Species1.1`
///     rather than discovering as `Species1`
///   - otherwise: everything before the first dot
fn sample_id(src: &[u8]) -> &[u8] {
    let mut hashes = src.iter().enumerate().filter(|(_, &b)| b == b'#');
    if let Some((first, _)) = hashes.next() {
        return &src[..hashes.next().map_or(first, |(second, _)| second)];
    }
    if is_versioned_accession(src) {
        return src;
    }
    let Some(first) = src.iter().position(|&b| b == b'.') else {
        return src;
    };
    let Some(second) = src[first + 1..].iter().position(|&b| b == b'.') else {
        return &src[..first];
    };
    let second = first + 1 + second;
    let middle = &src[first + 1..second];
    if !middle.is_empty() && middle.iter().all(|b| b.is_ascii_digit()) {
        &src[..second]
    } else {
        &src[..first]
    }
}

/// Reference bases this row shares with the reference row, and how many of them
/// match. Mirrors the browser's own rule (`IdentityColumns.accumulate`): a
/// column counts when the reference has a real, non-`N` base and this row has a
/// real base, and it matches case-insensitively.
fn identity_counts(ref_text: &[u8], row_text: &[u8]) -> (u64, u64) {
    let mut classifiable = 0;
    let mut matching = 0;
    for (r, s) in ref_text.iter().zip(row_text.iter()) {
        let ru = r & !0x20;
        if *r != b'-' && ru != b'N' && *s != b'-' && *s != b' ' {
            classifiable += 1;
            if s & !0x20 == ru {
                matching += 1;
            }
        }
    }
    (classifiable, matching)
}

/// One alignment block, accumulated until the next `a` line (or EOF) closes it.
/// A single `Block` is reused for the whole run: `reset` clears the buffers but
/// keeps their capacity, so steady state does no allocation at all.
struct Block {
    /// Reference interval, from the *first* `s` row whose src starts with
    /// `<asm>.`. Stays `false` until such a row is seen, so a block that never
    /// mentions the reference is skipped rather than emitted at the previous
    /// block's coordinates.
    has_reference: bool,
    chr: Vec<u8>,
    start: u64,
    end: u64,
    score: f64,
    /// Every row as `src:start:size:strand:srcSize:text`, comma separated.
    rows: Vec<u8>,
    /// `(src_start, src_end, text_start)` into `rows`, one per pushed row.
    /// Recorded only when a summary is being written, so the default path pays
    /// nothing. A row's text ends where the next row's src begins (minus the
    /// `,`), or at the end of `rows` for the last one.
    row_spans: Vec<(usize, usize, usize)>,
    /// Index into `row_spans` of the row that supplied the reference interval —
    /// the one every other row's identity is measured against.
    ref_row: Option<usize>,
    track_spans: bool,
}

impl Block {
    fn new(track_spans: bool) -> Self {
        Block {
            has_reference: false,
            chr: Vec::new(),
            start: 0,
            end: 0,
            score: 0.0,
            rows: Vec::new(),
            row_spans: Vec::new(),
            ref_row: None,
            track_spans,
        }
    }

    fn reset(&mut self, score: f64) {
        self.has_reference = false;
        self.chr.clear();
        self.rows.clear();
        self.row_spans.clear();
        self.ref_row = None;
        self.score = score;
    }

    /// The alignment text of row `i`, which runs to the `,` before the next
    /// row's src.
    fn row_text(&self, i: usize) -> &[u8] {
        let text_start = self.row_spans[i].2;
        let text_end = match self.row_spans.get(i + 1) {
            Some(&(next_src_start, _, _)) => next_src_start - 1,
            None => self.rows.len(),
        };
        &self.rows[text_start..text_end]
    }

    /// Feed every row of this block into the open summary runs. Each row's
    /// interval is the *reference* interval — the summary is indexed on the
    /// reference, like the alignment itself — and its score is its identity to
    /// the reference row across this block.
    fn push_summary(&self, summary: &mut Summary) -> io::Result<()> {
        let (true, Some(ref_row)) = (self.has_reference, self.ref_row) else {
            return Ok(());
        };
        let ref_text = self.row_text(ref_row);
        summary.blocks += 1;
        for i in 0..self.row_spans.len() {
            let (src_start, src_end, _) = self.row_spans[i];
            let (classifiable, matching) = identity_counts(ref_text, self.row_text(i));
            summary.add(
                sample_id(&self.rows[src_start..src_end]),
                &self.chr,
                self.start,
                self.end,
                classifiable,
                matching,
            )?;
        }
        Ok(())
    }

    /// Pack one `s src start size strand srcSize text` row onto the end of
    /// `rows`, and adopt it as the reference interval if it is the block's
    /// first row of the reference assembly.
    fn push_row(&mut self, line: &[u8], asm_prefix: &[u8]) {
        // Only the six leading tokens (`s`, src, start, size, strand, srcSize)
        // need picking apart. The alignment text is whatever follows, and it is
        // the bulk of the file, so it is copied wholesale instead of being
        // scanned for separators a byte at a time.
        let mut fields: [&[u8]; 5] = [b""; 5];
        let mut header = 0..0;
        let mut pos = 0;
        for i in 0..6 {
            while pos < line.len() && line[pos].is_ascii_whitespace() {
                pos += 1;
            }
            let tok_start = pos;
            while pos < line.len() && !line[pos].is_ascii_whitespace() {
                pos += 1;
            }
            if pos == tok_start {
                return; // truncated row: drop it rather than emit a bad column 6
            }
            if i == 1 {
                header.start = tok_start;
            }
            if i >= 1 {
                fields[i - 1] = &line[tok_start..pos];
                header.end = pos;
            }
        }
        let text = line[pos..].trim_ascii();
        if text.is_empty() {
            return;
        }

        if !self.rows.is_empty() {
            self.rows.push(b',');
        }
        let row_start = self.rows.len();
        let widths: usize = fields.iter().map(|f| f.len()).sum();
        if header.len() == widths + 4 {
            // The usual case: the five header fields are separated by exactly
            // one byte each, so they can be copied in one go and the separators
            // overwritten where they land.
            let at = self.rows.len();
            self.rows.extend_from_slice(&line[header]);
            let mut sep = at;
            for f in &fields[..4] {
                sep += f.len();
                self.rows[sep] = b':';
                sep += 1;
            }
        } else {
            // Padded or tab-separated to some other width (UCSC lines up the
            // columns), so fall back to copying field by field.
            for f in &fields[..4] {
                self.rows.extend_from_slice(f);
                self.rows.push(b':');
            }
            self.rows.extend_from_slice(fields[4]);
        }
        self.rows.push(b':');
        self.rows.extend_from_slice(text);

        if self.track_spans {
            self.row_spans.push((
                row_start,
                row_start + fields[0].len(),
                self.rows.len() - text.len(),
            ));
        }

        if self.has_reference {
            return;
        }
        let Some(chr) = fields[0].strip_prefix(asm_prefix) else {
            return;
        };
        let (Some(start), Some(size), Some(src_size)) = (
            parse_u64(fields[1]),
            parse_u64(fields[2]),
            parse_u64(fields[4]),
        ) else {
            return;
        };
        let Some(end) = start.checked_add(size) else {
            return;
        };
        // A `-` row's start is measured on the reverse complement of the
        // source, so it has to be flipped back before it means anything as a
        // BED interval.
        let (start, end) = if fields[3] == b"-" {
            let Some(fwd_start) = src_size.checked_sub(end) else {
                return;
            };
            (fwd_start, src_size - start)
        } else {
            (start, end)
        };

        self.has_reference = true;
        self.ref_row = self.row_spans.len().checked_sub(1);
        self.chr.extend_from_slice(chr);
        self.start = start;
        self.end = end;
    }

    fn emit(&self, out: &mut impl Write, asm: &str, id: u64) -> io::Result<()> {
        if !self.has_reference {
            return Ok(());
        }
        out.write_all(&self.chr)?;
        write!(
            out,
            "\t{}\t{}\t{}_{}\t{}\t",
            self.start, self.end, asm, id, self.score
        )?;
        out.write_all(&self.rows)?;
        out.write_all(b"\n")
    }
}

fn parse_u64(s: &[u8]) -> Option<u64> {
    if s.is_empty() {
        return None;
    }
    let mut n: u64 = 0;
    for &b in s {
        n = n
            .checked_mul(10)?
            .checked_add(b.checked_sub(b'0').filter(|d| *d < 10)? as u64)?;
    }
    Some(n)
}

/// `a score=5334.0` -> 5334.0. The `a` line carries any number of `key=value`
/// pairs in any order, so `score` is searched for rather than assumed to come
/// first. A block with no score, or an unparseable one, scores 0 rather than
/// aborting the run.
fn parse_score(line: &[u8]) -> f64 {
    line.split(u8::is_ascii_whitespace)
        .find_map(|t| t.strip_prefix(b"score="))
        .and_then(|v| str::from_utf8(v).ok())
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.0)
}

fn run(asm: &str, summary_path: Option<&str>, merge_gap: u64, write_bed: bool) -> io::Result<()> {
    let mut asm_prefix = asm.as_bytes().to_vec();
    asm_prefix.push(b'.');

    let mut reader = BufReader::with_capacity(READ_BUF, io::stdin().lock());
    // None under --summary-only. Not a speed lever, and measured rather than
    // assumed: over a 200 MB slice of HPRC v2.1 (5.1 GB of MAF), suppressing
    // the BED runs in the same time as `> /dev/null`, because the cost is
    // parsing rows and counting identity, not writing the output. A block's
    // rows are packed either way — the summary measures identity off that same
    // text.
    let mut out = write_bed.then(|| BufWriter::with_capacity(WRITE_BUF, io::stdout().lock()));

    let mut summary = summary_path
        .map(|p| Summary::create(p, merge_gap))
        .transpose()?;

    let mut block = Block::new(summary.is_some());
    let mut open = false;
    let mut id: u64 = 0;
    let mut buf: Vec<u8> = Vec::with_capacity(4096);

    loop {
        buf.clear();
        if reader.read_until(b'\n', &mut buf)? == 0 {
            break;
        }
        // Bytes rather than `str`, so no UTF-8 validation per line and no
        // `String` allocated per line.
        let mut line = buf.as_slice();
        while let [rest @ .., b'\n' | b'\r'] = line {
            line = rest;
        }

        match line.first() {
            Some(b's') if line.get(1).is_some_and(u8::is_ascii_whitespace) => {
                if open {
                    block.push_row(line, &asm_prefix);
                }
            }
            Some(b'a') if line.get(1).is_none_or(u8::is_ascii_whitespace) => {
                // Close the previous block before adopting this line's score,
                // so a block is emitted with its own score rather than its
                // successor's.
                if open {
                    id += 1;
                    if let Some(out) = out.as_mut() {
                        block.emit(out, asm, id)?;
                    }
                    if let Some(s) = summary.as_mut() {
                        block.push_summary(s)?;
                    }
                }
                block.reset(parse_score(line));
                open = true;
            }
            _ => {}
        }
    }

    if open {
        id += 1;
        if let Some(out) = out.as_mut() {
            block.emit(out, asm, id)?;
        }
        if let Some(s) = summary.as_mut() {
            block.push_summary(s)?;
        }
    }
    if let Some(out) = out.as_mut() {
        out.flush()?;
    }
    if let Some(s) = summary {
        s.finish()?;
    }
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "--help" || a == "-h") {
        print_usage()
    }

    // Hand-rolled rather than a clap dependency: the whole CLI is one
    // positional and two options, and the crate's install story is `cargo
    // install maf2bed` on whatever toolchain the user has.
    let mut asm: Option<&str> = None;
    let mut summary: Option<&str> = None;
    let mut summary_only = false;
    let mut merge_gap = DEFAULT_MERGE_GAP;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--summary" => {
                let Some(v) = args.get(i + 1) else {
                    usage_error("--summary needs a file path")
                };
                summary = Some(v);
                i += 2;
            }
            "--summary-only" => {
                summary_only = true;
                i += 1;
            }
            "--merge-gap" => {
                let Some(v) = args.get(i + 1).and_then(|v| v.parse().ok()) else {
                    usage_error("--merge-gap needs a non-negative integer")
                };
                merge_gap = v;
                i += 2;
            }
            other if other.starts_with("--") => usage_error(&format!("unknown option {other}")),
            other => {
                if asm.is_some() {
                    usage_error("expected one reference assembly name")
                }
                asm = Some(other);
                i += 1;
            }
        }
    }
    let Some(asm) = asm else {
        usage_error("expected a reference assembly name")
    };
    if summary_only && summary.is_none() {
        usage_error("--summary-only needs --summary <file>")
    }

    if let Err(e) = run(asm, summary, merge_gap, !summary_only) {
        // `... | maf2bed hg38 | head` closes the pipe on us; that is the user
        // getting what they asked for, not a crash to panic over.
        if e.kind() == ErrorKind::BrokenPipe {
            exit(0)
        }
        eprintln!("maf2bed: {e}");
        exit(1)
    }
}
