use std::{
    env,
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

fn print_usage() {
    println!("maf2bed v{}", env!("CARGO_PKG_VERSION"));
    println!("Usage: zcat file.maf.gz | maf2bed hg38 | sort -k1,1 -k2,2n | bgzip > out.bed.gz");
    println!(
        "where e.g. hg38 is the name of which ever genome that you want to use as the reference for the BED file (all data lines with hg38.chr1 will turn into a chr1 line in the BED file)"
    );
    exit(0)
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
}

impl Block {
    fn new() -> Self {
        Block {
            has_reference: false,
            chr: Vec::new(),
            start: 0,
            end: 0,
            score: 0.0,
            rows: Vec::new(),
        }
    }

    fn reset(&mut self, score: f64) {
        self.has_reference = false;
        self.chr.clear();
        self.rows.clear();
        self.score = score;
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

fn run(asm: &str) -> io::Result<()> {
    let mut asm_prefix = asm.as_bytes().to_vec();
    asm_prefix.push(b'.');

    let mut reader = BufReader::with_capacity(READ_BUF, io::stdin().lock());
    let mut out = BufWriter::with_capacity(WRITE_BUF, io::stdout().lock());

    let mut block = Block::new();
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
                    block.emit(&mut out, asm, id)?;
                }
                block.reset(parse_score(line));
                open = true;
            }
            _ => {}
        }
    }

    if open {
        id += 1;
        block.emit(&mut out, asm, id)?;
    }
    out.flush()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 1 {
        print_usage()
    }

    let asm = &args[1];
    if asm == "--help" || asm == "-h" {
        print_usage()
    }

    if let Err(e) = run(asm) {
        // `... | maf2bed hg38 | head` closes the pipe on us; that is the user
        // getting what they asked for, not a crash to panic over.
        if e.kind() == ErrorKind::BrokenPipe {
            exit(0)
        }
        eprintln!("maf2bed: {e}");
        exit(1)
    }
}
