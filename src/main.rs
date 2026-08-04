use std::{env, io, process::exit};

fn print_usage() {
    println!("maf2bed v{}", env!("CARGO_PKG_VERSION"));
    println!("Usage: zcat file.maf.gz | maf2bed hg38 | sort -k1,1 -k2,2n | bgzip > out.bed.gz");
    println!(
        "where e.g. hg38 is the name of which ever genome that you want to use as the reference for the BED file (all data lines with hg38.chr1 will turn into a chr1 line in the BED file)"
    );
    exit(0)
}

/// One alignment block, accumulated until the next `a` line (or EOF) closes it.
struct Block {
    /// Reference interval, from the `s` row whose src starts with `<asm>.`.
    /// `None` until such a row is seen, so a block that never mentions the
    /// reference is skipped rather than emitted at the previous block's
    /// coordinates.
    reference: Option<(String, i32, i32)>,
    score: f32,
    rows: Vec<String>,
}

impl Block {
    fn new(score: f32) -> Self {
        Block {
            reference: None,
            score,
            rows: Vec::new(),
        }
    }

    fn emit(&self, asm: &str, id: usize) {
        if let Some((chr, start, end)) = &self.reference {
            println!(
                "{}\t{}\t{}\t{}_{}\t{}\t{}",
                chr,
                start,
                end,
                asm,
                id,
                self.score,
                self.rows.join(",")
            );
        }
    }
}

/// `a score=5334.0` -> 5334.0. A block with no score, or an unparseable one,
/// scores 0 rather than aborting the run.
fn parse_score(line: &str) -> f32 {
    line.strip_prefix("a score=")
        .and_then(|s| s.split_ascii_whitespace().next())
        .and_then(|s| s.parse().ok())
        .unwrap_or(0.0)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() == 1 {
        print_usage()
    }

    let asm = &args[1];
    if asm.eq("--help") {
        print_usage()
    }
    let check_asm_str = format!("{}.", asm);

    let mut block: Option<Block> = None;
    let mut id = 0;

    for line in io::stdin().lines() {
        let s = line.unwrap();
        if s.starts_with('s') {
            let Some(block) = block.as_mut() else { continue };
            let r: Vec<&str> = s.split_ascii_whitespace().collect();
            if r.len() < 7 {
                continue;
            }
            if let Some(stripped) = r[1].strip_prefix(&check_asm_str) {
                if let (Ok(start), Ok(len)) = (r[2].parse::<i32>(), r[3].parse::<i32>()) {
                    block.reference = Some((stripped.to_string(), start, start + len));
                }
            }
            block.rows.push(r[1..].join(":"))
        } else if s.starts_with('a') {
            // Close the previous block before adopting this line's score, so a
            // block is emitted with its own score rather than its successor's.
            if let Some(prev) = block.take() {
                id += 1;
                prev.emit(asm, id);
            }
            block = Some(Block::new(parse_score(&s)));
        }
    }

    if let Some(last) = block.take() {
        id += 1;
        last.emit(asm, id);
    }
}
