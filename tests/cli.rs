use std::io::Write;
use std::process::{Command, Stdio};

fn run(maf: &str, asm: &str) -> String {
    let mut child = Command::new(env!("CARGO_BIN_EXE_maf2bed"))
        .arg(asm)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .expect("spawn maf2bed");
    child
        .stdin
        .as_mut()
        .expect("stdin")
        .write_all(maf.as_bytes())
        .expect("write maf");
    let out = child.wait_with_output().expect("run maf2bed");
    assert!(out.status.success());
    String::from_utf8(out.stdout).expect("utf8")
}

const TWO_BLOCKS: &str = "\
##maf version=1
a score=100
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
s mm39.chr2 500 10 - 181755017 ACGT-CGTAC

a score=55
s hg38.chr1 200 8 + 248956422 TTTTGGGG
s mm39.chr2 700 8 - 181755017 TTTTGGGG
";

/// Every row of a block is packed into column 6 as
/// `src:start:size:strand:srcSize:text`, and columns 1-3 are the reference
/// row's own interval. This is the shape MafTabixAdapter parses.
#[test]
fn packs_each_block_onto_one_line() {
    let out = run(TWO_BLOCKS, "hg38");
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(
        lines[0],
        "chr1\t100\t110\thg38_1\t100\thg38.chr1:100:10:+:248956422:ACGTACGTAC,\
         mm39.chr2:500:10:-:181755017:ACGT-CGTAC"
    );
}

/// Each block carries its own `a score=`, not the next block's. Reading the
/// score at the `a` line that *opens* a block while printing the block it
/// *closes* shifted every score by one.
#[test]
fn score_belongs_to_its_own_block() {
    let out = run(TWO_BLOCKS, "hg38");
    let scores: Vec<&str> = out.lines().map(|l| l.split('\t').nth(4).unwrap()).collect();
    assert_eq!(scores, vec!["100", "55"]);
}

/// A block that never mentions the reference assembly has no interval to be
/// placed at, so it is skipped. It used to inherit the previous block's
/// coordinates and emit a second line there.
#[test]
fn skips_blocks_without_the_reference() {
    let maf = "\
##maf version=1
a score=100
s hg38.chr1 100 10 + 248956422 ACGTACGTAC

a score=77
s panTro6.chr1 900 8 + 100000 TTTTGGGG

a score=55
s hg38.chr1 200 8 + 248956422 CCCCAAAA
";
    let out = run(maf, "hg38");
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 2);
    assert!(lines[0].starts_with("chr1\t100\t110\t"));
    assert!(lines[1].starts_with("chr1\t200\t208\t"));
    assert!(!out.contains("panTro6"));
}

/// A block with no score, or a score that does not parse, is worth 0 rather
/// than a panic.
#[test]
fn tolerates_a_missing_score() {
    let maf = "\
##maf version=1
a
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
";
    let out = run(maf, "hg38");
    assert_eq!(out.lines().next().unwrap().split('\t').nth(4), Some("0"));
}
