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

fn field(line: &str, n: usize) -> &str {
    line.split('\t').nth(n).unwrap()
}

/// An `a` line carries any number of `key=value` pairs in any order, so
/// `score=` is not necessarily the first one. Matching the literal prefix
/// `a score=` scored every such block 0.
#[test]
fn finds_the_score_wherever_it_sits_on_the_a_line() {
    let maf = "\
a pass=2 score=1234
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
";
    assert_eq!(field(run(maf, "hg38").lines().next().unwrap(), 4), "1234");
}

/// Coordinates are 64-bit. Parsing them as `i32` silently dropped every block
/// past 2.1Gb -- reachable on assemblies with very large chromosomes, and
/// worse, it dropped them rather than reporting anything.
#[test]
fn handles_coordinates_past_two_gigabases() {
    let maf = "\
a score=1
s hg38.chr1 2200000000 10 + 3000000000 ACGTACGTAC
";
    let line = run(maf, "hg38").lines().next().unwrap().to_string();
    assert_eq!(field(&line, 1), "2200000000");
    assert_eq!(field(&line, 2), "2200000010");
}

/// The score is parsed as `f64`. `f32` has ~7 significant digits, so a large
/// score came back out as a different number.
#[test]
fn keeps_large_scores_exact() {
    let maf = "\
a score=123456789
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
";
    assert_eq!(
        field(run(maf, "hg38").lines().next().unwrap(), 4),
        "123456789"
    );
}

/// A `-` row's start is measured on the reverse complement of the source, so
/// the forward interval is `srcSize - start - size` .. `srcSize - start`.
/// Using the raw start put the block at the wrong locus entirely.
#[test]
fn flips_a_reverse_strand_reference_row_to_forward_coordinates() {
    let maf = "\
a score=1
s hg38.chr1 100 10 - 1000 ACGTACGTAC
";
    let line = run(maf, "hg38").lines().next().unwrap().to_string();
    assert_eq!(field(&line, 1), "890");
    assert_eq!(field(&line, 2), "900");
    // Column 6 still reports the row exactly as the MAF had it.
    assert!(line.contains("hg38.chr1:100:10:-:1000:"));
}

/// With `--dupeMode all` a block can hold several rows of the reference
/// assembly. The first is the primary copy; taking the last placed the block
/// at an arbitrary paralog.
#[test]
fn places_a_duplicated_block_at_its_first_reference_row() {
    let maf = "\
a score=1
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
s mm39.chr2 5 10 + 900 ACGTACGTAC
s hg38.chr7 9000 10 + 159345973 ACGTACGTAC
";
    let line = run(maf, "hg38").lines().next().unwrap().to_string();
    assert!(line.starts_with("chr1\t100\t110\t"));
    // Both reference rows are still carried in column 6.
    assert!(line.contains("hg38.chr7:9000:10:"));
}

/// UCSC pads the columns of an `s` line so they line up, so fields are not
/// separated by exactly one space.
#[test]
fn tolerates_padded_columns() {
    let maf = "\
a score=9
s hg38.chr1     100  10 + 248956422 ACGTACGTAC
";
    assert_eq!(
        run(maf, "hg38").lines().next().unwrap(),
        "chr1\t100\t110\thg38_1\t9\thg38.chr1:100:10:+:248956422:ACGTACGTAC"
    );
}

/// `i`, `e` and `q` lines are metadata, not alignment rows, and must not land
/// in column 6.
#[test]
fn ignores_non_alignment_rows() {
    let maf = "\
a score=1
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
i hg38.chr1 N 0 C 0
e mm39.chr2 500 0 + 181755017 I
q hg38.chr1 99999999999999999999
s mm39.chr2 500 10 - 181755017 ACGT-CGTAC
";
    let out = run(maf, "hg38");
    assert_eq!(
        out.lines().next().unwrap(),
        "chr1\t100\t110\thg38_1\t1\thg38.chr1:100:10:+:248956422:ACGTACGTAC,\
         mm39.chr2:500:10:-:181755017:ACGT-CGTAC"
    );
}
