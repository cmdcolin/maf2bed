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

// ---------------------------------------------------------------------------
// --summary: the zoom-out tier
// ---------------------------------------------------------------------------

/// Run with `--summary`, returning the summary file's contents. The main BED
/// still goes to stdout and is discarded here.
fn run_summary(maf: &str, asm: &str, extra: &[&str]) -> String {
    run_summary_capturing(maf, asm, extra).1
}

/// As `run_summary`, but keeping stdout too — what `--summary-only` is about.
fn run_summary_capturing(maf: &str, asm: &str, extra: &[&str]) -> (String, String) {
    // A counter, not a hash of the inputs: two tests legitimately run the same
    // MAF with the same flags, and sharing a path let one delete the directory
    // the other was still reading.
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!(
        "maf2bed-summary-{}-{}",
        std::process::id(),
        N.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).expect("create tmpdir");
    let path = dir.join("summary.bed");
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_maf2bed"));
    cmd.arg(asm).arg("--summary").arg(&path).args(extra);
    let mut child = cmd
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
    let summary = std::fs::read_to_string(&path).expect("read summary");
    std::fs::remove_dir_all(&dir).ok();
    (String::from_utf8(out.stdout).expect("utf8"), summary)
}

const ADJACENT: &str = "\
a score=100
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
s mm39.chr2 500 10 - 181755017 ACGT-CGTAC

a score=55
s hg38.chr1 200 8 + 248956422 TTTTGGGG
s mm39.chr2 700 8 - 181755017 TTTTCCCC
";

/// The header names the columns, which is what lets JBrowse's BedTabixAdapter
/// read the file with no `columnNames` config: it parses names off the `#` line
/// when the slot is unset, and its BED parser drops `chrom`/`chromStart`/
/// `chromEnd` in favor of the tabix-supplied coordinates.
#[test]
fn summary_names_its_columns() {
    let out = run_summary(ADJACENT, "hg38", &[]);
    assert_eq!(
        out.lines().next().unwrap(),
        "#chrom\tchromStart\tchromEnd\tsrc\tscore"
    );
}

/// Merging consecutive blocks is what makes this a tier rather than a second
/// copy of the alignment index: one row per block per species multiplies the
/// row count by the species count as fast as dropping the sequence shrinks it.
#[test]
fn summary_merges_a_species_consecutive_blocks() {
    let out = run_summary(ADJACENT, "hg38", &[]);
    let rows: Vec<&str> = out.lines().skip(1).collect();
    // one run per species, spanning both blocks (gap 90 <= the 500 default)
    assert_eq!(rows.len(), 2);
    assert!(rows.contains(&"chr1\t100\t208\thg38\t1.000"));
    // mm39: 9/9 in the first block (one gap column), 4/8 in the second
    assert!(rows.contains(&"chr1\t100\t208\tmm39\t0.765"));
}

#[test]
fn summary_breaks_a_run_past_the_merge_gap() {
    let out = run_summary(ADJACENT, "hg38", &["--merge-gap", "10"]);
    let rows: Vec<&str> = out.lines().skip(1).collect();
    // gap of 90 now exceeds the threshold, so each block stands alone
    assert_eq!(rows.len(), 4);
    assert!(rows.contains(&"chr1\t100\t110\thg38\t1.000"));
    assert!(rows.contains(&"chr1\t200\t208\thg38\t1.000"));
}

/// `src` is matched against the track's row names by equality, and an unmatched
/// row is dropped silently — so this has to agree with the browser's
/// `parseAssemblyAndChr`, haplotype-suffix case included.
#[test]
fn summary_keys_rows_by_sample_id_not_the_full_src() {
    let maf = "\
a score=1
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
s Species1.1.chr3 900 10 + 100000 AAAAAAAAAA
s mm10.chr1.random 5 10 + 100000 ACGTACGTAC
s noDots 10 10 + 1000 ACGTACGTAC
";
    let out = run_summary(maf, "hg38", &[]);
    let srcs: Vec<&str> = out
        .lines()
        .skip(1)
        .map(|l| l.split('\t').nth(3).unwrap())
        .collect();
    // sorted by src on flush
    assert_eq!(srcs, ["Species1.1", "hg38", "mm10", "noDots"]);
}

/// PanSN's row is `sample#haplotype`, whatever dots the contig has.
#[test]
fn summary_keys_pansn_rows_by_sample_and_haplotype() {
    let maf = "\
a score=1
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
s HG002#1#JAHKSE010000001.1 5 10 + 100000 ACGTACGTAC
s K12#chr 5 10 + 100000 ACGTACGTAC
";
    let out = run_summary(maf, "hg38", &[]);
    let srcs: Vec<&str> = out.lines().skip(1).map(|l| field(l, 3)).collect();
    assert_eq!(srcs, ["HG002#1", "K12", "hg38"]);
}

/// A bare accession's `.<digits>` is its version, not a contig. `NA12878` is a
/// sample id, two letters and five digits, a shape no accession has.
#[test]
fn summary_keeps_the_version_of_a_bare_accession() {
    let maf = "\
a score=1
s hg38.chr1 100 10 + 248956422 ACGTACGTAC
s NC_000002.12 5 10 + 100000 ACGTACGTAC
s CM000663.2 5 10 + 100000 ACGTACGTAC
s JAHKSE010000001.1 5 10 + 100000 ACGTACGTAC
s NA12878.2 5 10 + 100000 ACGTACGTAC
s NC_000003.12.x 5 10 + 100000 ACGTACGTAC
";
    let out = run_summary(maf, "hg38", &[]);
    let srcs: Vec<&str> = out.lines().skip(1).map(|l| field(l, 3)).collect();
    assert_eq!(
        srcs,
        [
            "CM000663.2",
            "JAHKSE010000001.1",
            "NA12878",
            "NC_000002.12",
            "NC_000003.12",
            "hg38"
        ]
    );
}

/// A duplicated segment gives a species several rows in a block. The first is
/// the one the browser draws on the species' row, and counting the others
/// closed its run at every such block, leaving overlapping rows.
#[test]
fn summary_counts_a_species_once_per_block() {
    let maf = "\
a score=1
s hg38.chr1 100 4 + 1000 ACGT
s mm39.chr2 0 4 + 1000 ACGT
s mm39.chr7 50 4 + 1000 TTTT

a score=1
s hg38.chr1 104 4 + 1000 ACGT
s mm39.chr2 4 4 + 1000 ACGT
s mm39.chr7 54 4 + 1000 TTTT
";
    let out = run_summary(maf, "hg38", &[]);
    let rows: Vec<&str> = out.lines().skip(1).collect();
    assert_eq!(
        rows,
        ["chr1\t100\t108\thg38\t1.000", "chr1\t100\t108\tmm39\t1.000"]
    );
}

/// A run's score is length-weighted across the blocks it merged, not the mean
/// of their per-block scores — a 2bp divergent block must not outvote a 100bp
/// conserved one.
#[test]
fn summary_score_is_length_weighted() {
    let maf = "\
a score=1
s hg38.chr1 0 10 + 1000 ACGTACGTAC
s mm39.chr2 0 10 + 1000 ACGTACGTAC

a score=1
s hg38.chr1 10 2 + 1000 AC
s mm39.chr2 10 2 + 1000 GT
";
    let out = run_summary(maf, "hg38", &[]);
    // 10 matching of 12 classifiable, not the 0.5 an unweighted mean gives
    assert!(out.contains("chr1\t0\t12\tmm39\t0.833"), "{out}");
}

/// The reference row gets a summary row too, scoring 1.0 against itself — the
/// same visual anchor the identity heatmap draws for it.
#[test]
fn summary_includes_the_reference_row() {
    let out = run_summary(ADJACENT, "hg38", &[]);
    assert!(out.contains("\thg38\t1.000"), "{out}");
}

/// Without the flag nothing changes: no file, and the main BED is byte-identical.
#[test]
fn summary_is_opt_in() {
    assert_eq!(run(ADJACENT, "hg38"), run(ADJACENT, "hg38"));
    let out = run(ADJACENT, "hg38");
    assert_eq!(out.lines().count(), 2);
}

/// The alignment BED is the bulk of the output — every species' bases, on one
/// line per block — so a run that only wants the tier should not pay to copy
/// it. The tier itself has to come out unchanged, since it is measured off the
/// same rows either way.
#[test]
fn summary_only_writes_no_alignment_bed() {
    let (stdout, summary) = run_summary_capturing(ADJACENT, "hg38", &["--summary-only"]);
    assert_eq!(stdout, "");
    assert_eq!(summary, run_summary(ADJACENT, "hg38", &[]));
}

/// On its own it would silently produce nothing at all, which is the shape of
/// the argument bug v0.6.0 started exiting 1 over.
#[test]
fn summary_only_without_summary_is_an_error() {
    let out = Command::new(env!("CARGO_BIN_EXE_maf2bed"))
        .arg("hg38")
        .arg("--summary-only")
        .stdin(Stdio::null())
        .output()
        .expect("run maf2bed");
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("--summary-only needs --summary"));
}
