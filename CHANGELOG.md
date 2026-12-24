# Unreleased

- Add `--summary-only`, which writes the `--summary` file and suppresses the
  alignment BED on stdout, for a run that wants the zoom-out tier alone. It
  needs `--summary`, and exits 1 without it. Not a speed flag: measured over a
  200 MB slice of HPRC v2.1 it runs in the same time as redirecting stdout to
  `/dev/null`, since the cost is parsing rows and counting identity
- `--summary` counts a species' first row in a block, the one JBrowse draws
  under the species' name. With two rows in a block, as in `cactus
  --outType norm`, it wrote a run per block with the later copies overlapping
  the first. Regenerating a summary with duplicated segments is recommended: it
  gets much smaller, and scores no longer mix the copies
- Column 4 of the summary matches the row name JBrowse gives a PanSN `src` with
  a dot in its contig (`HG002#1#ctg.1` is `HG002#1`, was `HG002#1#ctg`) and a
  bare versioned accession (`NC_000002.12`, was `NC_000002`). Regenerate a
  summary with such names if its bars are missing

# v0.6.0

The default BED output is byte-identical to v0.5.1. Everything below is either
opt-in or an argument-handling change.

- Add `--summary <file>`, which writes a per-species summary BED in the same
  streaming pass, for JBrowse's `summaryAdapter` slot. One row per species per
  aligned run, carrying percent identity and no sequence, so a deep alignment
  gets a zoom-out tier instead of a "too much data" prompt. Sort, bgzip and
  tabix it the way the main output already is, and point a `BedTabixAdapter` at
  it
- Add `--merge-gap <n>` (default 500, matching UCSC
  `hgLoadMafSummary -mergeGap`), the reference gap across which a species'
  consecutive blocks join into one summary run. Merging is what makes the
  output a tier: one row per block per species is only ~5x smaller than the
  alignment, merged runs are three orders smaller
- Column 4 of the summary is the species id (`hg38`), not the full `src` token
  (`hg38.chr1`). JBrowse matches it against the track's row names by equality
  and drops what it cannot find silently, so the other keying renders as an
  empty track rather than an error
- Unknown options now exit 1 with a message. Every version through v0.5.1 read
  only the first argument and ignored the rest, so a mistyped or unsupported
  flag ran to completion and produced nothing it was asked for

# v0.5.1

No change to how MAF is converted; `maf2bed` behaves exactly as in v0.5.0.

- Add `release.sh`, which tags, pushes and publishes in one step, so a version
  cannot reach crates.io without a matching tag on GitHub
- Exclude `release.sh` from the packaged crate

# v0.5.0

Output is byte-identical to v0.4.1 except on the inputs listed below, which
the previous versions got wrong.

Bug fixes:

- Find `score=` anywhere among the `a` line's `key=value` pairs. The format
  allows them in any order, so `a pass=2 score=1234` scored 0
- Parse coordinates as `u64`. As `i32` the parse failed past 2.1Gb and the
  block was dropped with no diagnostic
- Parse the score as `f64`. `f32` carries ~7 significant digits, so
  `score=123456789` came back out as `123456790`
- Flip a reverse-strand reference row to forward coordinates. In MAF a `-`
  row's start is measured on the reverse complement of the source, so using
  it directly placed the block at the wrong locus. Column 6 still reports the
  row exactly as the MAF had it
- Exit cleanly when stdout is closed, e.g. `maf2bed hg38 | head`, rather than
  panicking with `failed printing to stdout: Broken pipe`
- Place a block holding several reference rows, as `--dupeMode all` produces,
  at the first of them rather than at an arbitrary paralog
- Accept `-h` alongside `--help`

Performance, roughly 2.5x:

- Lock and buffer stdin/stdout. `io::stdout()` is a `LineWriter`, so it was
  flushing on every newline
- Read lines into one reused byte buffer rather than allocating a `String`
  each, and pack rows straight into a reused `Vec<u8>` rather than
  `Vec<&str>` + `join(":")` + `Vec<String>` + `join(",")`
- Copy the alignment text wholesale instead of scanning it for separators a
  byte at a time

On an 889MB MAF this cuts `read` syscalls 29x and `write` syscalls 181x.

# v0.4.1

Never released to crates.io; its fixes ship in v0.5.0. There was no v0.4.0.

- Fix score being shifted by one block, so a block was printed with its
  successor's score
- Fix blocks that never mention the reference assembly being emitted at the
  previous block's coordinates, rather than skipped

# v0.3.0 (2023-12-21)

- Fix issue where some `a` blocks have no 'score'

# v0.2.0 (2023-11-02)

- Print usage when run with no arguments or with `--help`

# v0.1.0 (2023-11-02)

- Initial release
