# Handoff notes (scratch; delete when phase 2 closes)

2026-10-10. Phase 1 closed. Phase 2: tiles/peaks/TSS done, gates (a)(b)(c) recorded in PLAN.md. Keep the `write_h5ad` hop (user decision).
IN PROGRESS: BAM path of `scCountMatrix` (rust-htslib). Nothing of it is written yet when this note is created.

Facts measured/read (2026-10-10):
- ArchR BAM rule (CreateArrow.R ~1474-1545): flag filter = `isMinusStrand=FALSE, isProperPair=TRUE` (one record per pair: the forward mate);
  `start = pos + offsetPlus(4)`, `end = pos + abs(isize) - 1 + offsetMinus(-5)`, pos 1-based. No MAPQ filter, no duplicate filter by default.
  ArchR's default barcode is the read NAME (`bcTag="qname"`); we use the `CB` tag (user decision), configurable.
- In 0-based pysam terms: start1 = reference_start + 5; end = reference_start + |tlen| - 5  (equals the 10x fragment BED end; start1 = BED start0 + 1).
- Multiome BAM, chr21: 3,313,374 reads, 81,402 without CB, 1,726,417 with MAPQ<30, 1,115,373 flagged duplicate (0x400), 0 secondary/supp.
  Flags are the 8 proper-pair combos (0x63/0x93/0x53/0xa3 + duplicate bit 0x400). 10x fragments are deduplicated and MAPQ-filtered, so a literal ArchR run
  (dups kept) will NOT equal the fragments result; plan = flags `--drop-duplicates` and `--min-mapq` (defaults ArchR: off / 0).
- BAM index created: `data/.../pbmc_granulocyte_sorted_3k_atac_possorted_bam.bam.bai` (via pysam.index, 16 threads).
- Plan for code: `rust/src/count.rs`: `scan_fragments` is the only tabix access; add `scan_bam` with identical sink contract `(cell, start1, end)`
  and share the cell-resolve tail. `main.rs`: `-i` ending `.bam` => BAM mode, contig check via `bam::IndexedReader` header (`target_names`),
  new flags `--bam-tag CB`, `--drop-duplicates`, `--min-mapq`. Gate: BAM(chr21, --drop-duplicates --min-mapq 30) vs fragments(chr21) counts; plus
  independent pysam reference in tests/reference_counts.py implementing the ArchR rule.
