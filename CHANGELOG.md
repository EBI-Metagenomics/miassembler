# ebi-metagenomics/miassembler: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 3.3.0

- Long-read runs now publish `<run>_cleaned.contigs.fa.gz` (decontaminated contigs, frameshift-corrected for low-quality reads), matching the short-read output. `PUBLISH_CLEANED_CONTIGS` moved to a shared local module.
- **Breaking:** renamed `short_reads_contig_threshold` to `assembly_contig_threshold`; it now applies to long-read assemblies too. Long-read assemblies with fewer contigs after decontamination are not frameshift-corrected or published, and are reported in `qc_failed_runs.csv` as `too_few_contigs`.
- Added a final contig filtering step (`FILTER_CONTIGS`, `bin/filter_contigs.py`) for short- and long-read assemblies: trims terminal Ns, removes contigs shorter than `final_contig_min_length` (20 bp, metagenomic) / `final_contig_min_length_metat` (200 bp, metatranscriptomic) after trimming, and removes contigs with characters other than `acgtubdhkmnrsvwy` (case-insensitive). The filtered contigs are published, and used for the contig threshold, coverage and QUAST.
- Fixed `-stub-run` for long reads: the FASTPLONG stub now writes a valid JSON summary, the MINIMAP2_ALIGN stub creates the filtered reads file the script produces, and the CALCULATE_ASSEMBLY_COVERAGE stub creates the declared `<id>_coverage.json`. Also regenerated the malformed `minimap2-align.diff` patch against upstream.

## 3.2.1

- Added `assembled_runs.csv` for long-read assemblies.
- Added per-run MultiQC report (MULTIQC_RUN) for long-read runs. The per-study report already included long reads.

## 3.2.0

### Changed

- Updated spades to v4.3.0
- minor editions of pipeline to follow recent nf-core schema requirements

## v3.1.16 - 2026-09-17

### Fixed

- Fixed fastp stub, include a valid summary, SHORT_READS_ASSEMBLER parses this json to apply its QC thresholds and an empty file makes -stub-run impossible ([#86](https://github.com/EBI-Metagenomics/miassembler/pull/86))

### Changed

- Emit cleaned contigs from SHORT_READS_ASSEMBLER, allowing this output to be used in other workflows ([#86](https://github.com/EBI-Metagenomics/miassembler/pull/86))

## v3.1.15 - 2026-09-01

### Fixed

- Fixed a typo that affected metaQuast when processing metaT data ([#85](https://github.com/EBI-Metagenomics/miassembler/pull/85))

## v3.1.14 - 2026-06-11

### Changed

- Upgrade bwa-mem2 to version 2.3 ([#84](https://github.com/EBI-Metagenomics/miassembler/pull/84))

## v3.1.13 - 2026-04-08

### Fixed

- Missing join before `minimap_align` in LR / LQ subworkflows ([#82](https://github.com/EBI-Metagenomics/miassembler/pull/82))
- Add join for frameshift correction input ([#82](https://github.com/EBI-Metagenomics/miassembler/pull/82))

### Changed

- Refactor time and memory resource allocation for long reads ([#81](https://github.com/EBI-Metagenomics/miassembler/pull/81))
- Remove commented-out process for publishing cleaned contigs ([#81](https://github.com/EBI-Metagenomics/miassembler/pull/81))

## v1.0dev - [date]

Initial release of ebi-metagenomics/miassembler, created with the [nf-core](https://nf-co.re/) template.

### `Added`

### `Fixed`

### `Dependencies`

### `Deprecated`
