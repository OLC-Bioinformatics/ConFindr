# Changelog

## 0.9.0 - 2026-12-30

This release changes contamination calling and adds optional performance improvements. The rMLST sample cutoff is now `ceil(BasesExamined / 10000)` with a floor of 1, instead of `ceil(BasesExamined / 10000) + 1`. `--cgmlst` remains 10 for reads (1 for FASTA input).

### Fixed

- **Reverse-strand base quality:** The Python pileup now uses the FASTQ quality of the aligned base on reverse-strand reads, matching the original qualities used by the fast pileup. Impact: low-quality reverse-strand bases no longer pass because of a quality score from the opposite end of the read, and vice versa; cSNV counts changed in 12 of the 51 rMLST paper samples, with no change to their sample calls.
- **Reference-independent cSNV counting:** A column is counted only when at least two distinct A/C/G/T bases each pass the same count and fraction filters, in both pileup paths. Impact: fixed differences from the reference are no longer counted, removing all false calls in the five clean Salmonella controls run with the minimal 305-gene panel; some mixtures near the sample cutoff can now be called clean, including rMLST Lab8 at 5% under the previous cutoff; the 0.9.0 rMLST cutoff recovers Lab8. Ambiguous N bases are not counted as an allele.
- **Paired-read detection:** `find_paired_reads` and `find_unpaired_reads` now replace the forward/reverse identifier in the file name only, not across the whole path. Impact: a directory whose name contains the identifier (for example `confindr_104_0.9.0` with `-fid _1`) no longer causes mates to be treated as unpaired reads. With the default Python pileup that mis-detection raised `KeyError` on a read name ending in `/2`; paths containing `_1`/`_2` could also make paired reads be analysed as single-end without erroring.
- **Adaptive base cutoff:** `determine_cutoff` now uses the mean of per-base error probabilities and a binomial test for the expected number of error-supported positions per gene, with a cap of 20 unless the supplied cutoff is already higher. Impact: the calculation always terminates and is stricter for non-default `-b` values; default `-b 3` still bypasses adaptive adjustment, so default calls are unaffected.
- **Congruent-pair reporting:** Congruent counts are accumulated by checking the congruent dictionary, and the branch without a fraction cutoff records a call only when the congruent count meets the base cutoff. Impact: reported congruent counts are corrected, and calls with a disabled fraction filter no longer include congruent sites below the count cutoff; with the default fraction filter, the second change does not affect calls.

### Added

- **Informational contamination percentage columns:** `confindr_report.csv` now includes `MedianContamPercent` and `ContamPercentSD`, placed after `ContamStatus`. `MedianContamPercent` is the median of `SNVCoverage / TotalCoverage * 100` across the cSNV sites listed in the sample's `*_contamination.csv`, and `ContamPercentSD` is their sample standard deviation (0.00 when there is one site). Both are `ND` when no per-site report is available, for example when no database was found or the sample failed. Impact: gives an estimate of the contamination level to help review borderline samples; these columns are informational only and `ContamStatus` is still decided only from `NumContamSNVs` against the sample cutoff and from Mash detection of multiple genera. The earlier percentage estimate, removed in 0.8.1, used the mean, which is pulled up by sites at 100%.
- **`--fast_pileup` (off by default):** Screens candidate columns with C-level read counting and characterizes only those columns. Impact: reduces runtime while producing the same calls as the corrected Python pileup on the saved BAM regression set.
- **`--gene_workers` (off by default):** Processes genes in worker processes with shared initialization. Impact: reduces runtime without changing intended calls; by default, the existing multiprocessing pool controlled by `-t/--threads` remains in use.
- **`--consensus_ref` (off by default):** Maps and scores reads against the sample's KMA consensus. Impact: can change both cSNV counts and bases examined by removing differences between the sample and the database allele.
- **`--max_depth` (off by default, 0):** Deterministically subsamples read pairs to cap mean per-gene coverage. Impact: reduces the reads examined in deeply covered genes and can change cSNV counts because fewer reads remain.

### Changed

- **Lower rMLST sample cutoff:** rMLST now calls a sample contaminated when it has at least `ceil(BasesExamined / 10000)` cSNVs, with a minimum cutoff of 1 for very short panels: `max(1, ceil(BasesExamined / 10000))`. Previously the cutoff was `ceil(BasesExamined / 10000) + 1`. Impact: on the paper samples the cutoff is 3 instead of 4, recovering Lab8 (5%) and giving 13/13 detection at 5%, with 0/16 clean controls flagged. Among the 1,113 recounted full-run samples, flagged samples increase from 46 to 55; these samples have no independent contamination labels. cgMLST cutoffs are unchanged: 10 for reads and 1 for FASTA input.
- Historical pipelines that need the 0.8.2 quality indexing or reference-dependent cSNV rule must use ConFindR 0.8.2 or run from that release's source. There are no command-line switches for the old behaviour.

## 0.8.2 - 2025-02-07

This is a minor release. The most important changes include updates to URL schemes, improvements in handling temporary directories, and enhancements in read name processing.

### Added

- Added checks to ensure temporary directories exist before attempting to remove them in `confindr_src/confindr.py` (#65).
- Initialized dictionaries for summarizing base types with specific keys in `confindr_src/methods.py` to prevent key errors (#65).
- Added Pytest unit tests and test FASTQ files for ensuring proper parsing of paired-end Illumina FASTQ headers (#70).

### Changed

- Improved logic for using temporary directories during database creation in `confindr_src/methods.py` (#65). Fixes #57.
- Updated the installation guide to reflect changes in the PubMLST API key generation process in `docs/install.md` (#62, #71).
- Corrected the URL for the example dataset in `docs/usage.md` to point to the latest version.

### Fixed

- Updated URLs from HTTP to HTTPS in the `__init__` method of `confindr_src/database_setup.py` to ensure secure connections and allow for successful downloads of databases (#69). Fixes #67.
- Improved addition of read direction suffixes to read names in `confindr_src/methods.py` to handle cases where the suffix already exists (#70). Fixes #63 and resolves #54.

## 0.8.1 - 2023-05-19

This is a major release.

### Added

- Integrated congruency of SNVs within paired-end reads into contamination calculations (a1744a4).
- Base cutoff values are now dynamically calculated based upon gene-specific quality score, length, and depth of coverage, with a starting cutoff of 3 which can be changed using `--base_cutoff` (880445d, 84b7d91, c06d438).
- Option to download rMLST databases using `-u/--unverified` within the `confindr_database_setup` command, for downloading databases behind a firewall and/or have a self-signed certificate.

### Changed

- Refactored code by moving methods to `methods.py` (a7e9af6).
- Improved `README.md` and MkDocs documentation with increased accuracy and readability.
- Pytest tests now use downsampled samples from the originally published ConFindr benchmarking dataset, and instructions for running these tests have been added to the MkDocs (cc27c94).
- Enforced Phred33 encoding for `bbduk.sh` calls to support future development with Nanopore reads (#39) (ac3b976).

### Removed

- Percentage contamination reporting; this was found to be unreliable and sometimes misleading (ec3ae7a).
- `--cross_details` flag; analysis is now always continued after cross-genus contamination has been detected (ec3ae7a).

### Fixed

- TypeError that occurred when using an older version of BioPython (#27, #30, #38, #41) (19d0d1d, 96e1c7d).
- Error in `install.md` which suggested that rMLST databases are freely available to all users (a1ce7dc).
