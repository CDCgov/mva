# cdcgov/mva: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.5.0 [2026-12-11]

### `Added`

- Added Nextclade amino acid change columns (`aa_substitutions_all`, `aa_deletions_all`, `aa_insertions_all`) to compiled and combined QC reports, formatted as `CDS:S211N`, `CDS:S100-`, and `CDS:100:AA`, with `none` for no changes and `NA` when Nextclade results are unavailable.
- Added `stub_illumina`, `stub_nanopore`, and `stub_pacbio` profiles with stub samplesheets and placeholder FASTQs so the full pipeline can be exercised with `-stub`.
- Added stub blocks for BBDUK, the miniQC modules, and Kraken2 batch assignment, and updated the IRMA stub to simulate a failed SARS-CoV-2 assembly so `MINIQC_OUTCOME` is exercised.
- Added a `pre-commit` configuration with Prettier, EditorConfig, whitespace and end-of-file fixers, large-file, Python AST, and Bash syntax checks, report-only `nextflow lint`, and `-stub` runs for Illumina, Nanopore, and PacBio, plus a `pre-commit` wrapper script for the CDC environment.
- Added a `pre-commit` GitLab CI job that runs all hooks on branch pipelines.

### `Changed`

- Changed the PacBio workflow to use the `PROCESS_BAMS` subworkflow, matching the Illumina and Nanopore workflows, instead of `SAMTOOLS_SORT`.
- Documented the `test` profile with the public test samplesheet and data, the Nextflow 25+ requirement, and the need to set `NXF_SYNTAX_PARSER=v1` on Nextflow 26+; removed `docs/usage-artic.md`.
- Updated `.submitconfig` to pin Nextflow 26.04.4 via `NXF_VER`, use the `scicomp_rosalind` profile, and set `NXF_SYNTAX_PARSER=v1`.
- Allowed the release snapshot CI job to run from manually triggered (web) tag pipelines.
- Reformatted repository files with Prettier and EditorConfig rules; added contributor guidance for running `pre-commit`.

### `Fixed`

- Fixed MultiQC input collection in the Nanopore and PacBio workflows, which collected the entire MultiQC channel instead of only the FASTP JSON paths.
- Fixed the PacBio workflow to emit a `fastp_json` channel, consistent with the Illumina and Nanopore workflows.
- Fixed invalid JSON (trailing comma) in `assets/assign_org_conf.json` and invalid YAML indentation in the `ilmn-sc2-xgen-cp439` preset.
- Fixed the Amplicov stub to produce correctly named outputs and report the Amplicov version instead of samtools.

## v2.4.0 [2026-11-17]

### `Added`

- Added miniQC genome-length and coverage reporting to MultiQC, including explicit outcomes for unassigned organisms, missing IRMA outputs, and unsupported workflows; added the `miniQC_minimum_representation` and `miniQC_coverage_bin_size` parameters.
- Added Kraken version provenance to the pipeline software-version report and support for an external Kraken2 database for multi-organism assignment, with the container database as fallback.
- Added multi-organism surveillance classification using organism-specific Nextclade datasets, SARS-CoV-2-only Pangolin analysis, and an `organism_detected` field in compiled QC reports.
- Expanded compiled QC reports with read counts, mapping percentage, mean depth, coverage breadth, terminal completeness, and Amplicov low-coverage summaries when available.
- Added Nextclade dataset and software-version reporting, detailed Nextclade QC and founder-mutation fields, and separate Pangolin lineage, version, QC-status, and notes fields.
- Added local-use documentation for validated single-virus Illumina overlapping-amplicon workflows, using SARS-CoV-2 ARTIC v5.3.2 as an example.

### `Changed`

- Expanded Molecular Loop multipathogen documentation with Illumina recommendations and miniQC guidance. Clarified that `--multiorg` does not bypass primer-dependent BBDUK trimming or Amplicov processing, and that Amplicov output requires a primer BEDPE file.
- Updated the Molecular Loop preset to use the temporary `ghcr.io/cdcent/corvd-irma-dev/irma-dev:bird-dev` IRMA image used by the public guidance.
- Standardized the combined QC report as a headered CSV with one row per sample and organism, supporting row-based and Description/Value per-sample inputs.
- Added `--nextclade_dataset_tag` for reproducible dataset selection and `--breadth_Threshold` to suppress lineage and clade calls below the configured 10X coverage breadth threshold.
- Changed SARS-CoV-2 spike ambiguity checks to report `Review` and added configurable unresolved-N-run reporting via `--consecutive_Ns_Spike_Threshold`.
- Updated QC compilation and combination containers to include pandas and pysam for BAM-derived read metrics.
- Moved CDC-specific Rosalind/SGE wrappers, ELIMS/CDP samplesheet adapters, and CDC IRMA post-processing tools to a separately maintained internal repository; refocused the public README on portable, preset-first usage.

### `Fixed`

- Fixed miniQC record assembly to pair consensus, IRMA type, and IRMA directory by stable sample-and-organism keys; report missing assembly metrics as `N/A`.
- Fixed Kraken2 batch FASTQ staging by passing reads as explicit path inputs and using their staged filenames.
- Fixed multi-organism QC joins and output filenames to distinguish sample-and-organism records while retaining FASTP-backed records when assembly or Nextclade results are unavailable.
- Fixed RSV subtype-specific dataset and annotation selection for G/F coverage reporting, and corrected QC input ordering for single-organism RSV and SARS-CoV-2 runs.
- Fixed mixed-organism QC column alignment and missing-field handling, limiting SARS-CoV-2-specific fields to relevant reports and preserving headers when results are unavailable.
- Fixed adenovirus QC outcomes without Nextclade results to use available IRMA depth and minor-allele checks, reporting `NA` when required inputs are incomplete.

## v2.2.0 [2026-04-28]

### `Added`

- Added expanded multi-organism routing in the main workflow so organism-assigned samples can be split into per-organism records before platform-specific processing.
- Added the `coinfectionboost` parameter and enabled it in the mixed Molecular Loop Illumina preset so co-infected samples can skip SEQTK subsampling when needed.

### `Fixed`

- Fixed missing Hadoop output for MERS and other organism-aware runs by normalizing `meta.org` before Hadoop joins and by carrying amplicon coverage through the Hadoop processing step explicitly.
- Fixed organism-aware pairing in Illumina and Nanopore workflows so downstream joins use stable `(sample id, organism)` keys instead of relying on channel ordering.
- Fixed `VIRUS_CLASSIFY` input handling for consensus records and added explicit support for the `RSV_B` subtype in QC compilation.
- Fixed mixed Molecular Loop multi-organism runs that were missing low-abundance spike-ins by preserving read diversity for co-infected samples.
- Fixed FASTP 30 nt trimming configuration so Molecular Loop processing no longer trims both ends unexpectedly.

## v2.1.0 [2026-04-08]

### `Added`

- Added expanded README documentation for samplesheet conversion utilities, including the unified converter entrypoint and Nanopore-specific metadata handling notes.
- Added more robust metadata resolution paths for the Nanopore samplesheet converter, including normalized column handling and support for CDP metadata and `himpyla`-based lookup.

### `Fixed`

- Fixed Nanopore samplesheet conversion output formatting, including normalization of `sample_well_col` values before writing the Nextflow input CSV.
- Fixed literal `NA` handling in Hadoop append-only outputs so missing values are normalized consistently in staged tabular reports.
- Fixed service submission behavior in `run_rosalind_svc.sh` so Hadoop execution is no longer hard-coded for ad hoc analysis runs.
- Fixed creation date and related metadata handling in samplesheet conversion pathways used by NextSeq V2 and Nanopore inputs.

## v1.7.0 [2026-03-12]

## v1.6.0 [2025-08-20]

## `Fixed`

- Improved reporting of IRMA results so that when a sample is accepted into assembly with fewer matching reads than is in MIN_RC, we generate a READ_COUNTS.txt file assembled from the "incomplete" IRMA data. This can be used in the HADOOPPROCESSING step
- Update `run_rosalind.sh` to rely on team nf-configuration by default
- Added a pathway to actually capture Amplicov data into Hadoop
- Updated Changelog for missing versions :D

## v1.5.1 [2025-07-31]

### `Fixed`

- Samplesheet converter can determine `organism` by parsing preset yaml file
- IRMA now uses /tmp by default to improve speed

### `Added`

- PROCESS_BAMS subworkflow couples the `samtools sort` and `index` steps to give usable output.
- Samplesheet converter parses ONT samplesheets
- Addition of new ZAD primers

## Other versions

- Sorry

## v1.3.0 [2025-05-06]

### `Fixed`

- Changed behavior of `--irma_external_config` to concatenate to values added in modules.config files
- Viral_classify RSV module to reflect new irma subtypes"

### `Added`

- Illumina.nf workflow modified to accomodate Molecular Loop data. This excludes the BBDUK sequence-specific trimming step and the Amplicov step. FASTP is used to trim reads.
- Preset for RSV ML data: lmn-rsv-ml-v1.yml
- AMD-P related CI workflows added

## v1.2.2 [2025-04-04]

### `Fixed`

- Removed leftover comments and uncommented comments from illumina.nf

## v1.2.2 [2025-04-04]

### `Fixed`

- Removed leftover comments and uncommented comments from illumina.nf

## v1.2.1 [2025-04-03]

### `Added`

- IRMA configuration moved to config

### `Fixed`

- RSV BEDPE formatting
- Several Bugs

## v1.2.0 - [2025-03-05]

### `Added`

- ELIMS SampleSheet converter for NextSeq V2
- Illumina RSV 2Tube config _ilmn-rsv-cdc2tube-v1_
- New run_rosalind.sh submission file

### `Fixed`

- IRMA module error `mkdir` -> `mkdir -p`
- Amplicov fix to enforce reference names
- cdc_irma_merged.py corrected (pandas update)

### `Dependencies`

### `Deprecated`

## v1.1.0 - [2024-11-05]

### `Added`

- Initial NANOPORE workflow added
- Initial MERS config

### `Fixed`

### `Dependencies`

### `Deprecated`

## v1.0.0 - [2024-11-05]

Initial release of cdcgov/mva, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Fixed version of IRMA container called - 1.2.1
  - https://hub.docker.com/r/cdcgov/irma
- Hadoop staging module `--hadoop`
- Fastp module for ensuting that reads are trimmed at the sequencing adapter
- New structure in assets/ for primers and for presets
  - Preset yaml files named for lab protocol, including ptrimer versions

### `Fixed`

- Amplicov module stages bedpe due to issue in executable
- Paths for primer bedpe/fasta files checked/adjusted
- IRMA outputs are now optional for cases where virus reads are not present

### `Dependencies`

- fastp added

### `Deprecated`

- qc_info.nf already depreciated but deleted now

## v0.2.0 - [2024-10-24]

### `Added`

- VIRUS_CLASSIFY subworkflow added
- New version of IRMA container called - 1.2.0
  - https://hub.docker.com/r/cdcgov/irma

### `Fixed`

### `Dependencies`

- nextclade
- pangolin

### `Deprecated`

- Need for irma_dev ghcr container for RSV

## v0.1.1 - [2024]

### `Added`

- Notes on Rosalind usage
- run_rosalind.sh submission script
- BBDuk MultiQC section

### `Fixed`

- Bug fix with cdcgov/irma container usage
- Paths for MultiQC collection

### `Dependencies`

### `Deprecated`

- qc_info workflow reintegrated -- file still remains but is vestigal

## v0.1.0 - [2024]

Initial prerelease of cdcgov/mva, created with the [nf-core](https://nf-co.re/) template.
Initial collaboration with OAMD Platform Team
