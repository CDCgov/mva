# MVA Usage guide: Multipathogen Analyses

- **Workflow:** [cdcgov/mva](https://github.com/cdcgov/mva)
- **Repository release used in this guide:** `v2.5.0`
- **Applies to:** Illumina data prepared with Molecular Loop Bioscience's LoopCap Viral RNA Target Capture Kit

Laboratories must validate the workflow within their own quality system before operational use.

## Purpose and scope

Use this procedure to analyze demultiplexed Illumina FASTQ files from the Molecular Loop multipathogen labortory workflow. The protocol is intended to generate genome sequences for:

- Severe acute respiratory syndrome coronavirus 2 (SARS-CoV-2)
- Human respiratory syncytial virus (RSV)
- Human metapneumovirus HMPV)
- Human adenovirus (ADV)

The workflow supports genomic surveillance, epidemiologic investigation, and outbreak response. It is not validated as a diagnostic assay and its outputs must not be used alone to determine infection status.

The workflow was built using the Nextflow pipeline code style vN.N

## Laboratory workflow recommendation

Illumina workflows are currently the recommended production paths for this pipeline. This guide describes the Molecular Loop multipathogen workflow; the [single-virus overlapping-amplicon guide](usage-pcr.md) describes overlapping amplicon-based targeted assays and uses SARS-CoV-2 ARTIC v5.3.2 as an example.

Individual assay presets and Nanopore or PacBio workflows are available but are less extensively developed and validated. Use them only after completing local validation appropriate to the laboratory's quality system.

## Responsibilities

The analyst is responsible for confirming that the FASTQ files, sample identities, controls, and laboratory metadata are correct before analysis; reviewing run and control QC; retaining run provenance; and applying the laboratory's established review and reporting criteria. Use approved, access-controlled local storage for sequence data and results. Human reads are not scrubbed from raw fastq files, but mapped fastq's can be found in each sample specific mapped read location with in the file structure.

## Prerequisites

Before starting, ensure the analysis computer has:

- Internet access to `github.com` and the configured container registries for the initial download (e.g. `hub.docker.com`, `quay.io`).
- Git, Java compatible with the installed Nextflow release, and Nextflow.
- One container runtime supported by the workflow: Docker, Singularity, or Apptainer. Docker Desktop is the usual local option on macOS or local computer, and Singularity on HPC.
- Sufficient local disk space for input FASTQs, container images, the Nextflow work directory, and the published results. Do not remove the work directory until results have passed review.

Confirm the basic tools before setting up the run:

```bash
git --version
java -version
nextflow -version
docker info
# or for HPC systems:
singularity --version
```

### Important Note about Nextflow 26

**If you are using Nextflow 26+,** for the current MVA release (v2.5.0), you will need to
set `NXF_SYNTAX_PARSER=v1` in the environment.

## Prepare the workflow

Clone the approved tagged release so the matching Molecular Loop preset is available locally. This guide uses the `v2.5.0` release; use a release approved and validated by your laboratory for each analysis.

```bash
git clone --branch v2.5.0 --depth 1 https://github.com/cdcgov/mva.git "$HOME/mva-v2.5.0"
cd "$HOME/mva-v2.5.0"
```

Record the pipeline release and commit reported by Nextflow in the analysis record.

**Container runtime:** The examples below use `-profile docker`. If Docker is unavailable, replace it with `-profile singularity` or `-profile apptainer` depending on what is installed at your site.

## Prepare the samplesheet

Provide a comma-separated samplesheet with one row per FASTQ pair. `sample`, `fastq_1`, and `fastq_2` are the required columns for paired-end Illumina data. Sample names cannot contain spaces, FASTQ paths must exist, and filenames must end in `.fastq.gz` or `.fq.gz`.

```csv
sample,fastq_1,fastq_2
RUN01_SAMPLE_001,/absolute/path/to/fastq/RUN01_SAMPLE_001_R1.fastq.gz,/absolute/path/to/fastq/RUN01_SAMPLE_001_R2.fastq.gz
RUN01_POSITIVE_CONTROL,/absolute/path/to/fastq/RUN01_POSITIVE_CONTROL_R1.fastq.gz,/absolute/path/to/fastq/RUN01_POSITIVE_CONTROL_R2.fastq.gz
RUN01_NTC,/absolute/path/to/fastq/RUN01_NTC_R1.fastq.gz,/absolute/path/to/fastq/RUN01_NTC_R2.fastq.gz
```

Include the controls required by the laboratory protocol, such as positive control and no-template, human extraction, or human specimen control as applicable. Keep the local samplesheet with the run record. In multipathogen mode, do not add a preassigned `organism` column unless it is part of a validated local process; the workflow performs organism assignment for this preset.

## Test the workflow

Before running production data, validate your setup with test data. We provide a test profile which automatically pulls a [samplesheet](https://github.com/CDCgov/mva/blob/test-data/samplesheets/test_samplesheet.csv) and [test data](https://github.com/CDCgov/mva/tree/test-data) from our Github repo.

```bash
cd $HOME/mva-v2.5.0
export NXF_SYNTAX_PARSER=v1
nextflow run . \
    -params-file assets/presets/ilmn-multi-ml-v1.yml \
    -profile docker,test \
    --outdir testing/test_profile
```

A template test samplesheet is also provided in the repository root as `test-samplesheet.csv`--update the FASTQ file paths to point to your test dataset. From the workflow checkout directory, you may run:

```bash
cd $HOME/mva-v2.5.0
export NXF_SYNTAX_PARSER=v1

nextflow run main.nf \
    -profile docker \
    -params-file assets/presets/ilmn-multi-ml-v1.yml \
    --input test-samplesheet.csv \
    --outdir ./results/TEST_multipathogen \
    -resume
```

Doing one or both of these allows you to confirm that the workflow, container runtime, and output handling work correctly before processing production samples. Review the test results using the same guidance as production runs, then move to production analysis with confidence.

## Run the workflow

From the workflow checkout, set locations for the samplesheet and result directory. Use the bundled Molecular Loop preset to define the workflow, assay, assignment, and IRMA settings; leave only run-specific paths and runtime options on the command line.

```bash
export NXF_SYNTAX_PARSER=v1 # disable strict syntax parsing for Nextflow 26
nextflow run /absolute/path/to/mva-v2.5.0/main.nf \
    -profile docker \
    -params-file /absolute/path/to/mva-v2.5.0/assets/presets/ilmn-multi-ml-v1.yml \
    --input /absolute/path/to/multipathogen-samplesheet.csv \
    --outdir /absolute/path/to/results/RUN01_multipathogen \
    -resume
```

The `ilmn-multi-ml-v1` parameter file sets the following workflow configuration:

| Setting             | Value      | Effect                                                                                                                                                  |
| ------------------- | ---------- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `platform`          | `illumina` | Selects the Illumina workflow.                                                                                                                          |
| `amplificationtype` | `molloop`  | Selects the Molecular Loop read-processing path.                                                                                                        |
| `multiorg`          | `true`     | Runs organism assignment for the configured respiratory targets.                                                                                        |
| `coinfectionboost`  | `true`     | Preserves read diversity by skipping subsampling when multiple organisms are detected.                                                                  |
| `subsample`         | `1000000`  | Limits single-organism samples to one million reads for assembly, unless there are multiple eligible organisms detected and `coinfectionboost` is true. |

Use an approved parameter file for assay and workflow settings. Exampls are give in the `assets/presets` direcotry in this repo. Add a command-line parameter only when intentionally overriding that file for a validated local process; retain the resulting `pipeline_info/params_*.json` with the run record.

Monitor the terminal for task failures. The launch directory contains `.nextflow.log`; the result directory contains `pipeline_info/` after the workflow begins publishing results.

### Resume an interrupted run

Retain the original Nextflow work directory and rerun the same command with the same samplesheet, result directory, and `-resume` option. Nextflow will reuse successfully completed tasks. Do not use `-resume` after changing FASTQ content, samplesheet identities, the preset, or the workflow release; create a new result directory for a materially changed analysis.

## Pipeline steps

The multipathogen preset uses the following high-level analysis sequence:

1. Validates the samplesheet and selects the Illumina workflow.
2. Performs raw-read quality assessment and captures quality metrics for MultiQC.
3. Trims Molecular Loop reads with the workflow's `fastp` Molecular Loop configuration.
4. Assigns configured respiratory organisms from sequence evidence: RSV, SARS-CoV-2, HMPV, and ADV.
5. Subsamples single-organism samples for assembly while retaining full trimmed data for samples with multiple assigned organisms when `coinfectionboost` is enabled.
6. Runs the appropriate IRMA assembly module for each supported assigned organism.
7. Produces consensus sequences, coverage and minor-allele tables, and BAM-derived processing outputs (and amplicon coverage reports when a primer BEDPE file is configured, but for ML workflows this is not the norm).
8. Compiles QC tables and MultiQC, then records parameters, software versions, and Nextflow execution information.

## Review results and interpret data

Final consensus fastas reside in the file `<output-dir>/IRMA/<Sample>_<Organsm>/amended_consensus/<Sample>.pad.fa`, per organism, per sample. Notably this sequence has been realigned to the relevant reference sequence and padded with "N" where there is no read support for a gap/deletion. It has also been ambiguated per the rules specified in the organism-specific IRMA module and recorded in `<output-dir>/IRMA/<Sample>_<Organsm>/logs/run_info.txt`.

Begin with the control samples, then review each specimen in the context of read quality, organism-assignment evidence, coverage, and laboratory acceptance criteria. A single output file or taxonomic assignment is not sufficient to establish a biological or clinical conclusion.

### Key result locations

All locations below are relative to the `--outdir` value.

| Location                                                                            | Use in review                                                                                                                                                                                                                                             |
| ----------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `multiqc/multiqc_report.html`                                                       | Project-level review of read, trimming, and available pipeline QC metrics.                                                                                                                                                                                |
| `fastqc/`                                                                           | Per-FASTQ raw-read reports. These describe untrimmed reads, so adapter or low-quality warnings should be interpreted as pre-trimming observations.                                                                                                        |
| `assign_organisms/`                                                                 | Organism-assignment results used to route supported targets to assembly.                                                                                                                                                                                  |
| `IRMA/`                                                                             | Per-sample and per-organism IRMA directories, including amended consensus, N-padded FASTA files, coverage tables, and minor-allele tables. **Note:** Final consensus is in IRMA/amended_consensus/\*.pad.fa                                               |
| `samtools/`                                                                         | BAM and BAM index files (`.bam`, `.bam.bai`) containing the initial reference alignment. Use these for read-level visualization, coverage inspection, and troubleshooting anomalies in the assembly. Compatible with samtools and most alignment viewers. |
| `pipeline_info/params_*.json`                                                       | Exact parameter values used for the run.                                                                                                                                                                                                                  |
| `pipeline_info/nf_core_pipeline_software_mqc_versions.yml`                          | Software-version provenance.                                                                                                                                                                                                                              |
| `pipeline_info/samplesheet.valid.csv`                                               | The samplesheet validated by the workflow.                                                                                                                                                                                                                |
| `pipeline_info/execution_report_*.html`, `execution_trace_*.txt`, and related files | Runtime, resource-use, and troubleshooting records.                                                                                                                                                                                                       |

The workflow also publishes process-specific intermediate outputs, such as trimmed reads and BAM processing files. Treat the folders above as the primary review surface and retain the complete result directory until review is complete.

MultiQC includes the miniQC Genome Length table and coverage plot. Use it to review assembly representation, read context, and coverage alongside the underlying IRMA files; it does not replace laboratory acceptance criteria. See the [miniQC output reference](output.md#miniqc) for status definitions and plot interpretation.

### Quality and control assessment

Review the following evidence together:

- **Read quality:** Use MultiQC and FastQC to identify low sequence yield, unusual base-quality profiles, excessive adapter content, or samples that differ markedly from the run. FastQC is calculated on untrimmed reads; its adapter warnings alone do not demonstrate a failed analysis.
- **Controls:** The referenced laboratory protocol defines a successful positive control as at least 90% genome coverage with at least `$MIN_CONS_SUPPORT` fold depth at every assembled base for its target. A successful negative control has less than 10% genome coverage at at least 10X\* depth. Apply the protocol and local quality-system requirements to each control type.
- **Organism assignment:** Confirm that the assigned organism is one of the configured targets and that the assignment is supported by downstream assembly and coverage. The current configuration uses a minimum of 100 raw reads for each target; the percentage threshold is 0.1% for RSV, SARS-CoV-2, and HMPV, and 1.0% for ADV. These routing thresholds are not specimen acceptance or diagnostic thresholds.
- **Genome recovery:** Review IRMA coverage tables, consensus sequences, and Amplicov reports when present for breadth of coverage, depth, amplicon dropouts, and unexplained gaps. Amplicov is not expected for this Molecular Loop preset because it does not configure a primer BEDPE file. Interpret low coverage or a partial consensus as insufficient sequence recovery unless the laboratory's validated criteria state otherwise.
- **Coinfections:** When multiple organisms are assigned, the workflow retains unsampled reads to preserve diversity. Consider a possible coinfection only after confirming target-specific coverage, control performance, sample identity, and contamination review. Confirm using the laboratory's validated policy before reporting or acting on the finding.

For a specimen to proceed to surveillance-oriented downstream analysis, its controls should be acceptable and its target-specific assembly and coverage should meet the laboratory's predefined criteria. Runs with failed controls, unexpected signal in negative controls, unsupported organism assignments, sparse target coverage, or sample-identity concerns require review before use. Preserve the consensus, coverage tables, `params_*.json`, validated samplesheet, software versions, and workflow release with any downstream sequence result.

## Optional virus classification and QC outputs

The `VIRUS_CLASSIFY` workflow is controlled by `--classify`, which is `false` by default. When enabled for a supported single-organism run, it uses Nextclade for clade assignment, mutation calling, and sequence QC. SARS-CoV-2 runs also use Pangolin for lineage assignment. The Nextclade dataset is requested as `latest` by the current workflow, so record the run date and software/dataset versions when comparing classification results over time.

The classifier currently supports `--organism SARS-CoV-2` and `--organism RSV`. Its workflow switches on the single `params.organism` value and errors for other values. Therefore, do not add `--classify` to the multipathogen command in this guide: the preset enables `multiorg` and leaves `organism` unset, which is not a supported `VIRUS_CLASSIFY` input. The classifier also does not currently dispatch per-organism classification across samples detected by the multipathogen assignment step. Treat multi-organism classifier integration as future work until that behavior is implemented and validated.

For a supported single-organism run with `--classify`, review these additional folders under `--outdir`:

| Location                  | Contents and use                                                                                                                        |
| ------------------------- | --------------------------------------------------------------------------------------------------------------------------------------- |
| `pangolin/`               | SARS-CoV-2 Pangolin CSV lineage assignments. Not produced for RSV.                                                                      |
| `nextclade/`              | Per-sample Nextclade outputs, including CSV and JSON QC/classification results and other files emitted by `nextclade run --output-all`. |
| `compileqc/`              | Per-sample `<sample>_qc_table.csv` files combining Nextclade, IRMA coverage/minor-allele, and read QC metrics.                          |
| `combineqc/qc_report.csv` | Combined QC summary generated from the per-sample QC tables.                                                                            |

Review lineage or clade assignments alongside consensus quality, genome coverage, depth, and control performance. The combined report's `outcome` is a workflow QC summary based on configured thresholds; it is not a diagnosis, a validated assay interpretation by itself, or a substitute for the laboratory's review policy. Investigate missing or `NA` fields against the per-sample Nextclade output and corresponding IRMA reports rather than treating missing values as a pass.

## Optional combined IRMA results tables

The `--hadoop` parameter enables the creation of convenient combined tables that summarize IRMA results across all samples and organisms in a single run. When enabled, the workflow generates CSV files that aggregate consensus sequences, coverage statistics, and minor-allele calls, making it easier to review results at scale without navigating individual sample directories.

To enable combined IRMA tables, add `--hadoop true` to your command:

```bash
nextflow run /absolute/path/to/mva-v2.5.0/main.nf \
    -profile docker \
    -params-file /absolute/path/to/mva-v2.5.0/assets/presets/ilmn-multi-ml-v1.yml \
    --input /absolute/path/to/multipathogen-samplesheet.csv \
    --outdir /absolute/path/to/results/RUN01_multipathogen \
    --hadoop true \
    -resume
```

When enabled, review the combined tables under `--outdir` alongside the per-sample IRMA directories. These tables provide a convenient overview but do not replace detailed review of individual sample assemblies, coverage, and control performance.

## Troubleshooting

| Observation                                           | Likely cause                                                                                           | Action                                                                                                                                                                                                                                                     |
| ----------------------------------------------------- | ------------------------------------------------------------------------------------------------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Samplesheet validation fails                          | Missing header, whitespace in sample name or file path, incorrect FASTQ extension, or nonexistent file | Compare the sheet with the example above. Use absolute paths and confirm each file with `ls -lh /path/to/file.fastq.gz`.                                                                                                                                   |
| Container pull or authorization fails                 | No network access, unavailable registry, or missing permission for a configured image                  | Confirm network access and that Docker, Apptainer, or Singularity can reach the required registry. Request authorized registry access from the image owner; do not substitute unreviewed images.                                                           |
| Task is killed or reports insufficient memory or CPUs | Local runtime resources are lower than a process request                                               | Close competing workloads, increase resources available to the container runtime, or apply conservative Nextflow limits such as `--max_cpus 4 --max_memory '16.GB'`. Limits can reduce requests but cannot increase a process beyond its configured needs. |
| `IRMA/` has no result for an assigned sample          | The assigned organism is not mapped to a supported IRMA module or assembly failed                      | Inspect `assign_organisms/` and `.nextflow.log`. This preset supports RSV, SARS-CoV-2, HMPV, and ADV assemblies; review unsupported assignments separately.                                                                                                |
| Results are incomplete after interruption             | A transient task, storage, network, or runtime failure stopped the run                                 | Correct the underlying issue, retain the work and output directories, and repeat the exact launch command with `-resume`.                                                                                                                                  |
| Results differ from a prior run                       | Inputs, workflow release, preset, container image, or runtime environment changed                      | Compare `pipeline_info/params_*.json`, `nf_core_pipeline_software_mqc_versions.yml`, `samplesheet.valid.csv`, and the recorded Git tag before interpreting a biological difference.                                                                        |
| `--classify` fails in a multipathogen run             | Current classifier requires a supported single value for `--organism`                                  | Omit `--classify` for the multipathogen preset. Use the classifier only for supported single-organism runs until multipathogen classification is implemented and validated.                                                                                |

For unresolved failures, retain the full terminal error, `.nextflow.log`, `pipeline_info/execution_report_*.html`, `pipeline_info/execution_trace_*.txt`, the command used, and the workflow tag when requesting support. Do not share identifiable data or credentials in support requests.

## Planned AMD Platform availability

This multipathogen workflow is expected to be available soon through the CDC Advanced Molecular Detection (AMD) Platform. AMD Platform is a cloud-based bioinformatics and genomic epidemiology environment for CDC and state, tribal, local, and territorial partners. It supports standardized workflow execution, controlled collaboration, metadata-linked sequence analysis, result review, curation, and downstream visualization in workspace-based projects.

Availability, access, input requirements, validation status, and output-review procedures on AMD Platform may differ from this local procedure. When the workflow is released there, use the current AMD Platform workflow documentation and the requirements of the relevant program workspace.

## Related resources

- [MVA public repository](https://github.com/cdcgov/mva)
- [Single-virus overlapping-amplicon guide](usage-pcr.md)
- [Repository output guidance](output.md)
