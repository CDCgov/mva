# MVA Usage: Single-Virus Overlapping-Amplicon Analysis

- **Workflow:** [cdcgov/mva](https://github.com/cdcgov/mva)
- **Repository release used in this guide:** `v2.5.0`
- **Applies to:** Paired-end Illumina reads generated with a validated single-virus overlapping-amplicon assay
- **Example assay:** SARS-CoV-2 ARTIC v5.3.2
- **Status:** Local-use guidance; laboratories must validate the workflow within their own quality system before operational use.

## Purpose and scope

Use this procedure to analyze locally generated, demultiplexed paired-end Illumina FASTQ files from a single-virus overlapping-amplicon assay. Select the organism-specific preset and matching primer FASTA and BEDPE files validated for the wet-lab assay. The SARS-CoV-2 ARTIC v5.3.2 preset is used below as a concrete example; it is not the only assay this procedure can support.

The workflow supports genomic surveillance, epidemiologic investigation, and outbreak response. It is not validated as a diagnostic assay and its outputs must not be used alone to determine infection status.

## Workflow recommendation

Illumina workflows are currently the recommended production paths for this pipeline. Individual single-virus overlapping-amplicon presets are less extensively developed and validated than the Molecular Loop multipathogen workflow. Complete local validation appropriate to the laboratory's quality system before operational use.

## Responsibilities

The analyst is responsible for confirming that FASTQ files, sample identities, controls, primer sequences, and assay metadata are correct before analysis; reviewing run and control QC; retaining run provenance; and applying the laboratory's established review and reporting criteria. Use approved, access-controlled local storage for sequence data and results.

## Prerequisites

Before starting, ensure the analysis computer has:

- Internet access to `github.com` and the configured container registries for the initial download.
- Git, Java compatible with the installed Nextflow release, and Nextflow.
- One container runtime supported by the workflow: Docker, Singularity, or Apptainer. Docker Desktop is the usual local option on macOS.
- Sufficient local disk space for input FASTQs, container images, the Nextflow work directory, and the published results. Do not remove the work directory until results have passed review.
- Access to all container images used by the selected release. A public source repository does not guarantee anonymous access to every container image; resolve registry authorization with the image owner before launching a production dataset.

Confirm the basic tools before setting up the run:

```bash
git --version
java -version
nextflow -version
docker info
```

```bash
git --version
java -version
nextflow -version
docker info
# or for HPC systems:
singularity --version
```

## Prepare the workflow

Clone the approved tagged release so the selected assay preset and primer files are available locally. This guide uses the `v2.5.0` release; use a release approved and validated by your laboratory for each analysis.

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

Include the controls required by the laboratory protocol. The selected preset supplies the organism and primer configuration, so do not add an `organism` column to this samplesheet unless it is required by a validated local configuration.

## Test the workflow

Before running production data, validate your setup with test data. A template test samplesheet is provided in the repository root as `test-samplesheet.csv`. Update the FASTQ file paths to point to your test dataset. From the workflow checkout directory, copy and run:

```bash
cd $HOME/mva-v2.5.0

nextflow run main.nf \
    -profile docker \
    -params-file assets/presets/ilmn-sc2-artic-v5.3.2.yml \
    --input test-samplesheet.csv \
    --outdir ./results/TEST_artic \
    -resume
```

This allows you to confirm that the workflow, container runtime, and output handling work correctly before processing production samples. Review the test results using the same guidance as production runs, then move to production analysis with confidence.

## Run the workflow

From the workflow checkout, set locations for the samplesheet, selected assay preset, and result directory. Use the preset to define the organism, platform, and primer configuration; leave only run-specific paths and runtime options on the command line.

### Example: SARS-CoV-2 ARTIC v5.3.2

The following command is an example for the bundled SARS-CoV-2 ARTIC v5.3.2 preset:

```bash
nextflow run /absolute/path/to/mva-v2.5.0/main.nf \
    -profile docker \
    -params-file /absolute/path/to/mva-v2.5.0/assets/presets/ilmn-sc2-artic-v5.3.2.yml \
    --input /absolute/path/to/artic-samplesheet.csv \
    --outdir /absolute/path/to/results/RUN01_artic \
    -resume
```

This example preset sets `platform` to `illumina`, `organism` to `SARS-CoV-2`, and configures the matching ARTIC v5.3.2 primer FASTA and BEDPE files. To run another validated assay, replace the example parameter file and input/output paths with the approved preset and run locations for that assay. Confirm that the preset's organism and primer files match the wet-lab assay before launching a production run.

For overlapping-amplicon assays, accurate primer trimming is critical. The workflow removes both sequencing adapters and assay-specific primer sequences before assembly. Primers must not contribute to the consensus sequence; only observed bases from the genome should be included. The workflow provides a limited set of bundled presets for convenience; however, it is entirely your responsibility to select the correct preset for your laboratory's protocol or to provide and validate your own BEDPE and FASTA primer file combination. Ensure the selected preset's primer files match the exact wet-lab protocol version and primer design used to generate the sequencing library. If you add a new BEDPE and FASTA primer file combination, validate that they are correct and that they precisely match your laboratory's protocol before using them in production. Mismatched or incorrect primer files will corrupt the consensus sequence and render results unsuitable for any downstream use.

Use an approved parameter file for assay and workflow settings. Add a command-line parameter only when intentionally overriding that file for a validated local process; retain the resulting `pipeline_info/params_*.json` with the run record.

### Resume an interrupted run

Retain the original Nextflow work directory and rerun the same command with the same samplesheet, result directory, and `-resume` option. Nextflow will reuse successfully completed tasks. Do not use `-resume` after changing FASTQ content, samplesheet identities, the preset, primer files, or workflow release; create a new result directory for a materially changed analysis.

## Pipeline steps

The selected single-virus overlapping-amplicon preset uses the following high-level analysis sequence:

1. Validates the samplesheet and selects the Illumina workflow.
2. Performs raw-read quality assessment and captures quality metrics for MultiQC.
3. Trims sequencing adapters and assay-specific primer sequences.
4. Runs the IRMA assembly module configured for the selected organism.
5. Produces consensus sequences, coverage and minor-allele tables, and BAM-derived processing outputs.
6. Produces Amplicov coverage text and HTML reports when the selected preset provides a primer BEDPE file and required assembly outputs are available.
7. Compiles miniQC and MultiQC, then records parameters, software versions, and Nextflow execution information.

## Review results and interpret data

Begin with the control samples, then review each specimen in the context of read quality, primer and amplicon coverage, consensus sequence, and laboratory acceptance criteria. A single output file or lineage assignment is not sufficient to establish a biological or clinical conclusion.

### Key result locations

All locations below are relative to the `--outdir` value.

| Location                                                                            | Use in review                                                                                                                                                                                                                                             |
| ----------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `multiqc/multiqc_report.html`                                                       | Project-level review of read, trimming, miniQC, and available pipeline QC metrics.                                                                                                                                                                        |
| `fastqc/`                                                                           | Per-FASTQ raw-read reports. These describe untrimmed reads, so adapter or low-quality warnings should be interpreted as pre-trimming observations.                                                                                                        |
| `IRMA/`                                                                             | Per-sample IRMA directories, including amended consensus FASTA files, coverage tables, and minor-allele tables.                                                                                                                                           |
| `samtools/`                                                                         | BAM and BAM index files (`.bam`, `.bam.bai`) containing the initial reference alignment. Use these for read-level visualization, coverage inspection, and troubleshooting anomalies in the assembly. Compatible with samtools and most alignment viewers. |
| `Amplicov/`                                                                         | Amplicon-coverage text and HTML reports for assembled targets. Produced when the selected preset configures a primer BEDPE file; the ARTIC example does.                                                                                                  |
| `pipeline_info/params_*.json`                                                       | Exact parameter values used for the run.                                                                                                                                                                                                                  |
| `pipeline_info/nf_core_pipeline_software_mqc_versions.yml`                          | Software-version provenance.                                                                                                                                                                                                                              |
| `pipeline_info/samplesheet.valid.csv`                                               | The samplesheet validated by the workflow.                                                                                                                                                                                                                |
| `pipeline_info/execution_report_*.html`, `execution_trace_*.txt`, and related files | Runtime, resource-use, and troubleshooting records.                                                                                                                                                                                                       |

The MultiQC report includes miniQC Genome Length and coverage sections. miniQC status is based only on genome representation against the canonical reference; use read counts, mapped-read percentage, and coverage as supporting context. See the [output guide](output.md#miniqc) for detailed status and plot interpretation.

### Quality and control assessment

Review the following evidence together:

- **Read quality:** Use MultiQC and FastQC to identify low sequence yield, unusual base-quality profiles, excessive adapter content, or samples that differ markedly from the run. FastQC is calculated on untrimmed reads; its adapter warnings alone do not demonstrate a failed analysis.
- **Controls:** Apply the assay protocol and local quality-system requirements to each positive, no-template, extraction, or specimen control. Investigate unexpected signal in negative controls before using specimen results.
- **Genome recovery:** Review IRMA coverage tables, consensus sequences, and Amplicov reports for breadth of coverage, depth, amplicon dropouts, and unexplained gaps. Interpret low coverage or a partial consensus as insufficient sequence recovery unless the laboratory's validated criteria state otherwise.
- **Primer coverage:** Use Amplicov reports, when produced, to identify poorly represented amplicons or unexplained coverage gaps. Confirm that the selected preset matches the wet-lab primer version before interpreting an amplicon-specific pattern.

For a specimen to proceed to surveillance-oriented downstream analysis, its controls should be acceptable and its target-specific assembly and coverage should meet the laboratory's predefined criteria. Preserve the consensus, coverage tables, `params_*.json`, validated samplesheet, software versions, and workflow release with any downstream sequence result.

## Optional virus classification and QC outputs

For the SARS-CoV-2 ARTIC example, append `--classify true` to the run command to enable supported classification. The workflow uses Nextclade for clade assignment, mutation calling, and sequence QC, and Pangolin for lineage assignment. Classification is currently supported only for SARS-CoV-2 and RSV single-organism runs; do not add `--classify` to another assay unless its organism is supported. The Nextclade dataset is requested as `latest` by the current workflow, so record the run date and software/dataset versions when comparing classification results over time.

When classification is enabled, review `pangolin/`, `nextclade/`, `compileqc/`, and `combineqc/qc_report.csv` alongside the underlying consensus and coverage evidence. Classification output is not a diagnosis or a substitute for the laboratory's review policy.

## Optional combined IRMA results tables

The `--hadoop` parameter enables the creation of convenient combined tables that summarize IRMA results across all samples. When enabled, the workflow generates CSV files that aggregate consensus sequences, coverage statistics, and minor-allele calls, making it easier to review results at scale without navigating individual sample directories.

To enable combined IRMA tables, add `--hadoop true` to your command:

```bash
nextflow run /absolute/path/to/mva-v2.5.0/main.nf \
    -profile docker \
    -params-file /absolute/path/to/mva-v2.5.0/assets/presets/ilmn-sc2-artic-v5.3.2.yml \
    --input /absolute/path/to/artic-samplesheet.csv \
    --outdir /absolute/path/to/results/RUN01_artic \
    --hadoop true \
    -resume
```

When enabled, review the combined tables under `--outdir` alongside the per-sample IRMA directories. These tables provide a convenient overview but do not replace detailed review of individual sample assemblies, coverage, and control performance.

## Troubleshooting

| Observation                               | Likely cause                                                                                                                                    | Action                                                                                                                                                                                           |
| ----------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Samplesheet validation fails              | Missing header, whitespace in sample name or file path, incorrect FASTQ extension, or nonexistent file                                          | Compare the sheet with the example above. Use absolute paths and confirm each file with `ls -lh /path/to/file.fastq.gz`.                                                                         |
| Container pull or authorization fails     | No network access, unavailable registry, or missing permission for a configured image                                                           | Confirm network access and that Docker, Apptainer, or Singularity can reach the required registry. Request authorized registry access from the image owner; do not substitute unreviewed images. |
| `Amplicov/` is absent                     | The selected preset does not configure a primer BEDPE file, the BEDPE path is unavailable, or no valid assembly BAM and IRMA type were produced | Confirm the selected preset and inspect IRMA task outputs and `.nextflow.log`.                                                                                                                   |
| Results are incomplete after interruption | A transient task, storage, network, or runtime failure stopped the run                                                                          | Correct the underlying issue, retain the work and output directories, and repeat the exact launch command with `-resume`.                                                                        |
| Results differ from a prior run           | Inputs, workflow release, preset, container image, or runtime environment changed                                                               | Compare `pipeline_info/params_*.json`, `nf_core_pipeline_software_mqc_versions.yml`, `samplesheet.valid.csv`, and the recorded Git tag before interpreting a biological difference.              |

For unresolved failures, retain the full terminal error, `.nextflow.log`, `pipeline_info/execution_report_*.html`, `pipeline_info/execution_trace_*.txt`, the command used, and the workflow tag when requesting support. Do not share identifiable data or credentials in support requests.

## Related resources

- [MVA public repository](https://github.com/cdcgov/mva)
- [Molecular Loop multipathogen guide](usage.md)
- [Repository output guidance](output.md)
