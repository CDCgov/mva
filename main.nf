#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    cdcgov/mva
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/cdcgov/mva not yet.......
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CONFIG FILES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

ch_multiqc_config          = Channel.fromPath("$projectDir/assets/multiqc_config.yml", checkIfExists: true)
ch_multiqc_custom_config   = params.multiqc_config ? Channel.fromPath( params.multiqc_config, checkIfExists: true ) : Channel.empty()
ch_multiqc_logo            = params.multiqc_logo   ? Channel.fromPath( params.multiqc_logo, checkIfExists: true ) : Channel.empty()
ch_multiqc_custom_methods_description = params.multiqc_methods_description ? file(params.multiqc_methods_description, checkIfExists: true) : file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { FASTQC                  } from "$projectDir/modules/nf-core/fastqc/main"
include { MULTIQC                 } from "$projectDir/modules/nf-core/multiqc/main"
include { PREPARE_IRMA_MODULES    } from "$projectDir/modules/local/irma/prepare"
include { ILLUMINA_MVA            } from "$projectDir/workflows/illumina"
include { PACBIO_MVA              } from "$projectDir/workflows/pacbio"
include { NANOPORE_MVA            } from "$projectDir/workflows/nanopore"
include { PIPELINE_INITIALISATION } from "$projectDir/subworkflows/local/utils_nfcore_mva_pipeline"
include { PIPELINE_COMPLETION     } from "$projectDir/subworkflows/local/utils_nfcore_mva_pipeline"
include { softwareVersionsToYAML  } from "$projectDir/subworkflows/nf-core/utils_nfcore_pipeline"
include { paramsSummaryMap        } from 'plugin/nf-validation'
include { paramsSummaryMultiqc    } from "$projectDir/subworkflows/nf-core/utils_nfcore_pipeline"
include { methodsDescriptionText  } from "$projectDir/subworkflows/local/utils_nfcore_mva_pipeline"
include { ASSIGN_ORGANISMS        } from "$projectDir/subworkflows/local/assign_organisms"
include { VIRUS_CLASSIFY           } from "$projectDir/subworkflows/local/virus_classify"
// include { HADOOPPROCESSING        } from "$projectDir/modules/local/hadoopprocessing/main"
include { HADOOP_PROCESS        } from "$projectDir/modules/local/hadoopprocessing/process"
include { HADOOP_CONCAT        } from "$projectDir/modules/local/hadoopprocessing/concat"
include { MINIQC_GENOME_LENGTH } from "$projectDir/modules/local/miniQC/genome_length"
include { MINIQC_COVERAGE } from "$projectDir/modules/local/miniQC/coverage"
include { MINIQC_OUTCOME } from "$projectDir/modules/local/miniQC/outcome"
include { validateParameters } from 'plugin/nf-schema'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Shared helper: expand multi-organism samplesheet to per-organism records
// Creates meta.org but does NOT apply orgMappings (platform-specific)
//
def normalize_organism_list(orgs) {
    def normalized = orgs ?: []
    // Prefer species-level AdV calls over generic ADV to avoid duplicate downstream assembly.
    def advSpecies = normalized.findAll { it ==~ /ADV_[A-F]/ }
    if (advSpecies) {
        normalized = normalized.findAll { it != 'ADV' }
    }
    return normalized
}

def expand_organisms(ch_input) {
    if (params.multiorg || params.organism == 'multipathogen') {
        return ch_input.flatMap { meta, reads ->
            def orgs = normalize_organism_list(meta.orgs ?: [])
            if (orgs) {
                orgs.collect { o -> [ meta + [org: o], reads ] }
            } else {
                [ [meta, reads] ]
            }
        }
    } else {
        return ch_input.map { meta, reads ->
            [ meta + [org: params.organism ?: (meta.orgs ? meta.orgs[0] : '')], reads ]
        }
    }
}

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow CDCGOV_MVA {

    take:
    samplesheet // channel: samplesheet read in from --input

    main:
    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()
    ch_consensus = Channel.empty()
    ch_virustype = Channel.empty()
    ch_mva_output = Channel.empty()
    ch_irma_cov = Channel.empty()
    ch_irma_alleles = Channel.empty()
    ch_fastp_json = Channel.empty()
    ch_unsupported_organisms = Channel.empty()

    // A value channel reuses the same optional modules for every sample.
    ch_irma_custom_modules = Channel.value(tuple([], []))
    if (params.irma_custom_modules) {
        def archive_source = params.irma_custom_modules.toString()
        def remote_archive = archive_source.contains('://')
        if (remote_archive) {
            def archive_uri = new URI(archive_source)
            if (archive_uri.scheme != 'https' || !archive_uri.host || archive_uri.userInfo) {
                error '--irma_custom_modules must be a local archive path or public HTTPS archive URL without credentials'
            }
        }
        def archive_file = file(archive_source)
        if (!remote_archive && !archive_file.isFile()) {
            error "Custom IRMA module archive not found: ${archive_source}"
        }
        if (!(workflow.containerEngine in ['docker', 'podman', 'singularity', 'apptainer'])) {
            error '--irma_custom_modules requires Docker, Podman, Singularity, or Apptainer with a shared local work directory'
        }
        if (workflow.workDir.toUri().scheme != 'file') {
            error '--irma_custom_modules requires a shared local work directory for container bind mounts'
        }
        PREPARE_IRMA_MODULES(
            archive_source,
            archive_file // Nextflow stages a local archive or downloads a remote one before preparation.
        )
        ch_irma_custom_modules = PREPARE_IRMA_MODULES.out.modules.map { modules_dir ->
            // Container bind mounts need absolute host paths, not staged input names.
            def bindings = modules_dir.toFile().listFiles()
                .findAll { it.isDirectory() }
                .sort { it.name }
                .collect { [name: it.name, source: it.absolutePath] }
            tuple(bindings, modules_dir)
        }
    }

    if ( !params.multiorg && !params.organism ) {
        error """
        --organism is required unless --multiorg is enabled.

        Either:
          • supply --organism <name>
          • OR run with --multiorg
        """
    }

    // I think for the multipathogen test, we should check the reads up front then add a piece of metadata to the samplesheet
    
    if ( params.multiorg) {
        def ss_dedup = samplesheet.map{ meta, reads -> 
                                    [ meta + [organism: 'multipathogen'], 
                                    reads.unique() ]  // It may better to do this in the utils_nfcore_mva_pipeline. Not sure but noting here
                                  }.unique()
        ASSIGN_ORGANISMS(ss_dedup)
        ss_with_org = ASSIGN_ORGANISMS.out.assignments
        ch_versions = ch_versions.mix(ASSIGN_ORGANISMS.out.versions.first())
        ss_with_org = ASSIGN_ORGANISMS.out.assignments
        ch_versions = ch_versions.mix(ASSIGN_ORGANISMS.out.versions.first())
    } else {
        ss_with_org = samplesheet.map{ meta, reads -> [ meta + [orgs: [params.organism ?: meta.organism] ], reads ]}
    }
    
    //
    // MODULE: Run FastQC
    //
    FASTQC (
        ss_with_org
    )
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect{it[1]})
    ch_versions = ch_versions.mix(FASTQC.out.versions.first())

    // Expand to per-organism records (creates meta.org field)
    // Each platform workflow will then apply its own orgMappings
    ch_per_org = expand_organisms(ss_with_org)
    def ch_miniqc_expected = ch_per_org.map { meta, reads -> tuple([meta.id, meta.org ?: ''], meta) }

    // Platform provided on command line
    if (params.platform.toLowerCase() == 'illumina') {
        ILLUMINA_MVA(ch_per_org, ch_irma_custom_modules)
        ch_mva_output = ILLUMINA_MVA.out
        ch_unsupported_organisms = ILLUMINA_MVA.out.unsupported_organisms
        ch_unsupported_organisms = ILLUMINA_MVA.out.unsupported_organisms
    } else if (params.platform.toLowerCase() == 'nanopore') {
        NANOPORE_MVA(ch_per_org, ch_irma_custom_modules)
        ch_mva_output = NANOPORE_MVA.out
        ch_unsupported_organisms = NANOPORE_MVA.out.unsupported_organisms
        ch_unsupported_organisms = NANOPORE_MVA.out.unsupported_organisms

    } else if (params.platform.toLowerCase() == 'pacbio') {
        PACBIO_MVA(ch_per_org, ch_irma_custom_modules)
        ch_mva_output = PACBIO_MVA.out
    }

        ch_multiqc_files = ch_multiqc_files.mix(ch_mva_output.mqc)
        ch_versions = ch_versions.mix(ch_mva_output.versions)
        ch_consensus = ch_mva_output.consensus
        ch_virustype = ch_mva_output.irma_type
        ch_irma_cov = ch_mva_output.irma_cov
        ch_irma_alleles = ch_mva_output.irma_alleles
        ch_fastp_json = ch_mva_output.fastp_json
        ch_irma_bam = ch_mva_output.bam
        ch_amplicon_cov = ch_mva_output.amplicon_cov

        def ch_miniqc_records = ch_miniqc_expected
            .join(
                ch_mva_output.irma_dir.map { meta, irma_dir -> tuple([meta.id, meta.org ?: ''], irma_dir) },
                by: 0,
                remainder: true
            )
            .join(
                ch_consensus.map { meta, consensus -> tuple([meta.id, meta.org ?: ''], consensus) },
                by: 0,
                remainder: true
            )
            .join(
                ch_virustype.map { meta, irma_type -> tuple([meta.id, meta.org ?: ''], irma_type) },
                by: 0,
                remainder: true
            )
            .join(
                ch_unsupported_organisms.map { meta -> tuple([meta.id, meta.org ?: ''], true) },
                by: 0,
                remainder: true
            )
            .filter { key, meta, irma_dir, consensus, irma_type, unsupported -> meta != null }

        def ch_miniqc_genome_length = ch_miniqc_records
            .filter { key, meta, irma_dir, consensus, irma_type, unsupported -> irma_dir && consensus && irma_type?.trim() }
            .map { key, meta, irma_dir, consensus, irma_type, unsupported -> tuple(meta, consensus, irma_type, irma_dir) }
        def ch_miniqc_outcomes = ch_miniqc_records
            .filter { key, meta, irma_dir, consensus, irma_type, unsupported -> !(irma_dir && consensus && irma_type?.trim()) }
            .map { key, meta, irma_dir, consensus, irma_type, unsupported ->
                def selectedOrganisms = meta.orgs instanceof Collection ? meta.orgs : meta.orgs ? [meta.orgs] : []
                def qcStatus = 'Fail'
                def statusDetail = 'No IRMA consensus produced'

                if (unsupported) {
                    qcStatus = 'Skipped'
                    statusDetail = "Unsupported organism for ${params.platform.capitalize()}"
                } else if (!selectedOrganisms) {
                    qcStatus = 'Skipped'
                    statusDetail = 'No organisms identified for assembly'
                } else if (!irma_dir) {
                    qcStatus = 'Skipped'
                    statusDetail = 'Assembly was not started for this target'
                } else if (!consensus) {
                    statusDetail = 'No IRMA consensus produced'
                } else if (!irma_type?.trim()) {
                    statusDetail = 'IRMA type unavailable'
                }

                tuple(meta, qcStatus, statusDetail)
            }
        MINIQC_GENOME_LENGTH(ch_miniqc_genome_length)
        MINIQC_OUTCOME(ch_miniqc_outcomes)
        ch_multiqc_files = ch_multiqc_files.mix(MINIQC_GENOME_LENGTH.out.mqc)
        ch_multiqc_files = ch_multiqc_files.mix(MINIQC_OUTCOME.out.mqc)
        MINIQC_COVERAGE(MINIQC_GENOME_LENGTH.out.coverage_data.collect())
        ch_multiqc_files = ch_multiqc_files.mix(MINIQC_COVERAGE.out.mqc)

        // Normalize organism field across all outputs for downstream Hadoop processing
        // Derive meta.org from: existing meta.org, or params.organism (single-org), or first of meta.orgs (multiorg), or empty string fallback
        def normalize_org = { meta ->
            def org = meta.org
            if (!org) {
                org = params.organism ?: (meta.orgs ? meta.orgs[0] : '')
            }
            meta + [org: org]
        }

        // Create normalized channels for Hadoop block
        def irma_dir_norm = ch_mva_output.irma_dir.map { meta, dir -> [normalize_org(meta), dir] }
        def irma_type_norm = ch_mva_output.irma_type.map { meta, type -> [normalize_org(meta), type] }
        def amplicon_cov_norm = ch_mva_output.amplicon_cov.map { meta, cov -> [normalize_org(meta), cov] }
        def ch_virustype_norm= ch_virustype.map { meta, type -> [normalize_org(meta), type] }


    if (params.classify) {
        VIRUS_CLASSIFY(ch_consensus, ch_virustype, ch_irma_cov, ch_irma_alleles, ch_fastp_json, ch_irma_bam, ch_amplicon_cov)
        ch_versions = ch_versions.mix(VIRUS_CLASSIFY.out.versions)
    }

    // used to populate some files to identify where the data lives
    def absoluteOutdir = file(params.outdir).toAbsolutePath() 

    if (params.hadoop) {
        ch_inputloc = Channel.fromPath(params.input)
        ch_outloc = Channel.fromPath(params.outdir)

        // Join all the files togeher based on the id string
        def irma_keyed = irma_dir_norm.map { meta, dir ->
            // treat missing org as empty string like you've done before
            def key = [ meta.id, meta.org ?: '' ]
            tuple(key, meta, dir)
        }
        // one of these for each element we want to summarize--here we're only adding amplicov
        def amplicov_keyed = amplicon_cov_norm.map { meta, cov ->
            def key = [ meta.id, meta.org ?: '' ]
            tuple(key, cov)
        }

        def hadoop_input = irma_keyed 
            .join(amplicov_keyed, by: 0, remainder: true)
            .map { key, meta, dir, cov ->
                tuple(meta, dir, cov ?: [])
            }
        
        HADOOP_PROCESS(hadoop_input, absoluteOutdir)
        def modfiles = HADOOP_PROCESS.out.files.collect() // All the files will go into the concat module
        
        // This should collect all the different types of organism-specific language in the filenames, 
        // e.g. "RSV," "RSV_AD," "SARS-CoV-2"--IRMA uses module names and also ctype names for different files
        def filestems = ch_virustype_norm
            .map { meta, irma_type -> irma_type ? [meta.org ?: ''] + [irma_type] : null }
            .filter { it != null }
            .flatten()
            .unique()  
            .collect()                 
            .map{ list -> list.findAll { it } .sort{ a, b -> b.size() <=> a.size() } } //filter nulls, then sort by length; important for prioritizing longer matches
            .map{ it.join(' ') } 
            .ifEmpty { ['SARS-CoV-2', 'RSV_AD', 'RSV_BD', 'RSV'] }
        
        // This should get all the runids here (i currenly only expect one) multiples get sep by '-'
        def fileprefix = irma_dir_norm
                    .map{ meta, dir -> meta.runid}
                    .unique()
                    .collect()
                    .map{ it.sort().join('-') }
                    .ifEmpty { ['HADOOP'] }
        HADOOP_CONCAT(modfiles, filestems, fileprefix)
        
    }
    //
    // Collate and save software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(storeDir: "${params.outdir}/pipeline_info", name: 'nf_core_pipeline_software_mqc_versions.yml', sort: true, newLine: true)
        .set { ch_collated_versions }

    //
    // MODULE: MultiQC
    //
    summary_params                        = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary                   = Channel.value(paramsSummaryMultiqc(summary_params))


    ch_multiqc_custom_methods_description = params.multiqc_methods_description ? file(params.multiqc_methods_description, checkIfExists: true) : file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = Channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files                      = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_files                      = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files                      = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: false))

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList()
    )

    emit:
    multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html



}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    // This retuens our 'samplesheet' channel and our 'versions' channel
    PIPELINE_INITIALISATION (
        params.version,
        params.help,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input
    )

    //
    // WORKFLOW: Run main workflow
    //
    CDCGOV_MVA (
        PIPELINE_INITIALISATION.out.samplesheet
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        params.hook_url,
        CDCGOV_MVA.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
