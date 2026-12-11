#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include {SEQTK_SAMPLE as SEQTK          } from "$projectDir/modules/nf-core/seqtk/sample/main"
include {IRMA_ASSEMBLE                  } from "$projectDir/modules/local/irma/assemble"
include {FASTP; FASTP as FASTP_TRIM_30  } from "$projectDir/modules/nf-core/fastp/main"
include {BBDUK_TRIM                     } from "$projectDir/subworkflows/local/bbduk_trim"
include {AMPLICOV                       } from "$projectDir/modules/local/amplicov/amplicov"
include {PROCESS_BAMS                   } from "$projectDir/subworkflows/local/process_bams"

workflow PACBIO_MVA {

    take:
    samplesheet
    custom_irma_modules

    main:
    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    // Account for files that may be only present in the assets directory
    def primer_fasta = ''
    def primer_bedpe = ''
    def ch_fastp_json = Channel.empty()

    if (params.amplificationtype == 'molloop') {

        FASTP_TRIM_30(samplesheet,[],false,false,false)
        ch_versions = ch_versions.mix(FASTP_TRIM_30.out.versions.first())
        ch_multiqc_files = ch_multiqc_files.mix(FASTP_TRIM_30.out.json.collect{it[1]})
        ch_trimmedreads = FASTP_TRIM_30.out.reads
        ch_fastp_json = FASTP_TRIM_30.out.json

    } else {

        if (file(params.primer_bedpe).exists()) {
            primer_bedpe = file(params.primer_bedpe)
        } else if  (file("${projectDir}/${params.primer_bedpe}").exists()) {
            primer_bedpe = file("${projectDir}/${params.primer_bedpe}")
            println "Using BEDPE file from project directory: ${primer_bedpe}"
        } else {
            error "Neither the specified BEDPE file nor the one in the project directory exists: ${params.primer_bedpe} and ${projectDir}/${params.primer_bedpe}"
        }


        if (file(params.primer_fasta).exists()) {
            primer_fasta = file(params.primer_fasta)
        } else if (file("${projectDir}/${params.primer_fasta}").exists()) {
            primer_fasta = file("${projectDir}/${params.primer_fasta}")
            println "Using primer fasta file from project directory: ${primer_fasta}"
        } else {
            error "Neither the specified primer fasta file nor the one in the project directory exists: ${params.primer_fasta} and ${projectDir}/${params.primer_fasta}"
        }

        FASTP(samplesheet,[],false,false,false)
        ch_versions = ch_versions.mix(FASTP.out.versions.first())
        ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.collect{it[1]})
        ch_trimmedreads = FASTP.out.reads
        ch_fastp_json = FASTP.out.json

        BBDUK_TRIM(ch_trimmedreads, primer_fasta)
        ch_versions = ch_versions.mix(BBDUK_TRIM.out.versions.first())
        ch_multiqc_files = ch_multiqc_files.mix(BBDUK_TRIM.out.mqc)
        ch_trimmedreads = BBDUK_TRIM.out.reads
    }

    if (params.subsample > 0 ) {
        SEQTK(ch_trimmedreads.combine(Channel.value(params.subsample))) // Default params.subsample currenly in nextflow.config
        ch_versions = ch_versions.mix(SEQTK.out.versions.first())
        ch_trimmedreads = SEQTK.out.reads
    }

    //IRMA assembly step

    def irma_module = ''
    if (params.organism == 'SARS-CoV-2' || params.organism == 'MERS-CoV') {
        irma_module = 'CoV-pacbio'
    } else if (params.organism == 'RSV') {
        error 'RSV pacbio not configured!'
        //irma_module = 'RSV-pacbio'
    }

    irma_config = params.irma_external_config ? Channel.fromPath(params.irma_external_config) : []
    IRMA_ASSEMBLE(ch_trimmedreads, irma_module, irma_config, custom_irma_modules)
    ch_versions = ch_versions.mix(IRMA_ASSEMBLE.out.versions.first())

    // Setup a little bit of IRMA filtering so that we don't do anything with invalid outputs or scramble channels
    // Mostly this reflects that if the bam is an optional arg we need to remove samples from downstream processes
    // Since BAM is optional, processes like SAMTOOLS_SORT that depend on bam for input just won't run
    // It may still be important to circle back on these non-sample samples, particularly for some MultiQC action
    bam = IRMA_ASSEMBLE.out.bam
    irma_type = IRMA_ASSEMBLE.out.irma_type
    consensus = IRMA_ASSEMBLE.out.consensus
    // This prevents rogue irma_types from triggering amplicov downstream
    irma_type_filtered = irma_type.filter { meta, irma_type -> irma_type && irma_type.trim() }

    // Placeholder in case we end up doing something different or have to filter
    bam_filtered = bam
    consensus_filter = consensus

    // Pull, sort, and index the F1 BAM files
    PROCESS_BAMS(bam_filtered)
    ch_versions = ch_versions.mix(PROCESS_BAMS.out.versions.first())

    //Amplicov step
    ch_amplicov = Channel.empty()
    if (params.primer_bedpe) {
        AMPLICOV(PROCESS_BAMS.out.bam, irma_type_filtered, primer_bedpe)
        ch_amplicov = AMPLICOV.out.coverage
        ch_versions = ch_versions.mix(AMPLICOV.out.versions.first())
    }

    emit:
    versions = ch_versions
    mqc      = ch_multiqc_files
    consensus = IRMA_ASSEMBLE.out.consensus
    irma_type = IRMA_ASSEMBLE.out.irma_type
    irma_cov  = IRMA_ASSEMBLE.out.coverage
    irma_alleles = IRMA_ASSEMBLE.out.minorAlleles
    irma_dir = IRMA_ASSEMBLE.out.dir
    amplicon_cov = ch_amplicov
    bam = IRMA_ASSEMBLE.out.bam
    fastp_json = ch_fastp_json

}
