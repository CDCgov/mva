#!/usr/bin/env nextflow

nextflow.enable.dsl=2

include {SEQTK_SAMPLE as SEQTK          } from "$projectDir/modules/nf-core/seqtk/sample/main"
include {IRMA_ASSEMBLE                  } from "$projectDir/modules/local/irma/assemble"
include {FASTP                          } from "$projectDir/modules/nf-core/fastp/main"
include {BBDUK_TRIM                     } from "$projectDir/subworkflows/local/bbduk_trim"
 include {PROCESS_BAMS                   } from "$projectDir/subworkflows/local/process_bams"
include {AMPLICOV                       } from "$projectDir/modules/local/amplicov/amplicov"

/* This is the main body of the Nanopore workflow
*/

workflow NANOPORE_MVA {

    take:
    samplesheet //this is a channel that is passed into workflow
    custom_irma_modules

    main:
    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()


    // def primer_fasta = "$projectDir/$params.primer_fasta"
    // def primer_bedpe = "$projectDir/$params.primer_bedpe"

    // Account for files that may be only present in the assets directory
    def primer_fasta = ''
    def primer_bedpe = ''

    if (file(params.primer_bedpe).exists()) {
        primer_bedpe = file(params.primer_bedpe)
    } else if (file("${projectDir}/${params.primer_bedpe}").exists()) {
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

    if (file(params.sequencer_fasta).exists()) {
        sequencer_fasta = file(params.sequencer_fasta)
    } else if (file("${projectDir}/${params.sequencer_fasta}").exists()) {
        sequencer_fasta = file("${projectDir}/${params.sequencer_fasta}")
        println "Using primer fasta file from project directory: ${sequencer_fasta}"
    } else {
        error "Neither the specified sequencer fasta file nor the one in the project directory exists: ${params.sequencer_fasta} and ${projectDir}/${params.sequencer_fasta}"
    }
    //

    BBDUK_TRIM(samplesheet, sequencer_fasta) //add barcode sequences (sequencer_fasta) instead of primer_fasta
    ch_versions = ch_versions.mix(BBDUK_TRIM.out.versions.first())
    ch_multiqc_files = ch_multiqc_files.mix(BBDUK_TRIM.out.mqc)

    FASTP(BBDUK_TRIM.out.reads,[],false,false,false)
    ch_versions = ch_versions.mix(FASTP.out.versions.first())
    ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json).collect{it[1]}

    // Subsample step
    /*
    Subsample to 1M pairs of reads that passed QC above. So that assembly doesn't take forever
    - input
        - trimstep.out.reads
        - sample_size  (sample_size should prob be 1000000, set elsewhere)

    - output
        - reads (meta and fastq.gz)
        - versions
    */
    // Note: SEQTK_SAMPLE takes in a tuple of [ meta, reads, sample_size ] .
    //  If it were me, I'd have made the sample_size a separate input, but it's not--it is *part of the tuple*.
    //  That's th reason for the .combine() bit--1000 has to be appended to every output of the input channel
    ch_trimmedreads = FASTP.out.reads

    if (params.subsample > 0 ) {
        SEQTK(ch_trimmedreads.combine(Channel.value(params.subsample))) // Default params.subsample currenly in nextflow.config
        ch_versions = ch_versions.mix(SEQTK.out.versions.first())
        ch_trimmedreads = SEQTK.out.reads
    }

    //IRMA assembly step
    /*
    - Input
        - subsample.out.reads (already expanded per-org from main.nf with meta.org)
    - Output
        - dir (this is an endpoint--need to set publishDir)
        - bam (F1 BAM for amplicov)
        - consensus (fasta)
        - irma_type (header to use in amplicov)
        - versions
    */

    // Nanopore-specific organism to IRMA module mappings
    def orgMappings = [
        'SARS-CoV-2': 'CoV-minion-long-reads',
        'MERS-CoV'  : 'CoV-minion-long-reads',
        'RSV'       : 'RSV'
    ]

    // Apply platform-specific organism mappings to create irma_module
    // Input stream from main.nf already has meta.org field
    def ch_per_org = ch_trimmedreads
        .map { meta, reads ->
            def irmamod = orgMappings.containsKey(meta.org) ? orgMappings[meta.org] : null
            [ meta + [irma_module: irmamod], reads ]
        }
        .filter { meta, reads -> meta.irma_module != null }
    
    // Warn about unmapped organisms
    def ch_unsupported_organisms = ch_trimmedreads
        .map { meta, reads ->
            def irmamod = orgMappings.containsKey(meta.org) ? orgMappings[meta.org] : null
            [ meta, irmamod ]
        }
        .filter { meta, mod -> mod == null }
        .view { meta, mod -> "WARNING-${meta.id}: Organism '${meta.org}' not supported in Nanopore! IRMA will be skipped" }
        .map { meta, mod -> meta }

    irma_config = params.irma_external_config ? Channel.fromPath(params.irma_external_config) : []
    IRMA_ASSEMBLE(ch_per_org, '', irma_config, custom_irma_modules)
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
        // Match BAM and irma_type by stable sample key to avoid cross-sample pairing
        def amplicov_bam_input = PROCESS_BAMS.out.bam
            .map { meta, bam -> tuple([meta.id, meta.org ?: ''], meta, bam) }
            .join(
                irma_type_filtered.map { meta, irma_type -> tuple([meta.id, meta.org ?: ''], meta, irma_type) },
                by: 0
            )
            .map { key, bam_meta, bam, type_meta, irma_type -> tuple(bam_meta, bam) }

        def amplicov_type_input = PROCESS_BAMS.out.bam
            .map { meta, bam -> tuple([meta.id, meta.org ?: ''], meta, bam) }
            .join(
                irma_type_filtered.map { meta, irma_type -> tuple([meta.id, meta.org ?: ''], meta, irma_type) },
                by: 0
            )
            .map { key, bam_meta, bam, type_meta, irma_type -> tuple(type_meta, irma_type) }

        AMPLICOV(amplicov_bam_input, amplicov_type_input, primer_bedpe)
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
    fastp_json = FASTP.out.json
    unsupported_organisms = ch_unsupported_organisms
}
