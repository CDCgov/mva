#!/usr/bin/env nextflow

nextflow.enable.dsl=2

 include {SEQTK_SAMPLE as SEQTK          } from "$projectDir/modules/nf-core/seqtk/sample/main"
 include {IRMA_ASSEMBLE                  } from "$projectDir/modules/local/irma/assemble"
 include {FASTP; FASTP as FASTP_TRIM_30  } from "$projectDir/modules/nf-core/fastp/main"
 include {BBDUK_TRIM                     } from "$projectDir/subworkflows/local/bbduk_trim"
 include {PROCESS_BAMS                   } from "$projectDir/subworkflows/local/process_bams"
 include {AMPLICOV                       } from "$projectDir/modules/local/amplicov/amplicov"

/* This is the main body of the Illumina workflow
*/


workflow ILLUMINA_MVA {

    take:
    samplesheet
    custom_irma_modules

    main:
    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    
    // This needs to be kept up to date to indicate which module to use. It may vary from org to org and platform to platform
    // Currently IRMA Module is "AdV" and will probably be updated to ADV in the future #TODO
    def orgMappings = [
                'SARS-CoV-2': 'CoV',
                'MERS-CoV'  : 'CoV',
                'RSV'       : 'RSV',
                'HMPV'      : 'HMPV',
                'ADV'       : 'AdV',
                'ADV_A'     : 'AdV-A',
                'ADV_B'     : 'AdV-B',
                'ADV_C'     : 'AdV-C',
                'ADV_D'     : 'AdV-D',
                'ADV_E'     : 'AdV-E',
                'ADV_F'     : 'AdV-F'
    ]

  
    // Account for files that may be only present in the assets directory 
    def primer_fasta = ''
    def primer_bedpe = ''
    def ch_fastp_json = Channel.empty()

    
    // adding new fastp_trim_30 input data (corresponding to fastp module main.nf) and channel info
    // this output should skip BBDUK and go to SEQTK
    if (params.amplificationtype == 'molloop') {

        FASTP_TRIM_30(samplesheet,[],false,false,false)
        ch_versions = ch_versions.mix(FASTP_TRIM_30.out.versions.first())
        ch_multiqc_files = ch_multiqc_files.mix(FASTP_TRIM_30.out.json).collect{it[1]}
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
        ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json).collect{it[1]}
        ch_trimmedreads = FASTP.out.reads
        ch_fastp_json = FASTP.out.json

        BBDUK_TRIM(ch_trimmedreads, primer_fasta)
        ch_versions = ch_versions.mix(BBDUK_TRIM.out.versions.first())
        ch_multiqc_files = ch_multiqc_files.mix(BBDUK_TRIM.out.mqc)
        ch_trimmedreads = BBDUK_TRIM.out.reads
    }


    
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
    
    // When coinfectionboost is enabled, skip SEQTK subsampling for samples with multiple organisms
    // (co-infections) to preserve read diversity. For single-organism samples, SEQTK is still applied.
    if (params.subsample > 0 ) {
        if (params.coinfectionboost && params.multiorg) {
            // Branch samples based on organism count--this is set by ASSIGN_ORGS
            ch_branched = ch_trimmedreads.branch {
                pos_ctrl: it[0].id.contains('Positive')
                multi_org: it[0].orgs?.size() > 1   // Skip SEQTK for co-infections
                single_org: it[0].orgs?.size() <= 1 // Apply SEQTK for single organisms
            }
            
            // Run SEQTK only on single-organism samples
            ch_single_seqtk = ch_branched.single_org.combine(Channel.value(params.subsample))
            // Positive control samples are limited to 2M here--they are made such that this should not be an issue
            ch_pos_seqtk    = ch_branched.pos_ctrl.combine(Channel.value(2000000))
            ch_seqtk_input = ch_single_seqtk.mix(ch_pos_seqtk)
            SEQTK(ch_seqtk_input)
            ch_versions = ch_versions.mix(SEQTK.out.versions.first())
            
            // Merge subsampled single-org reads with untouched multi-org reads
            ch_trimmedreads = SEQTK.out.reads.mix(ch_branched.multi_org)
        } else {
            // Standard behavior: apply SEQTK to all samples regardless of organism count
            SEQTK(ch_trimmedreads.combine(Channel.value(params.subsample)))
            ch_versions = ch_versions.mix(SEQTK.out.versions.first())
            ch_trimmedreads = SEQTK.out.reads
        }
    }

    //IRMA assembly step
    /*
    - Input
        - subsample.out.reads
    - Output
        - dir (this is an endpoint--need to set publishDir)
        - bam (F1 BAM for amplicov)
        - consensus (fasta)
        - irma_type (header to use in amplicov)
        - versions
    */

    def irma_module = ''


    // irma_config = params.irma_external_config ? Channel.fromPath(params.irma_external_config) : []
    def irma_config = params.irma_external_config ? file(params.irma_external_config) : []

    // THIS IS A TEMP FIX - eventually this will go in IRMA upstream
    if (! params.irma_external_config && params.amplificationtype == 'molloop') {
        irma_config = file("${projectDir}/assets/irma_shorterread.sh")
    }
    /////////////////////////////////////////////////////////////////
    // Expansion already done in main.nf; assign platform-specific IRMA modules here.
    ch_per_org = ch_trimmedreads
        .map { meta, reads ->
            def irmamod = orgMappings.containsKey(meta.org) ? orgMappings[meta.org] : null
            [ meta + [irma_module: irmamod], reads ]
        }
        .filter { meta, reads -> meta.irma_module != null }

    def ch_unsupported_organisms = ch_trimmedreads
        .map { meta, reads -> [ meta, orgMappings.get(meta.org) ] }
        .filter { meta, mod -> mod == null }
        .view { meta, mod -> "WARNING-${meta.id}: Organism '${meta.org}' not supported! IRMA will be skipped" }
        .map { meta, mod -> meta }
    

    // ch_per_org.view()
    // single-run fallback (original behaviour) 
    IRMA_ASSEMBLE(ch_per_org, irma_module, irma_config, custom_irma_modules)
    ch_versions = ch_versions.mix(IRMA_ASSEMBLE.out.versions.first())

    bam = IRMA_ASSEMBLE.out.bam
    irma_type = IRMA_ASSEMBLE.out.irma_type
    consensus = IRMA_ASSEMBLE.out.consensus

    // Create a combined channel with only valid samples (those with irma_type)
    valid_samples = bam.join(irma_type).join(consensus)
        .filter { meta, bam, type, cons -> type && type.trim() }

    // Split back out for downstream processes
    bam_filtered = valid_samples.map { meta, bam, type, cons -> [meta, bam] }
    irma_type_filtered = valid_samples.map { meta, bam, type, cons -> [meta, type] }
    consensus_filtered = valid_samples.map { meta, bam, type, cons -> [meta, cons] }


    PROCESS_BAMS(bam_filtered)
    ch_versions = ch_versions.mix(PROCESS_BAMS.out.versions.first())


    //Amplicov step -- only if you provide a BEDPE file. This is validated above to make sure any amplicon workflow has to have primer info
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
    fastp_json = ch_fastp_json
    bam = IRMA_ASSEMBLE.out.bam
    unsupported_organisms = ch_unsupported_organisms
    unsupported_organisms = ch_unsupported_organisms
}
