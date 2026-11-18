/* Trimming workflow for BBDUK */

include {BBMAP_BBDUK as BBDUK_TRIM_1     } from "$projectDir/modules/nf-core/bbmap/bbduk/main"
include {BBMAP_BBDUK as BBDUK_TRIM_2     } from "$projectDir/modules/nf-core/bbmap/bbduk/main"


workflow BBDUK_TRIM {
    take:
    reads
    primer_file

    main:
    // Settings are managed by /conf/modules*.config
    //   Note: had to set the ext.prefix variable, otherwise the second bbduk process woulsd
    //      be using the literal same filenames for in1= and out2=
    ch_multiqc_files  = Channel.empty()

    BBDUK_TRIM_1(reads, primer_file)
    ch_multiqc_files = ch_multiqc_files.mix(BBDUK_TRIM_1.out.log.collect{it[1]})

    BBDUK_TRIM_2(BBDUK_TRIM_1.out.reads, primer_file)
    ch_multiqc_files = ch_multiqc_files.mix(BBDUK_TRIM_2.out.log.collect{it[1]})

    emit:
    reads    = BBDUK_TRIM_2.out.reads
    versions = BBDUK_TRIM_2.out.versions
    mqc      = ch_multiqc_files
}
