/* Pull, sort, and index Bam files */

include {SAMTOOLS_SORT      } from "$projectDir/modules/nf-core/samtools/sort/main"
include {SAMTOOLS_INDEX     } from "$projectDir/modules/nf-core/samtools/index/main"


workflow PROCESS_BAMS {

    take:
    bam_unsorted
    

    main:
    // ch_multiqc_files  = Channel.empty()
    ch_versions      = Channel.empty()

    SAMTOOLS_SORT(bam_unsorted, ['',[]])
    // ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_SORT.out.log.collect{it[1]})
    ch_versions = ch_versions.mix(SAMTOOLS_SORT.out.versions.first())
    
    SAMTOOLS_INDEX(SAMTOOLS_SORT.out.bam)
    // ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_INDEX.out.log.collect{it[1]})
    ch_versions = ch_versions.mix(SAMTOOLS_INDEX.out.versions.first())

    emit:
    bam    = SAMTOOLS_SORT.out.bam
    bai    = SAMTOOLS_INDEX.out.bai
    versions = ch_versions
    // mqc      = ch_multiqc_files
}