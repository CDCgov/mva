import groovy.json.JsonSlurper

include { KRAKEN2_BATCH                  } from "$projectDir/modules/local/kraken2_batch/main"
include { SEQTK_SAMPLE as SEQTK          } from "$projectDir/modules/nf-core/seqtk/sample/main"


workflow ASSIGN_ORGANISMS {
    // The purpose of this workflow is to take a subset of reads from ALL samples 
    // and classify them in order to properly select the numbe of IRMA runs we'll need
    // to do later. 

    take:
    ch_alldata // samplesheet channel: [ val(meta), [ bam ] ]

    main:
    ch_versions = Channel.empty()
    

    // Load in a JSON file containins parameters to select an organism. It is a list of maps. 
    // The title of each map is the "organism"--originally meant to reflect IRMA module names,
    // but we may need to reconsisder
    //TODO: reconsider naming schema
    
    def taxaCfgFile = ''
    if (file(params.assign_org_conf).exists()) {
            taxaCfgFile = file(params.assign_org_conf)
        } else if  (file("${projectDir}/${params.assign_org_conf}").exists()) {
            taxaCfgFile = file("${projectDir}/${params.assign_org_conf}")
            println "Using taxaCfgFile file from project directory: ${params.assign_org_conf}"
        } else {
            error "Neither the specified taxaCfgFile file nor the one in the project directory exists: ${params.assign_org_conf} and ${projectDir}/${params.assign_org_conf}"
        }

    def taxaCfg = new JsonSlurper().parse(taxaCfgFile) as Map   


    //TODO: Think about reading in the IRMA config files to come up with sane values here... or at least look at them once
    SEQTK(ch_alldata.combine(Channel.value(100000)))
    ch_ssdata = SEQTK.out.reads


    // This module is meant to process ALL the samples on one node, rather than doling them out. 
    // It is not very nextflowy, but I think we can test performance. 
    // For this, we need to collect() all the samples from the samplesheet and pass it in.
    data_collection = ch_ssdata.collect(flat: false)

    // flatten every fastq file into one path-input channel
    ch_reads_flat = ch_ssdata
        .flatMap { meta, reads -> reads instanceof List ? reads : [reads] }
        .collect()

    def db_ch = (params.multiorg_kraken2_db && file(params.multiorg_kraken2_db).exists())
        ? Channel.value( file(params.multiorg_kraken2_db)) // point to kraken2db in static assets for amdp
        : Channel.value( file('/kraken2-db') ) // This currently resides in the container we are using, will act as fall back if ^ is not accessible
    KRAKEN2_BATCH(data_collection, ch_reads_flat, db_ch, taxaCfg, false)
     
    // Read in the assignment tsv and create a groovy map
    def kassignments = KRAKEN2_BATCH.out.assignments
        .splitCsv(header:false, sep:'\t') 
        .map { id, orgs -> [id:(id as String), orgs:((orgs ?: '').tokenize(','))] }  

    // Add the assignment into the meta map in the samplesheet [id:X, single_end:X] -> [id:X, single_end:X, orgs:[X,Y]]
    // Need to use combine()+filter() because join() makes is diffifcult to handle the nonparallel structure
    def matched = ch_alldata
        .combine(kassignments)       // All to all--need to get only those with matching ids
        .filter { meta, reads, kass -> meta.id == kass.id} // Match the IDs between the original and assignment map
        .map { meta, reads, kass -> [ meta + [orgs:kass.orgs], reads]} // Build the new list
        // .view { "ASSIGN DEBUG -> $it" }  

    emit:
    assignments      = matched
    versions         = KRAKEN2_BATCH.out.versions

}

