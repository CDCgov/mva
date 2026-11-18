process COMPILEQC {
    tag "${meta.id}_${meta.org ?: 'UNKNOWN'}"
    label 'process_low'

    conda (params.enable_conda ? "bioconda::pandas=1.5.2" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/de/def5dc68cda56ffc4291d240ff3d40ca8c4b8a0eb1ffd8f326887bd9305c922a/data' :
        'community.wave.seqera.io/library/python_pip_pandas_pysam:181b91117fc3358e' }"

    input:
    tuple val(meta), path(json), path(coverage), path(minorAlleles), val(subtype), path(fastpJson), path(bam), path(pangolinCsv), path(ampliconCov)
    path(nextcladeVersions)
    path(datasets)

    output:
    tuple val(meta), path("${outPrefix}_qc_table.csv"), emit: qctable

    script:
    def org = meta.org ?: (params.organism ?: 'UNKNOWN')
    outPrefix = params.multiorg ? "${meta.id}_${org}" : "${meta.id}"

    def args = task.ext.args ?: ''
    // def prefix = task.ext.prefix ?: "${meta.id}"
    def json_arg = json ? "--jsonFile ${json}" : ''
    def cov_arg = coverage ? "--coverageFile ${coverage}" : ''
    def alleles_arg = minorAlleles ? "--minoralleleFile ${minorAlleles}" : ''
    def bam_arg = bam ? "--bamFile ${bam}" : ''
    def pangolin_arg = pangolinCsv ? "--pangolinFile ${pangolinCsv}" : ''
    def amplicon_arg = ampliconCov ? "--ampliconCovFile ${ampliconCov}" : ''
    def nextclade_versions_arg = nextcladeVersions ? "--nextcladeVersionsFile ${nextcladeVersions}" : ''

    def dsName = [
        'RSV_A' : 'rsv_a',
        'RSV_B' : 'rsv_b',
        'RSV_AD' : 'rsv_a',
        'RSV_BD' : 'rsv_b',
        'SARS-CoV-2' : 'sars-cov-2',
        'HMPV' : 'hmpv',
        'ADV' : 'adv'
    ]

    def wantedOrg = dsName[subtype] ?: dsName[org]

    def datasetList = (datasets instanceof List) ? datasets : (datasets ? [datasets] : [])
    def matched = wantedOrg ? datasetList.find {it.name == wantedOrg} : null
    if (!matched && !params.multiorg && datasetList.size() ==1 ) {
        matched = datasetList[0] // maintains original behavior when using single org is used and there is only one dataset pulled
    }
    def gff_arg = matched ? "--gff ${matched}/genome_annotation.gff3 --datasetDir ${matched}" : ''
    """
    compileQCs.py ${json_arg} \
    ${cov_arg} \
    ${alleles_arg} \
    ${bam_arg} \
    ${pangolin_arg} \
    ${amplicon_arg} \
    --nonACGTNsThreshold $params.non_ACGTNs_Threshold \
    --medDepthThreshold $params.med_Depth_Threshold \
    --minorFrequencyThreshold $params.minor_Frequency_Threshold  \
    --minorCountThreshold $params.minor_Count_Threshold \
    --ambigAaThreshold $params.ambig_Aa_Threshold \
    --consecAmbigAaThreshold $params.consec_Ambig_Aa_Threshold \
    --frameShiftThreshold $params.frameshift_Threshold \
    --sampleID $meta.id \
    --outPrefix ${outPrefix} \
    --organism ${org} \
    --subtype $subtype \
    ${gff_arg} \
    ${nextclade_versions_arg} \
    --fastpJson $fastpJson \
    --breadthThreshold $params.breadth_Threshold \
    --nonACGTNsSpikeThreshold $params.non_ACGTNs_Spike_Threshold \
    --consecutiveNsSpikeThreshold $params.consecutive_Ns_Spike_Threshold

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}
