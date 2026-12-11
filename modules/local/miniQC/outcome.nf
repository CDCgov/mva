process MINIQC_OUTCOME {
    tag { "${meta.id}${meta.org ? '-' + meta.org : ''}" }

    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    input:
    tuple val(meta), val(qc_status), val(status_detail)

    output:
    path 'miniqc_*_genome_length_mqc.tsv', emit: mqc

    script:
    def sampleLabel = "${meta.id} / ${meta.org ?: 'N/A'}"
    def selectedOrganisms = meta.orgs instanceof Collection ? meta.orgs : meta.orgs ? [meta.orgs] : []
    def assemblySelection = selectedOrganisms ? selectedOrganisms.join(', ') : 'None'
    def outputStem = "${meta.id}_${meta.org ?: 'unassigned'}".replaceAll(/[^A-Za-z0-9_.-]/, '_')

    """
    {
        printf '%s\n' \
            '# id: "miniqc_genome_length"' \
            '# section_name: "miniQC Genome Length"' \
            '# description: "One row per assembly target. Organisms selected for assembly comes from ASSIGN_ORGANISMS in multipathogen runs; QC status is based only on genome representation against the type-specific canonical reference."' \
            '# plot_type: "table"' \
            '# pconfig:' \
            '#   id: "miniqc_genome_length_table"' \
            '#   title: "miniQC: Genome Length"' \
            '#   col1_header: "Sample / assembly target"' \
            '#   only_defined_headers: false' \
            '# headers:' \
            '#   QC status:' \
            '#     bgcols:' \
            '#       Pass: "#d1e7dd"' \
            '#       Fail: "#f8d7da"' \
            '#       Skipped: "#e2e3e5"'
        printf 'Sample / assembly target\tOrganisms selected for assembly\tIRMA type\tReads input\tReads after QC\tReads mapped\tMapped reads (%%)\tNon-N length\tCanonical length\tGenome representation\tQC status\tStatus detail\n'
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' '${sampleLabel}' '${assemblySelection}' 'N/A' 'N/A' 'N/A' 'N/A' 'N/A' 'N/A' 'N/A' 'N/A' '${qc_status}' '${status_detail}'
    } > miniqc_${outputStem}_genome_length_mqc.tsv
    """

    stub:
    def outputStem = "${meta.id}_${meta.org ?: 'unassigned'}".replaceAll(/[^A-Za-z0-9_.-]/, '_')

    """
    touch miniqc_${outputStem}_genome_length_mqc.tsv
    """
}
