process COMBINEQC {
    label 'process_low'

    conda (params.enable_conda ? "bioconda::pandas=1.5.2" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/de/def5dc68cda56ffc4291d240ff3d40ca8c4b8a0eb1ffd8f326887bd9305c922a/data' :
        'community.wave.seqera.io/library/python_pip_pandas_pysam:181b91117fc3358e' }"

    input:
    path("*qc_table.csv")
    val(organisms)

    output:
    path("qc_report.csv"), emit: combinedqc

    script:
    def args = task.ext.args ?: ''
    """
    combineQCs.py --organism ${organisms.join(',')} *qc_table.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}
