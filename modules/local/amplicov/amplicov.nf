// TODO nf-core: If in doubt look at other nf-core/modules to see how we are doing things! :)
//               https://github.com/nf-core/modules/tree/master/modules/nf-core/
//               You can also ask for help via your pull request or on the #modules channel on the nf-core Slack workspace:
//               https://nf-co.re/join
// TODO nf-core: A module file SHOULD only define input and output files as command-line parameters.
//               All other parameters MUST be provided using the "task.ext" directive, see here:
//               https://www.nextflow.io/docs/latest/process.html#ext
//               where "task.ext" is a string.
//               Any parameters that need to be evaluated in the context of a particular sample
//               e.g. single-end/paired-end data MUST also be defined and evaluated appropriately.
// TODO nf-core: Software that can be piped together SHOULD be added to separate module files
//               unless there is a run-time, storage advantage in implementing in this way
//               e.g. it's ok to have a single module for bwa to output BAM instead of SAM:
//                 bwa mem | samtools view -B -T ref.fasta
// TODO nf-core: Optional inputs are not currently supported by Nextflow. However, using an empty
//               list (`[]`) instead of a file can be used to work around this issue.
//include {SAMTOOLS_SORT          } from "$projectDir/modules/nf-core/samtools/sort/main"

process AMPLICOV {
    tag "$meta.id"
    label 'process_single'

    // TODO nf-core: List required Conda package(s).
    //               Software MUST be pinned to channel (i.e. "bioconda"), version (i.e. "1.10").
    //               For Conda, the build (i.e. "h9402c20_2") must be EXCLUDED to support installation on different operating systems.
    // TODO nf-core: See section in main README for further information regarding finding and adding container addresses to the section below.
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/amplicon_coverage_plot:0.3.3--pyhdfd78af_0':
        'biocontainers/amplicon_coverage_plot:0.3.3--pyhdfd78af_0' }"



    input:

    tuple val(meta), path(bam)
    tuple val(meta), val(irma_type)
    path bedpe

    output:

    //  output of amplicov is not a sorted bam but just coverage files.

    tuple val(meta), path("*amplicon_coverage.txt"), emit: coverage
    tuple val(meta), path("*amplicon_coverage.html"), emit: coverage_html
    path "versions.yml"           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def refname = irma_type

    """
    grep -w "${refname}" "${bedpe}" > temp.bedpe
    amplicov --bedpe temp.bedpe  --bam "${bam}"  --count_primer -o .  -p "${bam.BaseName}"  -r "${refname}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amplicov: \$(amplicov --version |& sed '1!d ; s/amplicov //')
    END_VERSIONS

    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${bam.BaseName}.amplicon_coverage.txt
    touch ${bam.BaseName}.amplicon_coverage.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amplicov: \$(amplicov --version |& sed '1!d ; s/amplicov //')
    END_VERSIONS
    """
}
