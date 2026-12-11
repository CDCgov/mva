process IRMA_ASSEMBLE {
    tag { "${meta.id}${meta.irma_module ? '-' + meta.irma_module : ''}" }
    // tag { "${meta.id}${meta.org}" }

    label 'process_high'

    container params.irma_dev ? params.irma_dev : 'docker.io/cdcgov/irma:v1.4.0'

    input:
    tuple val(meta), path(fastq)
    val irma_module
    path irma_config
    tuple val(module_bindings), path(custom_module_root)

    output:
    tuple val(meta), path("${meta.id}*"), emit: dir
    tuple val(meta), path("${meta.id}*/intermediate/4-ASSEMBLE_SSW/F1-*.bam"), emit: bam, optional:true
    tuple val(meta), path("${meta.id}*/amended_consensus/*.fa"), emit: consensus, optional:true
    tuple val(meta), path("${meta.id}*/tables/*-coverage.txt"), emit: coverage, optional:true
    tuple val(meta), path("${meta.id}*/tables/*-variants.txt"), emit: minorAlleles, optional:true
    tuple val(meta), env(irma_type),  emit: irma_type
    path "versions.yml"           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ""
    def prefix = task.ext.prefix ?: meta.id
    def external_config = irma_config ? "${irma_config}": ""

    // If a module name is not supplied, use the org field
    irma_module = irma_module ?: meta.irma_module



    """
    # For IRMA external args/config, what we are doing is passing in any ext.args from the NF modules.config
    # Then, if there is an IRMA external config passed on the command line, append that to the effective config file
    # This prioritizes the command line supplied config.
    if [[ "${args}" || "${external_config}" ]]; then
        (   if [[ "${args}" ]] ; then echo "${args}"|sed 's/;/\\n/g'|sed 's/^ *//g'; fi
            if [[ -n "${external_config}" && -f "${external_config}" ]]; then cat "${external_config}"; fi
        ) > irma_runtime_config.sh
        config_option="-c irma_runtime_config.sh"
    else
        config_option=""
    fi

    IRMA \\
        ${irma_module} \\
        ${fastq} \\
        ${prefix} \\
        \$config_option | tee  ${prefix}_run.log




    # check if tables directory has been created by irma and if not, create it and the file READ_COUNTS.txt
    if [ ! -d "${prefix}/tables" ]; then
        mkdir -p "${prefix}/tables"
        touch "${prefix}/tables/READ_COUNTS.txt"

        # check if the run.log file is created, and get input reads from ${prefix}_run.log file
        # get irma reference matched reads from sorted_read_stats.txt file (if it exists)
        input_reads=0
        matched_reads=0
        [[ -f "${prefix}_run.log" ]]             && input_reads=\$(perl -ne '/R1 started \\((\\d+?)\\)/ && print \$1' ${prefix}_run.log)
        [[ -f ${prefix}/sorted_read_stats.txt ]] && matched_reads=\$(sed -n '2p' ${prefix}/sorted_read_stats.txt | awk '{print \$2}')


        # create table in READ_COUNTS.txt
        cat <<-EOF > "${prefix}/tables/READ_COUNTS.txt"
    Record  ReadsPatterns   PairsAndWidows
    1-initial   \${input_reads} NA  NA
    3-match \${matched_reads}   NA  NA
    EOF
    fi


    mv ${prefix}_run.log ${prefix}/logs/ || mv ${prefix}_run.log ${prefix}/

    # Move unselected consensus files: keep only .pad.fa if it exists, otherwise keep .fa
    if ls ${prefix}/amended_consensus/*.pad.fa 1> /dev/null 2>&1; then
        # If .pad.fa exists, move non-.pad.fa files to unselected_consensus directory
        mkdir -p ${prefix}/amended_consensus/unselected_consensus
        find ${prefix}/amended_consensus/ -name "*.fa" ! -name "*.pad.fa" -type f -exec mv {} ${prefix}/amended_consensus/unselected_consensus/ \\;
    fi

    # This provides the reference type that was found--works for SC2 and RSV. Flu is a little challenging.
    # Needed for Amplicov downstream to respect the BEDPE header, but Flu doesn't use this anyway.
    irma_type=''
    if   [ -f ${meta.id}/*fasta ]; then
        if   [ \$(ls ${meta.id}/*fasta|wc -l) -eq 1 ]; then irma_type=\$(head -1 ${meta.id}/*fasta|cut -c2-);
        elif [ \$(ls ${meta.id}/*fasta|wc -l) -gt 1 ]; then irma_type=\$(head -1 < \$(ls ${meta.id}/*fasta|head -1) |cut -c2) ;
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        irma: \$(echo \$(IRMA | grep -o "v[0-9][^ ]*" | cut -c 2-))
    END_VERSIONS
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Simulate a failed SC2 assembly so MINIQC_OUTCOME is exercised;
    // downstream filters drop records with no consensus or an empty irma_type
    def stub_failed = meta.org == 'SARS-CoV-2'
    def touch_consensus = stub_failed ? '' : "touch \"${meta.id}/amended_consensus/stub.pad.fa\""
    def stub_irma_type = stub_failed ? '' : (meta.org ?: 'stub')

    """
    mkdir -p ${meta.id}/amended_consensus
    mkdir -p "${meta.id}/tables"
    mkdir -p ${meta.id}/intermediate/4-ASSEMBLE_SSW
    ${touch_consensus}
    touch "${meta.id}/intermediate/4-ASSEMBLE_SSW/F1-stub.bam"
    touch "${meta.id}/tables/stub-coverage.txt"
    touch "${meta.id}/tables/stub-variants.txt"
    irma_type='${stub_irma_type}'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        irma: \$(echo \$(IRMA | grep -o "v[0-9][^ ]*" | cut -c 2-))
    END_VERSIONS
    """
}
