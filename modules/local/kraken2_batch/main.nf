process KRAKEN2_BATCH {
    tag "BATCH"
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    // StaPH-B container contains the RefSeq Viral DB. It's a little on the large side for what we need.
    // Could also consider a human containing db to get that info out of here, but then we'd probably need a 
    container "quay.io/staphb/kraken2:2.1.6-viral-20250402"

    input:
    val samples
    path  reads
    path  db
    val taxaCfg
    val save_reads_assignment

    output:
    path 'assignments.tsv', emit: assignments
    path '*kraken2.report.txt'
    path "versions.yml"                                            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:

    
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "BATCH"
    def readclassification_option = save_reads_assignment ? "--output ${prefix}.kraken2.classifiedreads.txt" : "--output /dev/null"

    def ids    = samples.collect { it[0].id }
    def read1s = samples.collect { it[1][0].name }    // first read path
    def read2s = samples.collect { it[1][1].name }    // second read path
    def n   = ids.size()

    //TODO: consider if we need to run as paired at all
    def paired =   read2s.size()  ?  "--paired" : ""

    //convert lists to bash arrays
    // Single-quote for safe bash arrays (handles paths and quotes)
    def bashQuote = { v ->
        def s = v == null ? '' : v.toString()
        return "'" + s.replace("'", "'\\''") + "'"    // <-- operate on String, not Path
    }

    def ids_bash = ids.collect(bashQuote).join(' ')
    def r1s_bash = read1s.collect(bashQuote).join(' ')
    def r2s_bash = read2s.collect { it==null ? "''" : bashQuote(it) }.join(' ')

    // ---- turn taxaCfg map into bash hashes (taxid/pct/raw) ----
    def quote = { s -> "'" + (s?.toString()?.replace("'", "'\\''") ?: '') + "'" }
    def mkPairs = { field -> taxaCfg.collect { org, vals -> "[${org}]=" + quote(vals[field]) }.join(' ') }
    def taxid_hash = mkPairs('taxid')
    def pct_hash   = mkPairs('pct')
    def raw_hash   = mkPairs('raw')

    

    """
    db=$db
    # localdb=\$(mktemp -d)
    # cp -r $db  \$localdb && db=\$localdb
    
    echo "Classifyng ${n} samples in a batch kraken2 run..."



    # Create assoc arrays for taxid parsing
    declare -A taxid_map=( ${taxid_hash} )
    declare -A  pct_map=( ${pct_hash} )
    declare -A  raw_map=( ${raw_hash} )


    # Create ordered arrays for files and ids
    ids=(${ids_bash})
    r1=(${r1s_bash})
    r2=(${r2s_bash})

    # Run Kraken on all these
    #TODO would have probably been good to benchmark the performance of running in parallel instead of serially. 
    #     I had thought initially it would be faster to run on the same node and avoid several db loads
    #TODO Is it faster to run fewer threads but use gnu parallel to parallelize on a node? 
    for ((i=0; i<${n}; i++)); do 

        kraken2 \\
            --db \$db \\
            --threads $task.cpus \\
            --report \${ids[\$i]}.kraken2.report.txt \\
            --gzip-compressed \\
            --quick \\
            $readclassification_option \\
            $paired \\
            $args \\
            \${r1[\$i]} \${r2[\$i]}
    done

    # PROCESS REPORTS
    for ((i=0; i<${n}; i++)); do 
        ls  \${ids[\$i]}.kraken2.report.txt
    done

    : > assignments.tsv   # truncate
    for id in "\${ids[@]}"; do
        report=\${id}.kraken2.report.txt
        [[ -s "\$report" ]] || { echo -e "\${id}\t" >> assignments.tsv; continue; }

        found=()
        # loop over organisms defined in your JSON
        for org in "\${!taxid_map[@]}"; do
            taxid="\${taxid_map[\$org]}"
            need_pct="\${pct_map[\$org]}"
            need_raw="\${raw_map[\$org]}"

            # awk schema per your note:
            # col1 = pct, col2 = raw count, col4 = taxid


            hit=\$(awk -v tax="\$taxid" -v p="\$need_pct" -v r="\$need_raw" '
                \$5==tax && \$1+0 >= p+0 && \$2+0 >= r+0 { print 1; exit }' "\$report" || true)

            if [[ "\$hit" == "1" ]]; then
                found+=( "\$org" )
            fi
        done

        # join with commas
        if (( \${#found[@]} )); then
            IFS=, eval 'joined="\${found[*]}"'
            echo -e "\${id}\t\${joined}" >> assignments.tsv
        else
            echo -e "\${id}\t" >> assignments.tsv
        fi
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kraken2: \$(echo \$(kraken2 --version 2>&1) | sed 's/^.*Kraken version //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    //TODO: see if the stub works
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "BATCH"
    def paired       = meta.single_end ? "" : "--paired"
    def readclassification_option = save_reads_assignment ? "--output ${prefix}.kraken2.classifiedreads.txt" : "--output /dev/null"

    """
    touch ${prefix}.kraken2.report.txt
    if [ "$save_output_fastqs" == "true" ]; then
        touch $classified
        touch $unclassified
    fi
    if [ "$save_reads_assignment" == "true" ]; then
        touch ${prefix}.kraken2.classifiedreads.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kraken2: \$(echo \$(kraken2 --version 2>&1) | sed 's/^.*Kraken version //; s/ .*\$//')
        pigz: \$( pigz --version 2>&1 | sed 's/pigz //g' )
    END_VERSIONS
    """

}
