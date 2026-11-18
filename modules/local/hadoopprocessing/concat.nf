// This module concatenates "similar"files together. 
// TODO: there are sill issues with nonstandard filenames--consider passing specific stems
process HADOOP_CONCAT {
    tag "BATCH"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/coreutils:9.5':
        'biocontainers/coreutils:9.5' }"

    input:
    path(files)
    val(filestems)
    val(fileprefix)

    output:
    path("*.{txt,tsv,csv}"), emit: concatenated
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def expected_orgstem =  filestems //'SARS-CoV-2 RSV_AD RSV RSV_BD MERS-CoV'
    def expected_stems = expected_orgstem.trim().replaceAll(' ', '|')
    """
    #!/bin/bash
    # Group files by their suffix pattern
    declare -A file_groups
    for file in ${files}; do
        suffix=""
        # First, try to match against expected stems (arg supplied to this module)
        if [[ \$file =~ _(${expected_stems})(.*)(\\.txt|tsv|csv)\$ ]] || [[ \$file =~ -(${expected_stems})(.*)(\\.txt|tsv|csv)\$ ]]; then
            org="\${BASH_REMATCH[1]}"        # organism name if found
            stem="\${BASH_REMATCH[2]}"       # rest of file, excluing extension--somethign like '-allAlleles.txt'
            ext="\${BASH_REMATCH[3]}"        # extension
            suffix="\${org}\${stem}\${ext}"  # This is what will go after the runid in the final filename 
            echo "\$file ... \$stem ... \$ext ... \$suffix" >&2

        # Else fall back to matching from last separator
        # at this time, we will hopeflly not encounter this case
        elif [[ \$file =~ _([^_]+\\.(txt|tsv|csv))\$ ]] || [[ \$file =~ -([^-]+\\.(txt|tsv|csv))\$ ]]; then
            suffix="\${BASH_REMATCH[1]}" 
            echo "Unexpected filename \$file found" >&2
        fi
        
        # Add file to the appropriate group if we found a suffix
        if [[ -n "\$suffix" ]]; then
            if [[ -z "\${file_groups[\$suffix]}" ]]; then
                file_groups["\$suffix"]="\$file"
            else
                file_groups["\$suffix"]+=" \$file"
            fi
        fi
    done

    
    # Concatenate each group
    for suffix in "\${!file_groups[@]}"; do
        output_file="${fileprefix}_\${suffix}"
        files_list=(\${file_groups[\$suffix]})
        
        echo "Concatenating \${#files_list[@]} files into \$output_file"
        
        # Write header from first file
        head -n 1 "\${files_list[0]}" > "\$output_file"
        
        # Append data (skip header) from all files
        for file in "\${files_list[@]}"; do
            tail -n +2 "\$file" >> "\$output_file"
        done
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bash: \$(bash --version | head -n 1 | sed 's/^.*version //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    """
    touch alldata.txt
    touch summary.tsv
    touch results.csv
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bash: \$(bash --version | head -n 1 | sed 's/^.*version //; s/ .*\$//')
    END_VERSIONS
    """
}