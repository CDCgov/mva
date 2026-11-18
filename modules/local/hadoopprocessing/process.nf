process HADOOP_PROCESS {
    tag "${meta.id}"
    label 'process_single'

    // conda "${moduleDir}/environment.yml"
    // container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
    //     'https://depot.galaxyproject.org/singularity/coreutils:9.5':
    //     'biocontainers/coreutils:9.5' }"
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/seqtk:1.4--he4a0461_1' :
        'biocontainers/seqtk:1.4--he4a0461_1' }"

    
    input:
    tuple val(meta), path(irma_dir), path(amplicon_cov)
    val(absoluteOutdir)

    output:
    path('*_modified/*'), emit: files
    
    when:
    task.ext.when == null || task.ext.when


    script:


    // File types that we can process with a simple append operation
    def appendonly =  '-coverage.pad.txt -insertions.txt -allAlleles.txt -coverage.txt -coverage.a2m.txt -deletions.txt -variants.txt'
    
    // Common headers and data we will use in append
    def newhead = "organism machine runid sample clarityid csid cuid artifactid"
    def newdata = "${meta.org} ${meta.machine} ${meta.runid} ${meta.id} ${meta.clarityid} ${meta.csid} ${meta.cuid} ${meta.artifactid}"

    // Keys we want to caputure from the IRMA runinfo file
    def runinfo_cols = "organism machine runid folder_uri program_name program_version last_git_commit_hash sample paired_end_reads data module_name module_param_call parameter_file_name parameter_file_version match_last_program align_last_program sort_last_program align_last_deletion_type assemble_last_program match_programs sort_programs align_programs deletion_types blat_identity minimum_blat_match_length profiles do_not_merge_read_pairs starting_reference grid_acceleration_on grid_optional_path working_directory alternative_frequency alternative_count skip_reference_elongation read_statistic minimum_statistic_quality minimum_read_length adapter_trim_read_motif adapter_allow_one_mismatch enforce_clipped_length interval_significance_level maximum_read_gathering_rounds read_fasta_input minimum_read_patterns minimum_read_patterns_residual minimum_reads minimum_reads_residual match_to_altmatch_ratio minimum_insertion_edit_threshold minimum_deletion_edit_threshold minimum_insertion_edit_depth minimum_deletion_edit_depth silence_complex_indels_for_editing minimum_frequency_for_mixed_consensus_call minimum_consensus_support minimum_consensus_average_quality minimum_amplicon_dropout_edge_depth auto_adjust_minimum_variant_frequency minimum_deletion_variant_frequency minimum_insertion_variant_frequency minimum_variant_frequency minimum_variant_count minimum_variant_average_quality minimum_variant_depth minimum_confidence_not_sequencer_error merge_secondary_data do_secondary_assembly final_assembly_to_reference_seed packaged_final_fastq use_irma_core"
    
    absoluteOutdir = "file://" + absoluteOutdir

    """
    set -euo pipefail

    # Restrict directory name to safe filename characters before cleanup.
    safe_meta_id=\$(echo "${meta.id}" | tr -cs '[:alnum:]_.-' '_')
    [[ -z "\$safe_meta_id" ]] && echo "Failed to derive safe output directory for ${meta.id}" && exit 1
    dir="\${safe_meta_id}_modified"

    [[ -d "\$dir" ]] && rm -rf -- "\$dir"
    mkdir -p -- "\$dir"
    newhead2=\$(echo ${newhead} | sed 's/ /\t/g' )
    newdata2=\$(echo ${newdata} | sed 's/ /\t/g' | sed 's/null/\\N/g')
    
    # Cache irma_dir file listing once to avoid one find-traversal per stem
    irma_filelist=\$(find -L "$irma_dir" -type f)

    list=(${appendonly})
    for stem in \${list[@]}; do 
        file=\$(echo "\$irma_filelist" | grep -Fe "\$stem" | head -n1 || true)
        [[ -z "\$file" ]] && echo "\$stem not found" && continue
        outfile="${meta.id}_${meta.org}_${meta.library}\${stem}" #stems all have to have a sep (-/_)
        # Two-file awk: hdr/dat from process substitution, then data file
        # Avoids ENVIRON (unreliable in some awk impls); FNR==NR trick reads metadata first
        awk -F'\t' -v OFS='\t' -v uri="${absoluteOutdir}" '
            FNR==NR { if(NR==1) hdr=\$0; else dat=\$0; next }
            { for(i=1;i<=NF;i++) if(\$i=="NA") \$i="" }
            FNR==1  { print hdr "\t" \$0 "\t" "folder_uri"; next }
                    { print dat "\t" \$0 "\t" uri }
        ' <(printf '%s\n%s\n' "\$newhead2" "\$newdata2") "\$file" > "\$dir/\$outfile"
    done

    # Handle amplicon coverage separately (staged as its own file, not inside irma_dir)
    if [[ -n "$amplicon_cov" && -f "$amplicon_cov" ]]; then
        outfile="${meta.id}_${meta.org}_${meta.library}_amplicon_coverage.txt"
        awk -F'\t' -v OFS='\t' -v uri="${absoluteOutdir}" '
            FNR==NR { if(NR==1) hdr=\$0; else dat=\$0; next }
            { for(i=1;i<=NF;i++) if(\$i=="NA") \$i="" }
            FNR==1  { print hdr "\t" \$0 "\t" "folder_uri"; next }
                    { print dat "\t" \$0 "\t" uri }
        ' <(printf '%s\n%s\n' "\$newhead2" "\$newdata2") "$amplicon_cov" > "\$dir/\$outfile"
    else
        echo "_amplicon_coverage not found or not provided"
    fi

    ##### Sequence ############################################################
    nt_id() {
        local seq="\${1:-}"
        
        # Convert to uppercase and remove invalid chars
        seq=\$(echo "\$seq" | tr '[:lower:]' '[:upper:]' | tr -d ' :.~-')
        
        if [ -n "\$seq" ]; then
            local hash=\$(echo -n "\$seq" | sha1sum | cut -d' ' -f1)
            echo "\$hash"
        else
            echo '\\N'
        fi
    }

    stem="*.fa"
    file=''
    # This may vary by org--but that should be built in to the IRMA output
    if [[ -d "$irma_dir/amended_consensus" ]]; then
        if [[ -f \$(find -L "$irma_dir/amended_consensus" -name "*.pad.fa" 2>/dev/null | head -1) ]]; then
            file=\$(find -L "$irma_dir/amended_consensus" -name "*.pad.fa" | head -n1)
        else
            file=\$(find -L "$irma_dir/amended_consensus" -name "*.fa" | head -n1)
        fi
    fi
    outfile="${meta.id}_${meta.org}_${meta.library}-cdc_production.csv" 
    # make into a id_org.txt file 
    if [[ -n "\$file" && -f "\$file" ]]; then
        echo -e "\${newhead2}\tnt_id\tsequence\tfolder_uri" | tr \$'\t' ',' > \$dir/\$outfile   
        seqtk seq -A "\$file" | paste - -|sed 's/^>//'  | while read line; do
            name=\$(cut -f1 <<< \$line)
            sequence=\$(cut -f2 <<< \$line)
            hash=\$(nt_id "\$sequence")
            echo -e "\${newdata2}\t\${hash}\t\${sequence}\t${absoluteOutdir}" | tr \$'\t' ',' >> \$dir/\$outfile
        done
    else
        echo "No fasta file found for ${meta.id} / ${meta.org}"
    fi



    ###### Special ############################################################

    ## READ_COUNTS.txt ########################################################
    stem="READ_COUNTS.txt"
    file=\$(echo "\$irma_filelist" | grep -F -- "\$stem" | head -n1)
    outfile="${meta.id}_${meta.org}_${meta.library}-read_counts.txt" 
    if [[ -n "\$file" && -f "\$file" ]]; then
        # Single awk pass over READ_COUNTS (replaces 3 separate awk subshells)
        read -r total_reads reads_passed_qc reads_matching_ref < <(awk '
            \$1=="1-initial"{a=\$2} \$1=="2-passQC"{b=\$2} \$1=="3-match"{c=\$2}
            END{print a+0, b+0, c+0}
        ' "\$file")
    else
        echo "READ_COUNTS.txt not found for ${meta.id} / ${meta.org}; defaulting counts to 0"
        total_reads=0
        reads_passed_qc=0
        reads_matching_ref=0
    fi

    # Default to 0
    total_reads=\${total_reads:-0}
    reads_passed_qc=\${reads_passed_qc:-0}
    reads_matching_ref=\${reads_matching_ref:-0}

    echo -e "\${newhead2}\ttotalreads\treadspassedqc\treadsmatchingref\tfolder_uri" > \$dir/\$outfile
    echo -e "\${newdata2}\t\${total_reads:-0}\t\${reads_passed_qc:-0}\t\${reads_matching_ref:-0}\t${absoluteOutdir}"  >> \$dir/\$outfile


    ## run_info.txt - this one is more unusual ################################
    stem="run_info.txt"
    file=\$(echo "\$irma_filelist" | grep -F -- "\$stem" | head -n1 || true)
    declare -A runinfo
    outfile="${meta.id}_${meta.org}_${meta.library}-cdc_config.txt" 

    # Read the file in as key:value pairs--but use the first and last cols
    if [[ -n "\$file" && -f "\$file" ]]; then
        while IFS=\$'\t' read -r -a cols; do
            [[ \${#cols[@]} -eq 0 ]] && continue  # Skip empty lines
            key="\${cols[0]}"
            value="\${cols[-1]}"  # -1 gets the last element
            runinfo["\$key"]="\$value"
        done < "\$file"
    else
        echo "run_info.txt not found for ${meta.id} / ${meta.org}; output will contain defaults"
    fi

    runinfo["organism"]=${meta.org}
    runinfo["machine"]=${meta.machine}
    runinfo["runid"]=${meta.runid}
    runinfo["folder_uri"]=$absoluteOutdir

    echo ${runinfo_cols}|sed 's/ /\t/g' > \$dir/\$outfile
    (for i in ${runinfo_cols}; do echo "\${runinfo["\$i"]:-\\N}"; done) | paste -s -d '\t' >> \$dir/\$outfile


    """
}
