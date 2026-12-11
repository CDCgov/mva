process MINIQC_GENOME_LENGTH {
    tag { "${meta.id}${genome_type ? '-' + genome_type : ''}" }

    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    input:
    tuple val(meta), path(genome), val(genome_type), path(irma_dir)

    output:
    path 'miniqc_*_genome_length_mqc.tsv', emit: mqc
    path 'miniqc_*_coverage.yml', emit: coverage_data, optional: true

    script:
    def canonicalLength = params.miniQC_reference_lengths[genome_type] ?: 0
    def minimumRepresentation = params.miniQC_minimum_representation ?: 90
    def coverageBinSize = params.miniQC_coverage_bin_size ?: 10
    def minimumLength = canonicalLength ? Math.ceil(canonicalLength * minimumRepresentation / 100.0d) as Integer : 0
    def reportedType = genome_type ?: 'Unknown'
    def sampleLabel = "${meta.id} / ${meta.org ?: 'N/A'}"
    def selectedOrganisms = meta.orgs instanceof Collection ? meta.orgs : meta.orgs ? [meta.orgs] : []
    def assemblySelection = selectedOrganisms ? selectedOrganisms.join(', ') : 'None'
    def coverageLabel = meta.org ? "${meta.id} | ${meta.org}" : meta.id
    def coverageOrganism = (meta.org ?: '').toString()
    def coverageCategory = coverageOrganism == 'SARS-CoV-2' ? 'SARS-CoV-2' :
        coverageOrganism.toUpperCase().startsWith('RSV') ? 'RSV' :
        coverageOrganism.toUpperCase().startsWith('HMPV') ? 'HMPV' :
        coverageOrganism.toUpperCase().startsWith('ADV') ? 'AdV' :
        coverageOrganism == 'MERS-CoV' ? 'MERS-CoV' :
        coverageOrganism ?: 'Other'
    def outputStem = "${meta.id}_${meta.org ?: genome_type ?: 'unknown'}".replaceAll(/[^A-Za-z0-9_.-]/, '_')

    """
    non_n_length=\$(awk '/^>/ { next } { gsub(/[Nn[:space:]]/, ""); total += length(\$0) } END { print total + 0 }' ${genome})
    read_counts_file=\$(find -L "${irma_dir}" -path '*/tables/READ_COUNTS.txt' -type f -print -quit)
    coverage_file=\$(find -L "${irma_dir}" -path '*/tables/*-coverage.pad.txt' -type f -print -quit)

    if [[ -n "\$read_counts_file" ]]; then
        read -r initial_reads pass_qc_reads matching_reads < <(awk '
            \$1 == "1-initial" { initial = \$2 }
            \$1 == "2-passQC" { pass_qc = \$2 }
            \$1 == "3-match" { matching = \$2 }
            END { print initial + 0, pass_qc + 0, matching + 0 }
        ' "\$read_counts_file")
    else
        initial_reads=0
        pass_qc_reads=0
        matching_reads=0
    fi

    if [[ "\$initial_reads" -gt 0 ]]; then
        mapped_reads_percentage=\$(awk -v initial_reads="\$initial_reads" -v matching_reads="\$matching_reads" 'BEGIN { printf "%.2f%%", (matching_reads / initial_reads) * 100 }')
    else
        mapped_reads_percentage='N/A'
    fi

    if [[ ${canonicalLength} -gt 0 ]]; then
        representation=\$(awk -v non_n_length="\$non_n_length" -v canonical_length="${canonicalLength}" 'BEGIN { printf "%.2f%%", (non_n_length / canonical_length) * 100 }')
    else
        representation='NA'
    fi

    if [[ ${minimumLength} -gt 0 && \$non_n_length -ge ${minimumLength} ]]; then
        qc_status='Pass'
        status_detail='Genome representation meets the ${minimumRepresentation}% minimum'
    else
        qc_status='Fail'
        status_detail='Genome representation is below the ${minimumRepresentation}% minimum'
    fi

    if [[ -n "\$coverage_file" ]]; then
        {
            printf '%s\n' \
                'id: "miniqc_coverage"' \
                'section_name: "miniQC Coverage"'
            printf 'category: "%s"\n' '${coverageCategory}'
            printf 'description: "%s"\n' 'Mean coverage depth in ${coverageBinSize}-base HMM-position windows. Click a legend label to show or hide a sample/organism series.'
            printf '%s\n' \
                'plot_type: "linegraph"' \
                'pconfig:' \
                '  id: "miniqc_coverage_plot"' \
                '  title: "miniQC: Coverage"'
            printf '  xlab: "HMM position (%s-base window start)"\n' '${coverageBinSize}'
            printf '%s\n' \
                '  ylab: "Mean coverage depth"' \
                '  tt_label: "{point.x}: {point.y:.0f}x"' \
                'data:'
            printf '  "%s":\n' '${coverageLabel}'
            awk -F '\t' -v bin_size='${coverageBinSize}' '
                NR == 1 {
                    for (column = 1; column <= NF; column++) {
                        if (\$column == "HMM_Position") hmm_position_column = column
                        if (\$column == "Coverage Depth") coverage_column = column
                    }
                    next
                }
                hmm_position_column && coverage_column && \$hmm_position_column ~ /^[0-9]+\$/ && \$coverage_column ~ /^[0-9.]+\$/ {
                    window_start = int((\$hmm_position_column - 1) / bin_size) * bin_size + 1
                    coverage_sum[window_start] += \$coverage_column
                    coverage_count[window_start]++
                }
                END {
                    for (window_start in coverage_sum) {
                        printf "%d %.2f%c", window_start, coverage_sum[window_start] / coverage_count[window_start], 10
                    }
                }
            ' "\$coverage_file" | sort -n | awk '{ printf "    %s: %s%c", \$1, \$2, 10 }'
        } > miniqc_${outputStem}_coverage.yml
    fi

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
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' '${sampleLabel}' '${assemblySelection}' '${reportedType}' "\$initial_reads" "\$pass_qc_reads" "\$matching_reads" "\$mapped_reads_percentage" "\$non_n_length" '${canonicalLength}' "\$representation" "\$qc_status" "\$status_detail"
    } > miniqc_${outputStem}_genome_length_mqc.tsv
    """

    stub:
    def outputStem = "${meta.id}_${meta.org ?: genome_type ?: 'unknown'}".replaceAll(/[^A-Za-z0-9_.-]/, '_')

    """
    touch miniqc_${outputStem}_genome_length_mqc.tsv
    touch miniqc_${outputStem}_coverage.yml
    """
}
