process MINIQC_COVERAGE {
    tag 'coverage'

    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    input:
    path coverage_files

    output:
    path 'miniqc_coverage_mqc.html', emit: mqc

    script:
    """
    {
        printf '%s\n' \\
            '<!--' \\
            'id: "miniqc_coverage"' \\
            'section_name: "miniQC Coverage"' \\
            'description: "Mean coverage depth in ${params.miniQC_coverage_bin_size ?: 10}-base HMM-position windows. Use organism tabs to set the relevant position range; zero-depth windows are omitted on the logarithmic scale."' \
            'plot_type: "html"' \\
            '-->' \\
            '<style>' \
            '  .miniqc-coverage-tabs { display: flex; flex-wrap: wrap; gap: 6px; margin: 0 0 12px; }' \
            '  .miniqc-coverage-tab { border: 1px solid #6b7280; border-radius: 4px; background: #ffffff; color: #1f2937; cursor: pointer; padding: 5px 10px; }' \
            '  .miniqc-coverage-tab[aria-selected="true"] { border-color: #005ea8; background: #005ea8; color: #ffffff; }' \
            '</style>' \
            '<div id="miniqc_coverage_tabs" class="miniqc-coverage-tabs" role="tablist" aria-label="Coverage organism category"></div>' \
            '<div id="miniqc_coverage_plot" style="height: 580px;"></div>' \\
            '<script>' \\
            '(function () {' \\
            '  const traces = ['
        for coverage_file in miniqc_*_coverage.yml; do
            sample_label=\$(awk -F '"' '/^  "/ { print \$2; exit }' "\$coverage_file")
            coverage_category=\$(awk -F '"' '/^category: "/ { print \$2; exit }' "\$coverage_file")
            coverage_category=\${coverage_category:-Other}
            printf '    { name: "%s", category: "%s", type: "scatter", mode: "lines", connectgaps: false, x: [' "\$sample_label" "\$coverage_category"
            awk '
                /^    [0-9]+: / {
                    position = \$1
                    position = substr(position, 1, length(position) - 1)
                    printf "%s%s", separator, position
                    separator = ","
                }
            ' "\$coverage_file"
            printf '], y: ['
            awk '/^    [0-9]+: / { printf "%s%s", separator, \$2; separator = "," }' "\$coverage_file"
            printf '], line: { width: 2 } },\n'
        done
        printf '%s\n' \\
            '  ];' \\
            '  const target = document.getElementById("miniqc_coverage_plot");' \\
            '  const tabList = document.getElementById("miniqc_coverage_tabs");' \
            '  if (!target || !tabList || typeof Plotly === "undefined") return;' \
            '  traces.forEach((trace) => {' \
            '    trace.y = trace.y.map((depth) => depth > 0 ? depth : null);' \
            '  });' \
            '  const preferredCategories = ["SARS-CoV-2", "RSV", "HMPV", "AdV", "MERS-CoV", "Other"];' \
            '  const categories = preferredCategories.filter((category) => traces.some((trace) => trace.category === category));' \
            '  const buttons = new Map();' \
            '  const updateLogTicks = () => {' \
            '    const [minimum, maximum] = target._fullLayout.yaxis.range;' \
            '    const exponents = Array.from({' \
            '      length: Math.ceil(maximum) - Math.floor(minimum) + 1' \
            '    }, (_, index) => Math.floor(minimum) + index);' \
            '    return Plotly.relayout(target, {' \
            '      "yaxis.tickmode": "array",' \
            '      "yaxis.tickvals": exponents.map((exponent) => Math.pow(10, exponent)),' \
            '      "yaxis.ticktext": exponents.map(String)' \
            '    });' \
            '  };' \
            '  const selectCategory = (category) => {' \
            '    const visibility = traces.map((trace) => category === "All" || trace.category === category);' \
            '    buttons.forEach((button, buttonCategory) => {' \
            '      const selected = buttonCategory === category;' \
            '      button.setAttribute("aria-selected", selected.toString());' \
            '    });' \
            '    return Plotly.restyle(target, { visible: visibility }).then(() => Plotly.relayout(target, {' \
            '      "xaxis.autorange": true,' \
            '      "yaxis.autorange": true' \
            '    })).then(updateLogTicks);' \
            '  };' \
            '  Plotly.newPlot(target, traces, {' \\
            '    title: "miniQC: Coverage",' \\
            '    xaxis: { title: "HMM position (${params.miniQC_coverage_bin_size ?: 10}-base window start)" },' \\
            '    yaxis: { title: "Mean coverage depth (log10)", type: "log" },' \
            '    hovermode: "closest",' \\
            '    showlegend: true,' \\
            '    legend: { orientation: "h", yanchor: "top", y: -0.18, xanchor: "center", x: 0.5 },' \\
            '    margin: { t: 55, r: 20, b: 120, l: 65 }' \\
            '  }, { responsive: true, displaylogo: false }).then(updateLogTicks).then(() => {' \
            '    ["All", ...categories].forEach((category) => {' \
            '      const button = document.createElement("button");' \
            '      button.type = "button";' \
            '      button.className = "miniqc-coverage-tab";' \
            '      button.textContent = category;' \
            '      button.setAttribute("role", "tab");' \
            '      button.setAttribute("aria-selected", (category === "All").toString());' \
            '      button.addEventListener("click", () => selectCategory(category));' \
            '      buttons.set(category, button);' \
            '      tabList.appendChild(button);' \
            '    });' \
            '  });' \
            '}());' \\
            '</script>'
    } > miniqc_coverage_mqc.html
    """

    stub:
    """
    touch miniqc_coverage_mqc.html
    """
}
