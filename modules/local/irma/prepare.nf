process PREPARE_IRMA_MODULES {
    label 'process_low'
    container 'docker.io/cdcgov/irma:v1.4.0'
    errorStrategy 'terminate'

    input:
    val archive_source
    path archive, stageAs: 'modules.tar.gz'

    output:
    path 'custom_irma_modules', emit: modules

    script:
    """
    mkdir custom_irma_modules
    tar -tzf "${archive}" > archive_contents.txt
    # Local bundles can start at IRMA_RES; repository archives add one wrapper directory.
    if grep -q '^IRMA_RES/' archive_contents.txt; then
        strip_components=1
        module_pattern='IRMA_RES/*'
    else
        strip_components=2
        module_pattern='*/IRMA_RES/*'
    fi
    tar -xzf "${archive}" -C custom_irma_modules \\
        --strip-components=\$strip_components --no-same-owner --wildcards "\$module_pattern"

    shopt -s nullglob
    modules=(custom_irma_modules/*/)
    if (( \${#modules[@]} == 0 )); then
        echo 'Archive must contain IRMA_RES/<module>/ directories' >&2
        exit 1
    fi
    for module in "\${modules[@]}"; do
        name=\$(basename "\$module")
        if [[ ! "\$name" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*\$ || ! -f "\${module}init.sh" ]]; then
            echo "Invalid IRMA module (check directory name and init.sh): \$module" >&2
            exit 1
        fi
    done
    """

    stub:
    """
    mkdir -p custom_irma_modules/AdV
    touch custom_irma_modules/AdV/init.sh
    """
}
