nextflow.enable.dsl = 2

include { PREPARE_IRMA_MODULES } from '../prepare'

process IRMA_ASSEMBLE_CHECK {
    container 'docker.io/cdcgov/irma:v1.4.0'
    errorStrategy 'terminate'

    input:
    val sample_id
    tuple val(module_bindings), path(custom_module_root)

    output:
    path "${sample_id}.txt"

    script:
    def checks = module_bindings.collect { binding ->
        """
        test -f /app/IRMA_RES/modules/${binding.name}/init.sh
        if touch /app/IRMA_RES/modules/${binding.name}/.mount-write-check 2>/dev/null; then
            echo 'Custom module mount is not read-only' >&2
            exit 1
        fi
        """
    }.join('\n')
    """
    test -f /app/IRMA_RES/modules/CoV/init.sh
    ${checks}
    printf '%s\\n' '${module_bindings.collect { it.name }.join(',')}' > ${sample_id}.txt
    """
}

workflow {
    modules = Channel.value(tuple([], []))
    if (params.irma_custom_modules) {
        PREPARE_IRMA_MODULES(
            params.irma_custom_modules,
            file(params.irma_custom_modules)
        )
        modules = PREPARE_IRMA_MODULES.out.modules.map { root ->
            def bindings = root.toFile().listFiles()
                .findAll { it.isDirectory() }
                .sort { it.name }
                .collect { [name: it.name, source: it.absolutePath] }
            tuple(bindings, root)
        }
    }
    IRMA_ASSEMBLE_CHECK(Channel.of('sample1', 'sample2'), modules)
    IRMA_ASSEMBLE_CHECK.out.view { "Verified custom modules: ${it.text.trim()}" }
}
