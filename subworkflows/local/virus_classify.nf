println "Surveillance workflow"

// Include modules
include { PANGOLIN } from "$projectDir/modules/nf-core/pangolin/main"
include { NEXTCLADE_RUN } from "$projectDir/modules/nf-core/nextclade/run/main"
include { NEXTCLADE_DATASETGET } from "$projectDir/modules/nf-core/nextclade/datasetget/main"
include { COMPILEQC } from "$projectDir/modules/local/compileQCs/CompileQCs.nf"
include { COMBINEQC } from "$projectDir/modules/local/combineQCs/combineQCs.nf"

workflow VIRUS_CLASSIFY {
//test
    take:
    consensus
    irma
    irma_cov
    irma_alleles
    fastp_json
    bam
    amplicov_cov


    main:
    ch_versions = Channel.empty()

    input_ch = consensus.map { tuple(it[0], it[1]) }
    irma_cov_ch = irma_cov.map {tuple(it[0], it[1]) }
    irma_alleles_ch = irma_alleles.map {tuple(it[0], it[1]) }
    irma_type_ch = irma.map {tuple(it[0], it[1]) }
    fastp_json_ch = fastp_json.map {tuple(it[0], it[1]) }
    bam_ch = bam.map {tuple(it[0], it[1]) }
    amplicov_cov_ch = amplicov_cov.map { tuple(it[0], it[1]) }

    tag_value_ch = Channel.value(params.nextclade_dataset_tag)

    if (params.multiorg) {

        def sampleKey = { m -> [ m.id, m.org ?: '' ] }

    // Key = irma_type or meta.org; value = nextclade dataset name (verify with `nextclade dataset list`).
    // Unlisted organisms skip nextclade and get NA in the QC report.
        def ncDatasets = [
            "SARS-CoV-2": "sars-cov-2",
            "RSV_A": "rsv_a",
            "RSV_B": "rsv_b", 
            "RSV_AD": "rsv_a",
            "RSV_BD": "rsv_b",
            "HMPV": "hmpv",
            "ADV": "adv",
        ]

        consensus_keyed = input_ch.map { meta, fasta -> tuple(sampleKey(meta), meta, fasta) }
        type_keyed      = irma_type_ch.map { meta, t -> tuple(sampleKey(meta), t) }

        nc_candidates = consensus_keyed
            .join(type_keyed, by: 0, remainder: true)
            .filter { it[1] != null }
            .map { key, meta, fasta, type ->
                tuple(meta, fasta, ncDatasets[type] ?: ncDatasets[meta.org])   // null = no dataset found w nextclade and no match w irma 
            }
            .filter { meta, fasta, ds -> ds }

        NEXTCLADE_DATASETGET( nc_candidates.map { m, f, ds -> ds }.unique(), tag_value_ch )
        ds_by_name = NEXTCLADE_DATASETGET.out.dataset.map { d -> tuple(d.name, d) }

        nc_in = nc_candidates
            .map { meta, fasta, ds -> tuple(ds, meta, fasta) }
            .combine(ds_by_name, by: 0)
            .map { ds, meta, fasta, dsDir -> tuple(meta, fasta, dsDir) }

        // Both inputs come from the same channel, so each sample keeps its own dataset
        NEXTCLADE_RUN(
            nc_in.map { meta, fasta, dsDir -> tuple(meta, fasta) },
            nc_in.map { meta, fasta, dsDir -> dsDir }
        )
        ch_versions = ch_versions.mix(NEXTCLADE_RUN.out.versions)

        // SC2 only to mimic what is already in place
        PANGOLIN( nc_candidates.filter { m, f, ds -> ds == 'sars-cov-2' }.map { m, f, ds -> tuple(m, f) } )
        ch_versions = ch_versions.mix(PANGOLIN.out.versions)

        // again mimic what was already in place from single org 
        // Use fastp_json as the driver (all samples have it) and left-join others by meta.id
        fastp_keyed = fastp_json_ch.map { meta, f -> tuple(sampleKey(meta), meta, f) }
        nextclade_keyed = NEXTCLADE_RUN.out.json.map { meta, j -> tuple(sampleKey(meta), j) }
        cov_keyed = irma_cov_ch.map { meta, c -> tuple(sampleKey(meta), c) }
        alleles_keyed = irma_alleles_ch.map { meta, a -> tuple(sampleKey(meta), a) }
        pangolin_keyed = PANGOLIN.out.report.map { meta, csv -> tuple(sampleKey(meta), csv) }
        bam_keyed = bam_ch.map { meta, b -> tuple(sampleKey(meta), b) }

        mergeQC = fastp_keyed
            .join(nextclade_keyed, by: 0, remainder: true)
            .join(cov_keyed, by: 0, remainder: true)
            .join(alleles_keyed, by: 0, remainder: true)
            .join(type_keyed, by: 0, remainder: true)
            .join(bam_keyed, by: 0, remainder: true)
            .join(pangolin_keyed, by: 0, remainder: true)
            .join(amplicov_cov_ch.map { meta, a -> tuple(sampleKey(meta), a) }, by: 0, remainder: true)
            .filter { it[1] != null }  // keep only samples that have fastp (the driver)
            .map { id, meta, fastpj, json, coverage, minorAlleles, subtype, bamFile, pangolinCsv, amplicovCov ->
                tuple(meta, json ?: [], coverage ?: [], minorAlleles ?: [], subtype ?: 'UNKNOWN', fastpj, bamFile ?: [], pangolinCsv ?: [], amplicovCov ?: [])
             }

        nextclade_versions_ch = NEXTCLADE_RUN.out.versions.first().ifEmpty ( [] )

        COMPILEQC(mergeQC, nextclade_versions_ch, NEXTCLADE_DATASETGET.out.dataset.collect().ifEmpty([]))
        COMBINEQC(COMPILEQC.out.qctable.collect { it[1] }, COMPILEQC.out.qctable.map { it [0].org ?: 'UNKNOWN'}.unique().collect())

    } else {

     switch (params.organism) {

        // ---------------- SARS-CoV-2 Handling ------
        case 'SARS-CoV-2':
  
            NEXTCLADE_DATASETGET("sars-cov-2", tag_value_ch)
            NEXTCLADE_RUN(input_ch, NEXTCLADE_DATASETGET.out.dataset)
            ch_versions = ch_versions.mix(NEXTCLADE_RUN.out.versions)
            ch_versions = ch_versions.mix(
                NEXTCLADE_DATASETGET.out.versions,
                NEXTCLADE_RUN.out.versions.first())

            PANGOLIN(input_ch)
            ch_versions = ch_versions.mix(PANGOLIN.out.versions)
            pangolin_keyed = PANGOLIN.out.report.map { meta, csv -> tuple(meta.id, csv) }

            // Use fastp_json as the driver (all samples have it) and left-join others by meta.id
            fastp_keyed = fastp_json_ch.map { meta, f -> tuple(meta.id, meta, f) }
            nextclade_keyed = NEXTCLADE_RUN.out.json.map { meta, j -> tuple(meta.id, j) }
            cov_keyed = irma_cov_ch.map { meta, c -> tuple(meta.id, c) }
            alleles_keyed = irma_alleles_ch.map { meta, a -> tuple(meta.id, a) }
            type_keyed = irma_type_ch.map { meta, t -> tuple(meta.id, t) }
            bam_keyed = bam_ch.map { meta, b -> tuple(meta.id, b) }
            amplicov_keyed = amplicov_cov_ch.map { meta, a -> tuple(meta.id, a) }

            mergeQC = fastp_keyed
                .join(nextclade_keyed, by: 0, remainder: true)
                .join(cov_keyed, by: 0, remainder: true)
                .join(alleles_keyed, by: 0, remainder: true)
                .join(type_keyed, by: 0, remainder: true)
                .join(bam_keyed, by: 0, remainder: true)
                .join(pangolin_keyed, by: 0, remainder: true)
                .join(amplicov_keyed, by: 0, remainder: true)
                .filter { it[1] != null }  // keep only samples that have fastp
                .map { id, meta, fastpj, json, coverage, minorAlleles, subtype, bamFile, pangolinCsv, amplicovCov->
                    tuple(meta, json ?: [], coverage ?: [], minorAlleles ?: [], subtype ?: 'UNKNOWN', fastpj, bamFile ?: [], pangolinCsv ?: [], amplicovCov ?: [])
                }
            nextclade_versions_ch = NEXTCLADE_RUN.out.versions.first()
            

            COMPILEQC(mergeQC, nextclade_versions_ch, NEXTCLADE_DATASETGET.out.dataset)
            COMBINEQC(COMPILEQC.out.qctable.collect(){it[1]}, [params.organism] )

        break
        // ---------------- RSV Handling --------------------------
        case 'RSV':
            rsvDataset = [
                'RSV_A': 'rsv_a',
                'RSV_AD': 'rsv_a',
                'RSV_B': 'rsv_b',
                'RSV_BD': 'rsv_b'
            ]

            sample_dataset_ch = fastp_json_ch
                .map { meta, fastpj -> tuple(meta.id, meta) }
                .join(irma_type_ch.map { meta, subtype -> tuple(meta.id, subtype) }, by: 0, remainder: true)
                .filter { id, meta, subtype -> meta != null }
                .map { id, meta, subtype -> tuple(meta, rsvDataset[subtype]) }

            mapped_sample_dataset_ch = sample_dataset_ch.filter { meta, datasetName -> datasetName != null }

            NEXTCLADE_DATASETGET(
                mapped_sample_dataset_ch.map { meta, datasetName -> datasetName }.unique(),
                tag_value_ch
            )
            dataset_keyed = NEXTCLADE_DATASETGET.out.dataset.map { dataset ->
                if (!rsvDataset.values().contains(dataset.name)) {
                    error "Unexpected RSV dataset directory '${dataset.name}'; preserve the rsv_a/rsv_b dataset prefixes."
                }
                tuple(dataset.name, dataset)
            }

            sample_dataset_path = mapped_sample_dataset_ch
                .map { meta, datasetName -> tuple(datasetName, meta) }
                .combine(dataset_keyed, by: 0)
                .map { datasetName, meta, dataset -> tuple(meta.id, meta, dataset) }
                .mix(sample_dataset_ch
                    .filter { meta, datasetName -> datasetName == null }
                    .map { meta, datasetName -> tuple(meta.id, meta, []) })

            nextclade_inputs = sample_dataset_path
                .filter { id, meta, dataset -> dataset }
                .join(input_ch.map { meta, fasta -> tuple(meta.id, fasta) }, by: 0)
                .multiMap { id, meta, dataset, fasta ->
                    fasta: tuple(meta, fasta)
                    dataset: dataset
                }

            NEXTCLADE_RUN(nextclade_inputs.fasta, nextclade_inputs.dataset)
            ch_versions = ch_versions.mix(
                NEXTCLADE_DATASETGET.out.versions,
                NEXTCLADE_RUN.out.versions.first()
            )

            // RSV has no Pangolin lineage typing; keep the tuple shape consistent with the SARS-CoV-2 branch
            pangolin_keyed = Channel.empty()

            // Use fastp_json as the driver (all samples have it) and left-join others by meta.id
            fastp_keyed = fastp_json_ch.map { meta, f -> tuple(meta.id, meta, f) }
            nextclade_keyed = NEXTCLADE_RUN.out.json.map { meta, j -> tuple(meta.id, j) }
            cov_keyed = irma_cov_ch.map { meta, c -> tuple(meta.id, c) }
            alleles_keyed = irma_alleles_ch.map { meta, a -> tuple(meta.id, a) }
            type_keyed = irma_type_ch.map { meta, t -> tuple(meta.id, t) }
            bam_keyed = bam_ch.map { meta, b -> tuple(meta.id, b) }
            amplicov_keyed = amplicov_cov_ch.map { meta, a -> tuple(meta.id, a) }

            mergeQC = fastp_keyed
                .join(nextclade_keyed, by: 0, remainder: true)
                .join(cov_keyed, by: 0, remainder: true)
                .join(alleles_keyed, by: 0, remainder: true)
                .join(type_keyed, by: 0, remainder: true)
                .join(bam_keyed, by: 0, remainder: true)
                .join(pangolin_keyed, by: 0, remainder: true)
                .join(amplicov_keyed, by: 0, remainder: true)
                .filter { it[1] != null }  // keep only samples that have fastp
                .map { id, meta, fastpj, json, coverage, minorAlleles, subtype, bamFile, pangolinCsv, amplicovCov ->
                    tuple(meta, json ?: [], coverage ?: [], minorAlleles ?: [], subtype ?: 'UNKNOWN', fastpj, bamFile ?: [], pangolinCsv ?: [], amplicovCov ?: [])
                }
                
            nextclade_versions_ch = NEXTCLADE_RUN.out.versions.first().ifEmpty([])

            compileqc_inputs = mergeQC
                .map { record -> tuple(record[0].id, record) }
                .join(sample_dataset_path.map { id, meta, dataset -> tuple(id, dataset) }, by: 0)
                .multiMap { id, record, dataset ->
                    qc: record
                    dataset: dataset
                }

            COMPILEQC(compileqc_inputs.qc, nextclade_versions_ch, compileqc_inputs.dataset)
            COMBINEQC(COMPILEQC.out.qctable.collect(){it[1]}, [params.organism] )

        break

    // --------------- Unknown Organism -----------------------
    default:
        error "Unknown organism: ${params.organism}. Please specify 'SARS-CoV-2', 'MERS-CoV', or 'RSV'."
    }
    }
    emit:
    versions = ch_versions
}

