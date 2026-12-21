nextflow.enable.dsl=2

process PHYLOGIC_SAMPLE {
    tag "$meta.sample_id"
    publishDir "${params.outdir}/samples", mode: 'copy', overwrite: false
    input:
    tuple val(meta), path(vcf), path(cn), path(purity), path(cluster_ccf), path(mut_ccf)
    path drivers
    path peaks
    path overlay
    output:
    path '*.run'
    script:
    def encoded = groovy.json.JsonOutput.toJson(meta).bytes.encodeBase64().toString()
    def gene = params.focal_gene_level ? '--focal_gene_level' : ''
    """
    # Patched source files (gene-level focal CN events, Timing-only reuse) are laid over the pinned image.
    cp -r /opt/phylogic ./phylogic_src
    cp -r '${overlay}'/. ./phylogic_src/
    python ./phylogic_src/workflow/run_nf_sample.py --meta '${encoded}' \
      --vcf '${vcf}' --cn '${cn}' --purity '${purity}' \
      --drivers '${drivers}' --peaks '${peaks}' ${gene} \
      --reuse_cluster_ccf '${cluster_ccf}' --reuse_mut_ccf '${mut_ccf}' \
      --iterations ${params.cluster_iterations} --seed ${params.seed}
    """
}

process COHORT_LEAGUE {
    publishDir "${params.outdir}", mode: 'copy', overwrite: false
    cpus 4
    memory '16 GB'
    time '24h'
    input:
    path runs
    path overlay
    output:
    path 'cohort'
    script:
    def empty = params.allow_empty_comparisons ? '--allow_empty_comparisons' : ''
    // `!= null`, not truthiness: a cap of 0 (drop that event class) is a real value in Groovy
    def caps = ['max_num_cnv_focal', 'max_num_homdel', 'max_num_cnv_arms', 'max_num_cnv_arm_gains', 'max_num_cnv_arm_losses']
        .findAll { params[it] != null }.collect { "--${it} ${params[it]}" }.join(' ')
    def texts = ['highlight_events', 'event_groups', 'exclude_snv_genes', 'figure_note'].findAll { params[it] }.collect {
        if (params[it].toString().contains("'")) error "${it} must not contain a single quote"
        "--${it} '${params[it]}'"
    }.join(' ')
    """
    cp -r /opt/phylogic ./phylogic_src
    cp -r '${overlay}'/. ./phylogic_src/
    python ./phylogic_src/workflow/run_nf_cohort.py \
      --expected ${params.expected_samples} --perms ${params.league_permutations} \
      --seasons ${params.league_seasons} --jobs ${task.cpus} --seed ${params.seed} ${empty} ${caps} ${texts}
    """
}

workflow {
    if (!params.outdir || !params.container)
        error 'Require outdir and container'
    overlay = file("${projectDir}/overlay", checkIfExists:true)
    if (params.cohort_from) {
        // Cohort-only: reuse finished *.run sample folders (published under <outdir>/samples) and run LeagueModel
        COHORT_LEAGUE(Channel.fromPath("${params.cohort_from}/*.run", type: 'dir', checkIfExists: true).collect(), overlay)
    } else {
        if (!params.input || !params.driver_genes || !params.cn_peaks)
            error 'Require input, driver_genes and cn_peaks'
        rows = Channel.fromPath(params.input, checkIfExists: true).splitCsv(header: true).collect().map { items ->
            if (!items || items.size() != params.expected_samples as int)
                error "Expected ${params.expected_samples} samples; observed ${items.size()}"
            def ids = items.collect { it.sample_id }
            if (ids.unique(false).size() != items.size()) error 'Duplicate specimen IDs'
            items.each { r ->
                if (!(r.sample_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) error 'Unsafe specimen ID'
                ['vcf_path','cn_path','purity_path'].each { k -> if (!r[k]) error "Missing ${k}" }
                if (!(r.league_group ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) error 'Require explicit league_group; use EXCLUDED to omit from LeagueModel'
            }
            items
        }.flatMap { it }.map { r ->
            // distinct placeholder names: two inputs with one staged name collide
            tuple(r, file(r.vcf_path, checkIfExists:true), file(r.cn_path, checkIfExists:true), file(r.purity_path, checkIfExists:true),
                  r.cluster_ccf_path ? file(r.cluster_ccf_path, checkIfExists:true) : file("${projectDir}/assets/NO_CLUSTER_CCF", checkIfExists:true),
                  r.mut_ccf_path ? file(r.mut_ccf_path, checkIfExists:true) : file("${projectDir}/assets/NO_MUT_CCF", checkIfExists:true))
        }
        PHYLOGIC_SAMPLE(rows, file(params.driver_genes, checkIfExists:true), file(params.cn_peaks, checkIfExists:true), overlay)
        COHORT_LEAGUE(PHYLOGIC_SAMPLE.out.collect(), overlay)
    }
}
