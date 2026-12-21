nextflow.enable.dsl=2

/*
 * Protein-change annotation of the PCAWG donors' Phylogic mutation tables with Ensembl VEP.
 *   params.manifest   cohort manifest CSV (needs sample_id, source_vcf_uri, mut_ccf_path); rows whose source_vcf_uri
 *                     starts with 'PCAWG' are annotated
 *   params.vep_cache  VEP transcript cache tarball (contains cache/homo_sapiens/<version>_GRCh38)
 *   params.fasta      GRCh38 reference FASTA matching the (chr-prefixed) coordinates
 *   params.outdir     publishes patched/<donor>.mut_ccfs.txt, vep/sites.vep.tsv.gz, annotation_qc.tsv, annotated_protein_changes.tsv.gz
 * Only Hugo_Symbol and Protein_change of the mut_ccfs tables are rewritten; every other column is copied unchanged.
 */
params.manifest = null
params.vep_cache = null
params.fasta = null
params.outdir = null
params.vep_cache_version = '115'
params.vep_container = 'community.wave.seqera.io/library/ensembl-vep_perl-math-cdf:1e13f65f931a6954'

process MAKE_SITES {
    memory '8 GB'
    input:
    path tools
    path tables
    output:
    path 'sites.vcf'
    script:
    """
    python ${tools} sites --out sites.vcf ${tables}
    """
}

process VEP {
    container params.vep_container
    publishDir "${params.outdir}/vep", mode: 'copy', overwrite: true
    cpus 8
    memory '32 GB'
    time '12h'
    input:
    path sites
    path cache
    path fasta
    output:
    path 'sites.vep.tsv.gz'
    script:
    """
    mkdir -p vepcache && tar -xzf ${cache} -C vepcache
    test -d vepcache/cache/homo_sapiens/${params.vep_cache_version}_GRCh38
    vep --input_file ${sites} --format vcf --output_file sites.vep.tsv --tab --force_overwrite --no_stats \\
        --offline --cache --dir_cache vepcache/cache --cache_version ${params.vep_cache_version} \\
        --species homo_sapiens --assembly GRCh38 --fasta ${fasta} --use_given_ref --fork ${task.cpus} \\
        --symbol --canonical --mane --biotype --hgvs \\
        --fields Uploaded_variation,Location,Allele,Consequence,IMPACT,SYMBOL,Gene,Feature,BIOTYPE,CANONICAL,MANE_SELECT,HGVSc,HGVSp,Protein_position,Amino_acids,Codons
    gzip sites.vep.tsv
    """
}

process PATCH {
    publishDir params.outdir, mode: 'copy', overwrite: true
    memory '16 GB'
    input:
    path tools
    path vep
    path tables
    output:
    path 'patched'
    path 'annotation_qc.tsv'
    path 'annotated_protein_changes.tsv.gz'
    script:
    """
    python ${tools} patch --vep ${vep} --outdir patched --qc annotation_qc.tsv --calls annotated_protein_changes.tsv.gz ${tables}
    """
}

workflow {
    if (!params.manifest || !params.vep_cache || !params.fasta || !params.outdir || !params.container)
        error 'Require manifest, vep_cache, fasta, outdir and container'
    tools = file("${projectDir}/workflow/vep_pcawg_tools.py", checkIfExists: true)
    tables = Channel.fromPath(params.manifest, checkIfExists: true).splitCsv(header: true)
        .filter { it.source_vcf_uri.startsWith('PCAWG') }
        .map { r -> file(r.mut_ccf_path, checkIfExists: true) }
        .collect()
    MAKE_SITES(tools, tables)
    VEP(MAKE_SITES.out, file(params.vep_cache, checkIfExists: true), file(params.fasta, checkIfExists: true))
    PATCH(tools, VEP.out, tables)
}
