#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
/*
 * HYENA (Yu et al., NAR 2024, doi 10.1093/nar/gkae646; yanglab-computationalgenomics/HYENA 638abc7)
 * on PDAC. Arms:
 *   pcawg_repro : the paper's PCAWG Panc-AdenoCA tumours with PCAWG FPKM, consensus SV/CN/purity,
 *                 age + sex, GRCh37 / GENCODE v19 (reproduction of the TOB1-AS1 call)
 *   full_asis   : our cohort (Esvee / PCAWG consensus SVs, five RNA batches), purity + CN + sex, HYENA as
 *                 published (PCs only for batch, permutation across the whole cohort)
 *   full_batch  : as full_asis plus RNA batch as a covariate (HYENA --type) and within-batch permutation
 *   full_corr   : full_batch with the corrections from the 2026-12-07 review (see README): BH FDR over all
 *                 tested genes, CN relative to ploidy + ploidy covariate, expressed genes only, small DEL/INV
 *                 dropped for every SV caller, random tie-breaking in normal scores, no per-gene PC exclusion,
 *                 PC number by parallel analysis (reported next to setpc.R's rule)
 *   full_corr_indep : full_corr without the PCAWG discovery donors of the paper (assets/)
 * Each arm: PCs 0..n (n = 10% of N, <= 20), observed + permuted runs, empirical P (empiricalp.R),
 * PC setting = lowest reaching 80% of the maximum number of FDR < 0.1 genes (setpc.R).
 * The GTEx eQTL filter (eqtl.R) is not run: no uniform germline genotypes for the cohort.
 */

process FETCH_HYENA {
    container params.container
    cpus 1; memory '4 GB'; time '1h'
    storeDir "${params.store}/hyena_${params.hyena_commit.take(7)}_v4"
    output:
    path 'hyena', emit: dir
    path 'Rlib', emit: rlib
    script:
    """
    set -euo pipefail
    wget -q -O hyena.tar.gz https://codeload.github.com/yanglab-computationalgenomics/HYENA/tar.gz/${params.hyena_commit}
    mkdir src && tar xzf hyena.tar.gz -C src
    mkdir -p hyena/R hyena/R_fast hyena/R_corr hyena/ref
    cp src/HYENA-*/R/*.R hyena/R/
    cp src/HYENA-*/R/*.R hyena/R_fast/
    cp src/HYENA-*/R/*.R hyena/R_corr/
    patch_hyena_corr.R hyena/R hyena/R_corr
    cp src/HYENA-*/ref/gene_annot_hg19.txt src/HYENA-*/ref/gene_annot_hg38.txt hyena/ref/
    patch_hyena.R hyena/R/HYENA.R hyena/R_fast/HYENA.R
    sha256sum hyena/R/*.R hyena/R_fast/HYENA.R hyena/R_corr/HYENA.R hyena/R_corr/normal_score.R hyena/ref/* > hyena/sha256.txt
    wget -q -O RMThreshold.tar.gz ${params.cran}/src/contrib/RMThreshold_1.1.tar.gz
    mkdir Rlib && R CMD INSTALL -l Rlib RMThreshold.tar.gz
    # preprocessCore from conda dies with "pthread_create() is 22" in AWS Batch containers; rebuild the same
    # version from source without threading (same algorithm, single thread)
    V=\$(Rscript -e 'cat(as.character(packageVersion("preprocessCore")))')
    for u in ${params.bioc}/3.18/bioc/src/contrib/preprocessCore_\$V.tar.gz ${params.bioc}/3.17/bioc/src/contrib/preprocessCore_\$V.tar.gz \
             ${params.bioc}/3.18/bioc/src/contrib/Archive/preprocessCore/preprocessCore_\$V.tar.gz; do
      wget -q -O preprocessCore.tar.gz \$u && break
    done
    R CMD INSTALL --configure-args="--disable-threading" -l Rlib preprocessCore.tar.gz
    R_LIBS=\$PWD/Rlib Rscript -e 'library(preprocessCore); stopifnot(grepl("Rlib", find.package("preprocessCore"))); m <- matrix(c(5,2,3,4,1,6,7,9,8), 3); print(normalize.quantiles(m))'
    R_LIBS=\$PWD/Rlib Rscript -e 'library(RMThreshold); library(preprocessCore); library(EDASeq); library(MatrixGenerics); library(tidyr); library(dplyr); library(GenomicRanges)'
    """
}

process FETCH_PCAWG {
    container params.container
    cpus 1; memory '2 GB'; time '3h'
    storeDir "${params.store}/pcawg_rna"
    output:
    path 'pcawg_rna', emit: dir
    script:
    def O = "${params.icgc_open}/PCAWG"
    """
    set -euo pipefail
    mkdir -p pcawg_rna && cd pcawg_rna
    get() { for n in 1 2 3 4 5; do wget -q --tries=3 --timeout=120 -c -O "\$1" "\$2" && break; sleep 30; done; test -s "\$1"; }
    get tophat_star_fpkm.v2_aliquot_gl.tsv.gz ${O}/transcriptome/gene_expression/tophat_star_fpkm.v2_aliquot_gl.tsv.gz
    get rnaseq.extended.metadata.aliquot_id.V4.tsv.gz ${O}/transcriptome/metadata/rnaseq.extended.metadata.aliquot_id.V4.tsv.gz
    get pcawg_donor_clinical_August2016_v6.tsv.gz ${O}/transcriptome/eQTL/covariates/pcawg_donor_clinical_August2016_v6.tsv.gz
    test \$(stat -c%s tophat_star_fpkm.v2_aliquot_gl.tsv.gz) -eq 347170170
    gzip -dc tophat_star_fpkm.v2_aliquot_gl.tsv.gz | md5sum | grep -q 01a966c47581f82ecf9996c54c915fca
    sha256sum * > sha256.txt
    """
}

process PREP_SV {
    container params.container
    cpus 2; memory '16 GB'; time '4h'
    publishDir "${params.outdir}/inputs", mode: 'copy', pattern: '*.tsv'
    input:
    path manifest
    path esvee_tar
    path pcawg_tgz
    path chain
    output:
    path 'bedpe', emit: bedpe
    path '*.tsv'
    script:
    """
    prep_sv_bedpe.R ${manifest} ${esvee_tar} ${pcawg_tgz} ${chain}
    """
}

process PREP_FULL {
    container params.container
    cpus 2; memory '32 GB'; time '4h'
    tag "${key}"
    publishDir "${params.outdir}/inputs/${key}", mode: 'copy', pattern: '*.{tsv,txt}', saveAs: { it.endsWith('exp.txt') || it.endsWith('cna.txt') ? null : it }
    input:
    tuple val(key), val(opts)
    path excl
    path counts
    path sheet
    path manifest
    path cov_dir, stageAs: 'cov'
    path gtf
    path hyena
    path pcawg_ss
    path pcawg_rna
    path bedpe
    output:
    tuple val(key), path('inputs'), emit: inputs
    path '*.{tsv,txt}'
    script:
    def exarg = (params.exclude_batches || opts) ? " '${params.exclude_batches}'" : ''
    def optarg = opts ? " ${opts} ${excl}" : ''
    """
    set -euo pipefail
    prep_full.R ${counts} ${sheet} ${manifest} cov ${gtf} ${hyena}/ref/gene_annot_hg38.txt ${pcawg_ss} \\
      ${pcawg_rna}/pcawg_donor_clinical_August2016_v6.tsv.gz ${params.seed}${exarg}${optarg}
    mkdir -p inputs/bedpe
    cp exp.txt cna.txt purity.txt clindat.txt sample_ids.txt batch.txt donors.tsv inputs/
    tail -n +2 sample_ids.txt | cut -f2 | while read d; do cp ${bedpe}/\$d.bedpe inputs/bedpe/; done
    """
}

process PREP_PCAWG {
    container params.container
    cpus 2; memory '24 GB'; time '3h'
    publishDir "${params.outdir}/inputs/pcawg", mode: 'copy', pattern: '*.{tsv,txt}', saveAs: { it.endsWith('exp.txt') || it.endsWith('cna.txt') ? null : it }
    input:
    path pcawg_rna
    path pcawg_tgz
    path cov_dir, stageAs: 'cov'
    path hyena
    output:
    tuple val('pcawg'), path('inputs'), emit: inputs
    path '*.{tsv,txt}'
    script:
    """
    set -euo pipefail
    prep_pcawg.R ${pcawg_rna}/tophat_star_fpkm.v2_aliquot_gl.tsv.gz ${pcawg_rna}/rnaseq.extended.metadata.aliquot_id.V4.tsv.gz \\
      ${pcawg_tgz} cov ${hyena}/ref/gene_annot_hg19.txt
    mkdir -p inputs
    cp -r bedpe exp.txt cna.txt purity.txt clindat.txt sample_ids.txt batch.txt donors.tsv inputs/
    """
}

process SETUP {
    tag "${key}"
    container params.container
    cpus 8; memory '48 GB'; time '12h'
    publishDir "${params.outdir}/setup/${key}", mode: 'copy'
    input:
    tuple val(key), path(inputs), val(annot)
    path hyena
    path rlib
    output:
    tuple val(key), path('setup'), path(inputs), path('plan.txt'), emit: setup
    path 'plan.tsv'
    path 'mapsv_genes_per_chrom.tsv'
    path 'logs'
    path "sv_mapped_${key}.txt.gz"
    path 'qc'
    script:
    def corr = key.startsWith('fullc')
    def setup_args = corr ? " R_corr '${params.corr_mapsv_args}'" : ''
    """
    set -euo pipefail
    export R_LIBS=\$PWD/${rlib}
    hyena_setup.sh \$PWD/${hyena} \$PWD/${hyena}/ref/${annot} \$PWD/${inputs} ${task.cpus}${setup_args}
    arm_plan.R . ${inputs}/sample_ids.txt ${params.n_perm} ${params.fcutoff}
    mkdir -p setup/intermediate qc
    cp intermediate/DAT.exp.Rdata intermediate/DAT.sv_mapped_filtered_numSV.txt setup/intermediate/
    cp tss_windows.txt setup/
    gzip -c intermediate/DAT.sv_mapped_filtered_numSV.txt > sv_mapped_${key}.txt.gz
    cp -r intermediate/*.pdf intermediate/plots intermediate/*importance.txt qc/ 2>/dev/null || true
    ${corr ? "pa_npc.R intermediate/DAT.exp.Rdata qc/pa_npc.tsv \$(cut -d' ' -f1 plan.txt)" : ''}
    """
}

process VERIFY_PATCH {
    tag "${arm}"
    container params.container
    cpus 1; memory '16 GB'; time '24h'
    publishDir "${params.outdir}/verify_patch", mode: 'copy'
    input:
    tuple val(arm), val(flags), path(setup), path(inputs)
    path hyena
    output:
    path "verify_${arm}.tsv"
    script:
    """
    set -euo pipefail
    mkdir orig fast
    ( cd orig && hyena_task.sh \$PWD/../${hyena}/R \$PWD/../${setup} \$PWD/../${inputs} ${params.verify_npc} 0 1 1 global ${flags} )
    ( cd fast && hyena_task.sh \$PWD/../${hyena}/R_fast \$PWD/../${setup} \$PWD/../${inputs} ${params.verify_npc} 0 1 1 global ${flags} )
    a=\$(ls orig/out/*_posEstimate.txt); b=\$(ls fast/out/*_posEstimate.txt)
    an=\$(ls orig/out/*_negEstimate.txt); bn=\$(ls fast/out/*_negEstimate.txt)
    if cmp -s "\$a" "\$b" && cmp -s "\$an" "\$bn"; then r=identical; else r=DIFFERENT; fi
    printf "arm\\tnpc\\tgenes\\tresult\\n${arm}\\t${params.verify_npc}\\t%s\\t%s\\n" \$((\$(wc -l < "\$a") - 1)) \$r > verify_${arm}.tsv
    test \$r = identical
    """
}

process HYENA_RUN {
    tag "${arm}_PC${npc}_c${chunk}"
    container params.container
    cpus 1
    memory { "${params.run_mem_gb * task.attempt} GB" }
    time '24h'
    // spot reclaims (exit unknown = Integer.MAX_VALUE) and OOM/kill codes are retried up to 8 attempts;
    // other errors (e.g. a transient S3 staging crash) get 3 attempts
    errorStrategy { (task.exitStatus in [137, 140, 143, 2147483647] && task.attempt < 8) || task.attempt < 3 ? 'retry' : 'terminate' }
    maxRetries 8
    input:
    tuple val(gkey), val(arm), val(npc), val(chunk), val(size), val(nperm), val(flags), val(mode), path(setup), path(inputs)
    path hyena
    output:
    tuple val(gkey), val(arm), val(npc), val(chunk), path("res_${chunk}")
    script:
    def rdir = arm.startsWith('full_corr') ? 'R_corr' : (params.fast_pc_check ? 'R_fast' : 'R')
    """
    set -euo pipefail
    export HYENA_F=${params.fcutoff}
    mkdir res_${chunk}
    hyena_task.sh \$PWD/${hyena}/${rdir} \$PWD/${setup} \$PWD/${inputs} ${npc} ${chunk} ${size} ${nperm} ${mode} ${flags}
    if [ ${chunk} -eq 0 ]; then cp out/*_posEstimate.txt out/*_negEstimate.txt hyena_obs.log res_${chunk}/; else cp null_pvalues.txt res_${chunk}/; fi
    """
}

process COLLECT_PC {
    tag "${arm}_PC${npc}"
    container params.container
    cpus 1; memory '8 GB'; time '6h'
    publishDir "${params.outdir}/arms/${arm}/PC${npc}", mode: 'copy'
    input:
    tuple val(arm), val(npc), path(dirs)
    path hyena
    output:
    tuple val(arm), val(npc), path('results/*_adj.txt'), emit: adj
    path '*.{txt,gz,log}'
    path 'obs'
    script:
    """
    set -euo pipefail
    mkdir obs && cp res_0/* obs/
    collect_pc.sh \$PWD/${hyena}/R obs ${npc} ${arm.startsWith('full_corr') ? 1 : 0} \$(ls -d res_* | grep -v '^res_0\$' | sed 's|\$|/null_pvalues.txt|')
    """
}

process SETPC {
    tag "${arm}"
    container params.container
    cpus 1; memory '8 GB'; time '2h'
    publishDir "${params.outdir}/arms/${arm}", mode: 'copy'
    input:
    tuple val(arm), val(npcs), path(adj), path(setup)
    path hyena
    output:
    path 'final/*'
    path "${arm}.*.tsv"
    script:
    def ordered = [npcs, adj].transpose().sort { it[0] }.collect { it[1] }.join(',')
    """
    set -euo pipefail
    mkdir final
    Rscript \$PWD/${hyena}/R/setpc.R -l ${ordered} -w final/ -d final/ --emp > final/setpc.log 2>&1
    summarize_arm.R ${arm} ${setup} \$(ls final/*_sig.txt) ${adj}
    """
}

workflow {
    def B = params.sv_dir
    FETCH_HYENA()
    FETCH_PCAWG()
    hy = FETCH_HYENA.out.dir
    pcawg_tgz = file("${B}/final_consensus_sv_bedpe_passonly.icgc.public.tgz", checkIfExists: true)
    cov = file(params.cov_dir, checkIfExists: true)
    want = params.arms.tokenize(',')
    inputs = Channel.empty()
    if (want.any { it.startsWith('full') }) {
        PREP_SV(file(params.sv_manifest, checkIfExists: true), file("${B}/esvee_vcfs.tar", checkIfExists: true), pcawg_tgz,
                file(params.chain, checkIfExists: true))
        variants = []
        if (want.any { it in ['full_asis', 'full_batch'] }) variants << ['full', '']
        if (want.contains('full_corr')) variants << ['fullc', 'relcn,minexp25']
        if (want.contains('full_corr_indep')) variants << ['fullci', 'relcn,minexp25,indep']
        PREP_FULL(Channel.fromList(variants), file("${projectDir}/assets/pcawg_paca_discovery_donors.txt", checkIfExists: true),
                  file(params.expr_counts, checkIfExists: true), file(params.expr_samples, checkIfExists: true),
                  file(params.sv_manifest), cov, file(params.gtf, checkIfExists: true), hy,
                  file(params.pcawg_sample_sheet, checkIfExists: true), FETCH_PCAWG.out.dir, PREP_SV.out.bedpe)
        inputs = inputs.mix(PREP_FULL.out.inputs.map { k, d -> [k, d, 'gene_annot_hg38.txt'] })
    }
    if (want.contains('pcawg_repro')) {
        PREP_PCAWG(FETCH_PCAWG.out.dir, pcawg_tgz, cov, hy)
        inputs = inputs.mix(PREP_PCAWG.out.inputs.map { k, d -> [k, d, 'gene_annot_hg19.txt'] })
    }
    SETUP(inputs, hy, FETCH_HYENA.out.rlib)
    plan = SETUP.out.setup.map { k, s, i, p -> def v = p.text.trim().tokenize(' ')*.toInteger(); [k, s, i, v[0], v[1]] }
    arms = Channel.fromList([
        ['pcawg', 'pcawg_repro', '--pur --cn --age --sex', 'global', params.perm_chunk_pcawg],
        ['full', 'full_asis', '--pur --cn --sex', 'global', params.perm_chunk_full],
        ['full', 'full_batch', '--pur --cn --sex --type', 'batch', params.perm_chunk_full],
        // corrected arms: --age carries tumour ploidy (see prep_full.R relcn)
        ['fullc', 'full_corr', '--pur --cn --age --sex --type', 'batch', params.perm_chunk_full],
        ['fullci', 'full_corr_indep', '--pur --cn --age --sex --type', 'batch', params.perm_chunk_full]
    ]).filter { want.contains(it[1]) }
    ap = arms.combine(plan, by: 0)   // key, arm, flags, mode, size, setup, inputs, npc_max, nperm
    if (params.verify_patch) VERIFY_PATCH(ap.filter { it[1] in ['pcawg_repro', 'full_asis'] }.map { it -> [it[1], it[2], it[5], it[6]] }, hy)
    tasks = ap.flatMap { k, arm, flags, mode, size, s, i, npcmax, nperm ->
        def nch = ((nperm + size - 1).intdiv(size)) as int
        def out = []
        (0..npcmax).each { pc -> (0..nch).each { c ->
            out << [groupKey("${arm}|${pc}".toString(), nch + 1), arm, pc, c, size, nperm, flags, mode, s, i] } }
        out
    }
    HYENA_RUN(tasks, hy)
    grouped = HYENA_RUN.out.groupTuple(by: 0).map { gk, arm, pc, ch, d -> [arm[0], pc[0], d] }
    COLLECT_PC(grouped, hy)
    npcs = ap.map { it -> [it[1], it[7] + 1] }
    setups = ap.map { it -> [it[1], it[5]] }
    byarm = COLLECT_PC.out.adj.map { arm, pc, f -> [arm, pc, f] }
        .combine(npcs, by: 0)
        .map { arm, pc, f, n -> [groupKey(arm, n), pc, f] }
        .groupTuple()
        .map { gk, pcs, fs -> [gk.getGroupTarget(), pcs, fs] }
        .combine(setups, by: 0)
    SETPC(byarm, hy)
}
