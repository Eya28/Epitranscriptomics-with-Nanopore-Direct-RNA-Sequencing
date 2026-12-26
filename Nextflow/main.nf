#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

// RNA004 direct RNA-seq: basecalling -> QC -> quantification -> modification calls -> DSS

process BASECALL {
    tag "$sample"
    label 'gpu'
    publishDir "${params.outdir}/bam", mode: 'copy', pattern: '*.log'

    input:
    tuple val(sample), path(pod5_dir)
    path reference

    output:
    tuple val(sample), path("${sample}.bam"), emit: bam
    path "${sample}.dorado.log"

    script:
    def m = "${params.model_dir}/${params.model}"
    def mods = ['2OmeG@v1', 'inosine_m6A_2OmeA@v1', 'm5C_2OmeC@v1', 'pseU_2OmeU@v1']
        .collect { "${m}_${it}" }.join(',')
    """
    dorado basecaller ${m} ${pod5_dir} \\
        --estimate-poly-a \\
        --modified-bases-models ${mods} \\
        --mm2-opts "-x map-ont -N 10 -k 14" \\
        --reference ${reference} > ${sample}.bam 2> ${sample}.dorado.log
    """

    stub:
    "touch ${sample}.bam ${sample}.dorado.log"
}

process SORT_INDEX {
    tag "$sample"
    publishDir "${params.outdir}/bam", mode: 'copy'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${sample}.sorted.bam"), path("${sample}.sorted.bam.bai")

    script:
    """
    samtools sort -@ ${task.cpus} -o ${sample}.sorted.bam ${bam}
    samtools index ${sample}.sorted.bam
    """

    stub:
    "touch ${sample}.sorted.bam ${sample}.sorted.bam.bai"
}

process BAM_QC {
    tag "$sample"
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(sample), path(bam), path(bai)

    output:
    path "${sample}.*.txt"

    script:
    """
    samtools quickcheck -v ${bam} > ${sample}.quickcheck.txt
    samtools flagstat ${bam} > ${sample}.flagstat.txt
    samtools stats ${bam} > ${sample}.stats.txt
    """

    stub:
    "touch ${sample}.flagstat.txt"
}

process NANOCOUNT {
    tag "$sample"
    publishDir "${params.outdir}/nanocount", mode: 'copy'

    input:
    tuple val(sample), path(bam), path(bai)

    output:
    path "${sample}.tx_counts.tsv"

    script:
    """
    NanoCount -i ${bam} --extra_tx_info -o ${sample}.tx_counts.tsv
    """

    stub:
    "touch ${sample}.tx_counts.tsv"
}

process MODKIT_PILEUP {
    tag "$sample"
    publishDir "${params.outdir}/pileup", mode: 'copy'

    input:
    tuple val(sample), path(bam), path(bai)

    output:
    tuple val(sample), path("${sample}_mod.bed.gz"), emit: bed
    path "${sample}_pileup.log"

    script:
    """
    modkit pileup ${bam} ${sample}_mod.bed.gz \\
        --log-filepath ${sample}_pileup.log \\
        -t ${task.cpus} --bgzf --bgzf-threads ${task.cpus} --header --high-depth \\
        --prefix ${sample} \\
        --filter-threshold A:0.75 --filter-threshold C:0.85 \\
        --filter-threshold G:0.80 --filter-threshold T:0.90 \\
        --mod-threshold a:0.75 --mod-threshold 17596:0.75 --mod-threshold 69426:0.75 \\
        --mod-threshold m:0.85 --mod-threshold 19228:0.85 --mod-threshold 19229:0.80 \\
        --mod-threshold 17802:0.90 --mod-threshold 19227:0.90
    """

    stub:
    "touch ${sample}_mod.bed.gz ${sample}_pileup.log"
}

process DSS_INPUT {
    tag "$sample"
    publishDir "${params.outdir}/dss_input", mode: 'copy'

    input:
    tuple val(sample), path(bed)

    output:
    path "${sample}_dss_*.txt"

    script:
    """
    for code in a m 17596 69426 19228 19229 17802 19227; do
        zcat ${bed} | awk -v c="\$code" '\$10 >= ${params.min_cov} && \$4 == c {print \$1, \$2, \$10, \$12}' \\
            > ${sample}_dss_\${code}.txt
    done
    """

    stub:
    """
    for code in a m 17596 69426 19228 19229 17802 19227; do touch ${sample}_dss_\${code}.txt; done
    """
}

process DSS_ANALYSIS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path(files, stageAs: 'dss_input/*')
    path dss_script

    output:
    path "dss_output"

    script:
    """
    sed -e 's#^DIR_IN .*#DIR_IN <- "dss_input"#' \\
        -e 's#^DIR_OUT .*#DIR_OUT <- "dss_output"#' ${dss_script} > run_dss.R
    mkdir -p dss_output
    Rscript run_dss.R
    """

    stub:
    "mkdir dss_output"
}

workflow {
    samples = Channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, file(row.pod5_dir, checkIfExists: true)) }
    reference = file(params.reference, checkIfExists: true)

    BASECALL(samples, reference)
    SORT_INDEX(BASECALL.out.bam)
    BAM_QC(SORT_INDEX.out)
    NANOCOUNT(SORT_INDEX.out)
    MODKIT_PILEUP(SORT_INDEX.out)
    DSS_INPUT(MODKIT_PILEUP.out.bed)

    if (params.run_dss) {
        DSS_ANALYSIS(DSS_INPUT.out.collect(), file(params.dss_script, checkIfExists: true))
    }
}
