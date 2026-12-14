__author__ = "Jonas Almlöf"
__copyright__ = "Copyright 2026, Jonas Almlöf"
__email__ = "jonas.almlof@scilifelab.uu.se"
__license__ = "GPL-3"


rule jumblecnv_run:
    input:
        bam=get_deduplication_bam_input,
        bai=get_deduplication_bam_input_bai,
        vcf="snv_indels/bcbio_variation_recall_ensemble/{sample}_{type}.ensembled.vep_annotated.filter.germline.exclude.blacklist.vcf.gz",
    output:
        cnv_png=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.png"),
        cnvkit_segments=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.cns"),
        cn_variability=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.cn_variability.csv"),
        hrd_csv=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.jumble_hrd.csv"),
        hrd_png=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.jumble_hrd.png"),
        manifest=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.manifest.tsv"),
        qc_csv=temp("cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.qc.csv"),
    params:
        extra=config.get("jumblecnv_run", {}).get("extra", ""),
        reference=config.get("jumblecnv_run", {}).get("normal_reference", ""),
    log:
        "cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.output.log",
    benchmark:
        repeat(
            "cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.output.benchmark.tsv",
            config.get("jumblecnv_run", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("jumblecnv_run", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("jumblecnv_run", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("jumblecnv_run", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("jumblecnv_run", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("jumblecnv_run", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("jumblecnv_run", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("jumblecnv_run", {}).get("container", config["default_container"])
    message:
        "{rule}: Call CNVs and score HRD with JumbleCNV on {input.bam}"
    shell:
        "(OMP_NUM_THREADS={threads} "
        "MKL_NUM_THREADS={threads} "
        "Rscript /JumbleCNV/jumble-run.R "
        "-r {params.reference} "
        "-b {input.bam} "
        "-v {input.vcf} "
        "-p {wildcards.sample}_{wildcards.type} "
        "-o $(dirname {output.hrd_csv}) "
        "{params.extra}) &> {log}"


rule jumblecnv_hrd_score:
    input:
        hrd_csv="cnv_sv/jumblecnv_run/{sample}_{type}/{sample}_{type}.jumble_hrd.csv",
        purecn_csv="cnv_sv/purecn/{sample}_{type}.csv",
        ichorcna_params="cnv_sv/ichorcna_offtarget_run/{sample}_{type}/{sample}_{type}.params.txt",
    output:
        hrd_score=temp("cnv_sv/jumblecnv_hrd_score/{sample}_{type}.{tc_method}.jumble_hrd.txt"),
    params:
        pathology_tc=lambda wildcards: get_sample(samples, wildcards).get("tumor_content"),
        hrd_cutoff=config.get("jumblecnv_hrd_score", {}).get("hrd_cutoff", {}),
        review_margin=config.get("jumblecnv_hrd_score", {}).get("review_margin", 0.05),
        dna_fraction_review_margin=config.get("jumblecnv_hrd_score", {}).get("dna_fraction_review_margin", 0.1),
    log:
        "cnv_sv/jumblecnv_hrd_score/{sample}_{type}.{tc_method}.jumble_hrd.log",
    benchmark:
        repeat(
            "cnv_sv/jumblecnv_hrd_score/{sample}_{type}.{tc_method}.jumble_hrd.benchmark.tsv",
            config.get("jumblecnv_hrd_score", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("jumblecnv_hrd_score", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("jumblecnv_hrd_score", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("jumblecnv_hrd_score", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("jumblecnv_hrd_score", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("jumblecnv_hrd_score", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("jumblecnv_hrd_score", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("jumblecnv_hrd_score", {}).get("container", config["default_container"])
    message:
        "{rule}: Extract JumbleHRD at the pathology, PureCN and ichorCNA tumor DNA fractions for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/extract_jumble_hrd_score.py"
