__author__ = "Jonas Almlöf"
__copyright__ = "Copyright 2026, Jonas Almlöf"
__email__ = "jonas.almlof@scilifelab.uu.se"
__license__ = "GPL-3"


rule topo_input:
    input:
        vcf=lambda wildcards: "%s.vep_annotated_wo_pick.vcf.gz" % get_hotspot_report_vcf_input(wildcards),
        svdb_vcf="cnv_sv/svdb_query/{sample}_{type}.pathology_purecn.svdb_query.vcf",
        germline_vcf="snv_indels/bcbio_variation_recall_ensemble/{sample}_{type}.ensembled.vep_annotated.filter.germline.exclude.blacklist.vcf.gz",
        hotspots=config.get("hotspot_report", {}).get("hotspot_mutations", {}).get("all", ""),
        chr_translation=config.get("hotspot_report", {}).get("chr_translation_file", ""),
        msk_isoforms=config.get("topo_input", {}).get("msk_isoforms", ""),
        fusions=get_topo_fusion_input,
    output:
        maf=temp("biomarker/topo/{sample}_{type}.topo_input.maf"),
        seg=temp("biomarker/topo/{sample}_{type}.topo_input.seg"),
        sex=temp("biomarker/topo/{sample}_{type}.topo_input.sex.tsv"),
        sv=temp("biomarker/topo/{sample}_{type}.topo_input.sv.tsv"),
    params:
        sample="{sample}_{type}",
        cnv_caller=config.get("topo_input", {}).get("cnv_caller", "gatk"),
        genome=config.get("topo_input", {}).get("genome", "hg19"),
        germline_filter=config.get("topo_input", {}).get("germline_filter", True),
        min_vaf=config.get("topo_input", {}).get("min_vaf", 0.05),
        max_pop_af=config.get("topo_input", {}).get("max_pop_af", 0.0001),
    log:
        "biomarker/topo/{sample}_{type}.topo_input.log",
    benchmark:
        repeat(
            "biomarker/topo/{sample}_{type}.topo_input.benchmark.tsv",
            config.get("topo_input", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("topo_input", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("topo_input", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("topo_input", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("topo_input", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("topo_input", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("topo_input", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("topo_input", {}).get("container", config["default_container"])
    message:
        "{rule}: Make TOPO mutation, segment, SV and sex input for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/topo_input.py"


rule topo_predict:
    input:
        maf="biomarker/topo/{sample}_{type}.topo_input.maf",
        seg="biomarker/topo/{sample}_{type}.topo_input.seg",
        sex="biomarker/topo/{sample}_{type}.topo_input.sex.tsv",
        sv="biomarker/topo/{sample}_{type}.topo_input.sv.tsv",
    output:
        tsv=temp("biomarker/topo/{sample}_{type}.topo_prediction.tsv"),
        json=temp("biomarker/topo/{sample}_{type}/prediction.json"),
        html=temp("biomarker/topo/{sample}_{type}/report.html"),
        pdf=temp("biomarker/topo/{sample}_{type}/report.pdf"),
    params:
        sample="{sample}_{type}",
        output_dir=lambda wildcards, output: os.path.dirname(os.path.dirname(output.json)),
        genome=config.get("topo_input", {}).get("genome", "hg19"),
        shap_permutations=config.get("topo_predict", {}).get("shap_permutations", 4),
        use_sv=lambda wildcards: len(get_topo_fusion_input(wildcards)) > 0,
    log:
        "biomarker/topo/{sample}_{type}.topo_predict.log",
    benchmark:
        repeat(
            "biomarker/topo/{sample}_{type}.topo_predict.benchmark.tsv",
            config.get("topo_predict", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("topo_predict", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("topo_predict", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("topo_predict", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("topo_predict", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("topo_predict", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("topo_predict", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("topo_predict", {}).get("container", config["default_container"])
    message:
        "{rule}: Predict tissue of origin with TOPO for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/topo_predict.py"


rule topo_check:
    input:
        prediction="biomarker/topo/{sample}_{type}.topo_prediction.tsv",
        classes=config.get("topo_check", {}).get("expected_classes") or [],
    output:
        tsv=temp("biomarker/topo/{sample}_{type}.topo.tsv"),
    params:
        sample="{sample}_{type}",
        expected_from=get_topo_expected_from,
        flag_probability=config.get("topo_check", {}).get("flag_probability", 0.73),
        flag_min_probability=config.get("topo_check", {}).get("flag_min_probability", 0.46),
    log:
        "biomarker/topo/{sample}_{type}.topo_check.log",
    benchmark:
        repeat(
            "biomarker/topo/{sample}_{type}.topo_check.benchmark.tsv",
            config.get("topo_check", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("topo_check", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("topo_check", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("topo_check", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("topo_check", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("topo_check", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("topo_check", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("topo_check", {}).get("container", config["default_container"])
    message:
        "{rule}: Compare the TOPO prediction with the tumour type in samples.tsv for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/topo_check.py"
