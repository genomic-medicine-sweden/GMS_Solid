__author__ = "Jonas Almlöf"
__copyright__ = "Copyright 2026, Jonas Almlöf"
__email__ = "jonas.almlof@scilifelab.uu.se"
__license__ = "GPL-3"


rule jumblecnv_reference:
    input:
        count_files=lambda wildcards: get_counts(units, "jumble_pon"),
    output:
        PoN=temp("references/jumblecnv_reference/{design}.reference.RDS"),
    params:
        annotation=config.get("jumblecnv_reference", {}).get(
            "annotation", config.get("jumble_reference", {}).get("annotation", "biomart")
        ),
        input_dir=lambda wildcards, input: os.path.dirname(input.count_files[0]),
    log:
        "references/jumblecnv_reference/{design}.reference.RDS.output.log",
    benchmark:
        repeat(
            "references/jumblecnv_reference/{design}.reference.RDS.output.benchmark.tsv",
            config.get("jumblecnv_reference", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("jumblecnv_reference", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("jumblecnv_reference", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("jumblecnv_reference", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("jumblecnv_reference", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("jumblecnv_reference", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("jumblecnv_reference", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("jumblecnv_reference", {}).get("container", config["default_container"])
    message:
        "{rule}: build a JumbleCNV reference from the jumble count files into {output.PoN}"
    shell:
        "(Rscript /JumbleCNV/jumble-reference.R "
        "-i {params.input_dir} "
        "-a {params.annotation} "
        "-o {output.PoN}) &> {log}"
