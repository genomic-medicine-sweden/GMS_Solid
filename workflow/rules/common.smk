__author__ = "Jonas A"
__copyright__ = "Copyright 2021, Jonas A"
__email__ = "jonas.almlof@igp.uu.se"
__license__ = "GPL-3"

import json
import os
import pandas as pd
import re
from datetime import datetime
from snakemake.utils import validate
from snakemake.utils import min_version
import yaml

from hydra_genetics.utils.misc import get_module_snakefile
from hydra_genetics.utils.resources import load_resources
from hydra_genetics.utils.samples import *
from hydra_genetics.utils.units import *
from hydra_genetics.utils.misc import extract_chr
from hydra_genetics.utils.misc import replace_dict_variables
from hydra_genetics import min_version as hydra_min_version

from hydra_genetics.utils.misc import export_config_as_file
from hydra_genetics.utils.software_versions import add_version_files_to_multiqc
from hydra_genetics.utils.software_versions import add_software_version_to_config
from hydra_genetics.utils.software_versions import export_pipeline_version_as_file
from hydra_genetics.utils.software_versions import export_software_version_as_file
from hydra_genetics.utils.software_versions import get_pipeline_version
from hydra_genetics.utils.software_versions import touch_pipeline_version_file_name
from hydra_genetics.utils.software_versions import touch_software_version_file
from hydra_genetics.utils.software_versions import use_container


hydra_min_version("4.2.1")

min_version("7.26.0")

### Set and validate config file

if not workflow.overwrite_configfiles:
    sys.exit("At least one config file must be passed using --configfile/--configfiles, by command line or a profile!")


config = replace_dict_variables(config)

validate(config, schema="../schemas/config.schema.yaml")
config = load_resources(config, config["resources"])
validate(config, schema="../schemas/resources.schema.yaml")

if workflow.use_singularity is True:
    validate(config, schema="../schemas/singularity.schema.yaml")

### Read and validate samples file

samples = pd.read_table(config["samples"], dtype=str).set_index("sample", drop=False)
validate(samples, schema="../schemas/samples.schema.yaml")

### Read and validate units file

units = (
    pandas.read_table(config["units"], dtype=str)
    .set_index(["sample", "type", "flowcell", "lane", "barcode"], drop=False)
    .sort_index()
)
validate(units, schema="../schemas/units.schema.yaml")

with open(config["output"]) as output:
    if output.name.endswith(".json"):
        output_spec = json.load(output)
    elif output.name.endswith(".yaml") or output.name.endswith(".yml"):
        output_spec = yaml.safe_load(output)
    else:
        raise ValueError(f"output specification should be JSON or YAML: {output.name}")

validate(output_spec, schema="../schemas/output_files.schema.yaml")


### Load general report yaml file
general_report_files_path = config["general_report"]
with open(general_report_files_path) as f:
    general_report = yaml.safe_load(f)


### get version information on pipeline, containers and software

pipeline_name = "Twist_Solid"
pipeline_version = get_pipeline_version(workflow, pipeline_name=pipeline_name)
version_files = touch_pipeline_version_file_name(
    pipeline_version, date_string=pipeline_name, directory="results/versions/software"
)
if use_container(workflow):
    version_files.append(touch_software_version_file(config, date_string=pipeline_name, directory="results/versions/software"))
add_version_files_to_multiqc(config, version_files)


onstart:
    export_pipeline_version_as_file(pipeline_version, date_string=pipeline_name, directory="results/versions/software")
    if use_container(workflow):
        update_config, software_info = add_software_version_to_config(config, workflow, False)
        export_software_version_as_file(software_info, date_string=pipeline_name, directory="results/versions/software")
    export_config_as_file(update_config, date_string=pipeline_name, directory="results/versions")


### Set wildcard constraints
wildcard_constraints:
    barcode="[A-Z+]+",
    chr="[^_]+",
    flowcell="[A-Z0-9]+",
    lane="L[0-9]+",
    sample="|".join(get_samples(samples)),
    type="N|T|R",


if config.get("subsample", None) == "seqtk":
    merged_input_arriba = lambda wildcards: expand(
        "prealignment/seqtk_subsample_arriba/{{sample}}_{{type}}_{flowcell_lane_barcode}_{{read}}.ds.fastq.gz",
        flowcell_lane_barcode=[
            "{}_{}_{}".format(unit.flowcell, unit.lane, unit.barcode) for unit in get_units(units, wildcards, wildcards.type)
        ],
    )
else:
    merged_input_arriba = lambda wildcards: expand(
        "prealignment/fastp_pe_arriba/{{sample}}_{{type}}_{flowcell_lane_barcode}_{{read}}.fastq.gz",
        flowcell_lane_barcode=[
            "{}_{}_{}".format(unit.flowcell, unit.lane, unit.barcode) for unit in get_units(units, wildcards, wildcards.type)
        ],
    )


def config_value_set(key):
    """True when the dot-separated config key exists and its value is not empty."""
    value = config
    for part in key.split("."):
        if not isinstance(value, dict) or not value.get(part):
            return False
        value = value[part]
    return True


def compile_output_list(wildcards):
    output_files = []
    types = set([unit.type for unit in units.itertuples()])
    dedup_types = set([])
    for filedef in output_spec["files"]:
        if "config_key" in filedef and not config_value_set(filedef["config_key"]):
            continue
        output_files += set(
            [
                filedef["output"].format(sample=sample, type=unit_type, caller=caller)
                for sample in samples.index
                if "analyskod" not in filedef or samples.loc[sample].get("analyskod", "") in filedef["analyskod"]
                for unit_type in get_unit_types(units, sample)
                if unit_type in set(filedef["types"]).intersection(types)
                if include_output_for_matched_normal(filedef, sample)
                for caller in config["bcbio_variation_recall_ensemble"]["callers"]
            ]
        )
    return list(set(output_files))


def get_hotspot_report_vcf_input(wildcards):
    if config["deduplication"] == "umi":
        return "snv_indels/bcbio_variation_recall_ensemble/{sample}_{type}.ensembled.vep_annotated.artifact_annotated.hotspot_annotated.background_annotated.duplex_annotated.include.exon.filter.snv_hard_filter_umi.codon_snvs.sorted"
    else:
        return "snv_indels/bcbio_variation_recall_ensemble/{sample}_{type}.ensembled.vep_annotated.artifact_annotated.hotspot_annotated.background_annotated.include.exon.filter.snv_hard_filter.codon_snvs.sorted"


def get_deduplication_bam_input(wildcards):
    if wildcards.type == "R":
        return f"alignment/star/{wildcards.sample}_{wildcards.type}.bam"

    # If using UMIs, this is the gold standard
    if config.get("deduplication") == "umi":
        return f"alignment/samtools_merge_bam_umi/{wildcards.sample}_{wildcards.type}.bam"

    # All FFPE modes: post-picard merged BAM
    return f"alignment/samtools_merge_bam_all_final/{wildcards.sample}_{wildcards.type}.bam"


# Repeat for the BAI index
def get_deduplication_bam_input_bai(wildcards):
    return get_deduplication_bam_input(wildcards) + ".bai"


def get_fusioncatcher_fusions(wildcards):
    """FusionCatcher always runs on GRCh38; fusions_file selects the GRCh38 list or its hg19 liftover."""
    fusions_file = config.get("fusioncatcher", {}).get("fusions_file", "final-list_candidate-fusion-genes.hg19.txt")
    return f"fusions/fusioncatcher/{wildcards.sample}_{wildcards.type}/{fusions_file}"


def get_deduplication_bam_input_manta(wildcards):
    if config["deduplication"] == "umi":
        return "alignment/samtools_merge_bam_umi/{sample}_{type}.bam"
    else:
        return "alignment/samtools_merge_bam_all_final/{sample}_T.bam"


def get_deduplication_bam_input_manta_bai(wildcards):
    return get_deduplication_bam_input_manta(wildcards) + ".bai"


def get_deduplication_bam_chr_input(wildcards):
    if wildcards.type == "R":
        return "alignment/samtools_extract_reads/{sample}_{type}_{chr}.bam"
    elif config.get("deduplication") == "umi":
        return "alignment/samtools_extract_reads_umi/{sample}_{type}_{chr}.umi.bam"
    elif config.get("run_ffpe_overlapping_consensus", True):
        return "alignment/picard_mark_duplicates/{sample}_{type}_{chr}.bam"
    else:
        return "alignment/picard_mark_duplicates/{sample}_{type}_{chr}.bam"


def get_deduplication_bam_chr_input_bai(wildcards):
    return get_deduplication_bam_chr_input(wildcards) + ".bai"


def get_matched_normal(sample):
    if "matched_normal" not in samples.columns:
        return None

    normal = samples.loc[sample].get("matched_normal", "")
    if pd.isna(normal) or normal in ["", ".", "NA"]:
        return None

    return normal


for sample in samples.index:
    normal = get_matched_normal(sample)
    if normal is None:
        continue
    if normal not in samples.index:
        raise ValueError(f"Sample '{sample}': matched_normal '{normal}' not found in {config['samples']}")
    if (normal, "N") not in units.index:
        raise ValueError(f"Sample '{sample}': matched_normal '{normal}' has no N unit in {config['units']}")


def get_matched_normal_bam_chr_input(wildcards):
    matched_normal = get_matched_normal(wildcards.sample)
    if matched_normal is None:
        raise ValueError(f"No matched normal defined for sample '{wildcards.sample}'")
    if config.get("deduplication") == "umi":
        return f"alignment/samtools_extract_reads_umi/{matched_normal}_N_{wildcards.chr}.umi.bam"
    return f"alignment/picard_mark_duplicates/{matched_normal}_N_{wildcards.chr}.bam"


def get_matched_normal_bam_chr_input_bai(wildcards):
    return get_matched_normal_bam_chr_input(wildcards) + ".bai"


def include_output_for_matched_normal(filedef, sample):
    if not filedef.get("requires_matched_normal", False):
        return True

    return get_matched_normal(sample) is not None


def get_vardict_min_af(wildcards):
    if config["deduplication"] == "umi":
        return config.get("vardict", {}).get("allele_frequency_threshold_umi", "0.001")
    else:
        return config.get("vardict", {}).get("allele_frequency_threshold", "0.01")


def get_vardict_extra(wildcards):
    extra = config.get("vardict", {}).get("extra", "-Q 1")
    if config["deduplication"] == "umi":
        extra += " -UN"
    return extra


def get_estimate_ctdna_fraction_vcf_input(wildcards):
    if config["deduplication"] == "umi":
        template = (
            "snv_indels/bcbio_variation_recall_ensemble/{{sample}}_{{type}}.ensembled.vep_annotated."
            "artifact_annotated.hotspot_annotated.background_annotated.duplex_annotated.include.exon."
            "filter.snv_hard_filter_umi.codon_snvs.sorted.vep_annotated.qci.vcf"
        )
    else:
        template = (
            "snv_indels/bcbio_variation_recall_ensemble/{{sample}}_{{type}}.ensembled.vep_annotated."
            "artifact_annotated.hotspot_annotated.background_annotated.include.exon."
            "filter.snv_hard_filter.codon_snvs.sorted.vep_annotated.qci.vcf"
        )
    return template.format(sample=wildcards.sample, type=wildcards.type)


def get_multiqc_input_files(wildcards):
    """
    Same file-resolution logic as the qc module's own multiqc rule (config["multiqc"]["reports"][...]
    ["qc_files"], per-sample/type expanded), plus excluded_samples_mqc.tsv when it actually exists.
    That file is only ever written by `hydra-genetics create-input-files --min-file-size ...` when that
    flag is used, so it can't be a plain config["multiqc"]["reports"][...]["qc_files"] entry: Snakemake
    requires every listed input to exist, and this one doesn't when --min-file-size isn't in use.
    """
    files = set(
        [
            file.format(
                sample=sample,
                type=u.type,
                lane=u.lane,
                flowcell=u.flowcell,
                barcode=u.barcode,
                read=read,
                ext=ext,
            )
            for file in config["multiqc"]["reports"][wildcards.report]["qc_files"]
            for sample in get_samples(samples)
            for u in units.loc[sample].dropna().itertuples()
            if u.type in config["multiqc"]["reports"][wildcards.report]["included_unit_types"]
            for read in ["fastq1", "fastq2"]
            for ext in config.get("picard_collect_multiple_metrics", {}).get("output_ext", [""])
            if "{sample}" in file or "{type}" in file
        ]
        + [
            file
            for file in config["multiqc"]["reports"][wildcards.report]["qc_files"]
            if "{sample}" not in file and "{type}" not in file
        ]
    )
    if os.path.isfile("excluded_samples_mqc.tsv"):
        files.add("excluded_samples_mqc.tsv")
    return files


def get_flowcell(units, wildcards):
    flowcells = set([u.flowcell for u in get_units(units, wildcards)])
    if len(flowcells) > 1:
        raise ValueError("Sample type combination from different sequence flowcells")
    return flowcells.pop()


def get_tc(wildcards):
    tc_method = wildcards.tc_method
    if tc_method == "pathology_purecn":
        tc = ""
        tc_file = f"cnv_sv/purecn_purity_file/{wildcards.sample}_{wildcards.type}.purity.txt"
        if os.path.exists(tc_file):
            with open(tc_file) as f:
                tc = f.read().strip()
        if tc == "" or float(tc) < 0.35:
            tc = float(get_sample(samples, wildcards)["tumor_content"])
            if tc > 1:
                tc = round(tc / 100, 2)
            return str(tc)
        else:
            return tc
    elif tc_method == "pathology":
        tc = float(get_sample(samples, wildcards)["tumor_content"])
        if tc > 1:
            tc = round(tc / 100, 2)
        return str(tc)
    else:
        tc_file = f"cnv_sv/purecn_purity_file/{wildcards.sample}_{wildcards.type}.purity.txt"
        if not os.path.exists(tc_file):
            return -1
        else:
            with open(tc_file) as f:
                tc = f.read().strip()
                if tc == "":
                    return "0.2"
                else:
                    return tc


def get_report_purity_ploidy(wildcards):
    # ichorCNA is only shown in the report headers for designs that set ichorcna_file (GMS-Solid)
    values = reports.get_purity_ploidy(wildcards)
    if "ichorcna_file" not in config:
        values["tc_ichorcna"] = None
        values["ploidy_ichorcna"] = None
    return values


def get_report_tc_general_report(wildcards):
    tc_pathology, tc_purecn, ploidy_purecn, tc_ichorcna, ploidy_ichorcna = reports.get_tc_general_report(wildcards)
    if "ichorcna_file" not in config:
        tc_ichorcna, ploidy_ichorcna = "NA", "NA"
    return [tc_pathology, tc_purecn, ploidy_purecn, tc_ichorcna, ploidy_ichorcna]


def get_tc_file(wildcards):
    tc_method = wildcards.tc_method
    if tc_method == "pathology_purecn":
        return [f"cnv_sv/purecn_purity_file/{wildcards.sample}_{wildcards.type}.purity.txt", "samples.tsv"]
    elif tc_method == "pathology":
        return "samples.tsv"
    else:
        return f"cnv_sv/purecn_purity_file/{wildcards.sample}_{wildcards.type}.purity.txt"


def resolve_dynamic_analyskod_path(wildcards, file_def):
    """
    Calculates and returns the fully resolved path for the 'analyskod' file.
    """
    analyskod = get_sample(samples, wildcards).get("analyskod", "")
    if pd.isna(analyskod) or analyskod in ["", "GMS560"]:
        # Samples without a specific analysis type get the full panel file
        analyskod = "GMS560"
    else:
        # Strip the "GMS" prefix, e.g. GMSBRC -> BRC
        analyskod = analyskod[3:]
        if analyskod == "MTC":
            analyskod = "TYR"
    full_path = file_def["input"].format(sample=wildcards.sample, type=wildcards.type, analyskod_placeholder=analyskod)
    return full_path


TOPO_FUSION_INPUTS = [
    "fusions/juli_call/{sample}_{type}.annotated.filtered.txt",
    "fusions/filter_fuseq_wes/{sample}_{type}.fuseq_wes.report.csv",
]


def get_topo_fusion_input(wildcards):
    """Filtered DNA fusion reports (JuLI, FuSeq_WES) that the output files request for this sample."""
    if not config.get("topo_input", {}).get("dna_fusions", True):
        return []
    analyskod = samples.loc[wildcards.sample].get("analyskod", "")
    files = []
    for filedef in output_spec["files"]:
        if filedef["input"] not in TOPO_FUSION_INPUTS or wildcards.type not in filedef["types"]:
            continue
        if "config_key" in filedef and not config_value_set(filedef["config_key"]):
            continue
        if "analyskod" in filedef and analyskod not in filedef["analyskod"]:
            continue
        files.append(filedef["input"].format(sample=wildcards.sample, type=wildcards.type))
    return sorted(set(files))


def get_topo_expected_from(wildcards):
    column = config.get("topo_check", {}).get("metadata_column", "analyskod")
    value = get_sample(samples, wildcards).get(column, "")
    return "" if pd.isna(value) else str(value)


def get_all_report_inputs(wildcards):
    """
    Iterates through the general_report file list and resolves paths.
    """
    # 1. Get the list of file definitions from your config (assuming general_report is loaded)
    file_definitions = general_report["files"]
    resolved_paths = []

    for filedef in file_definitions:
        # Check if this is the dynamic file definition
        if filedef.get("name") == "Coverage and mutations based on analysis type (analyskod)":
            # 2. Use the dynamic resolver function for the complex entry
            path = resolve_dynamic_analyskod_path(wildcards, filedef)
        else:
            # 3. Use the standard Snakemake wildcard substitution for static entries
            # Snakemake's 'input' function will automatically substitute {wildcard} here
            path = filedef["input"].format(**wildcards)

        resolved_paths.append(path)

    return resolved_paths


def generate_star_read_group(wildcards):
    return "-R '@RG\\tID:{}\\tSM:{}\\tPL:{}\\tPU:{}\\tLB:{}' -v 1 ".format(
        "{}_{}".format(wildcards.sample, wildcards.type),
        "{}_{}".format(wildcards.sample, wildcards.type),
        "Illumina",
        "{}_{}".format(wildcards.sample, wildcards.type),
        "{}_{}".format(wildcards.sample, wildcards.type),
    )


def generate_copy_code(workflow, output_spec):
    code = ""
    for filedef in output_spec["files"]:
        if filedef["input"] is None:
            continue

        input_file = filedef["input"]
        output_file = filedef["output"]
        rule_name = "_copy_{}".format("_".join(re.sub(r"[\"'-.,]", "", filedef["name"].strip().lower()).split()))
        result_file = os.path.basename(filedef["output"])

        mem_mb = config.get("_copy", {}).get("mem_mb", config["default_resources"]["mem_mb"])
        mem_per_cpu = config.get("_copy", {}).get("mem_mb", config["default_resources"]["mem_mb"])
        partition = config.get("_copy", {}).get("partition", config["default_resources"]["partition"])
        threads = config.get("_copy", {}).get("threads", config["default_resources"]["threads"])
        time = config.get("_copy", {}).get("time", config["default_resources"]["time"])
        copy_container = config.get("_copy", {}).get("container", config["default_container"])

        code += f'@workflow.rule(name="{rule_name}")\n'
        if input_file.startswith("{") and input_file.endswith("}"):
            code += f"@workflow.input({input_file[1:-1]})\n"
        else:
            code += f'@workflow.input("{input_file}")\n'
        code += f'@workflow.output("{output_file}")\n'
        code += f'@workflow.log("logs/{rule_name}_{result_file}.log")\n'
        code += f'@workflow.container("{copy_container}")\n'
        code += f'@workflow.resources(time = "{time}", threads = {threads}, mem_mb = {mem_mb}, mem_per_cpu = {mem_per_cpu}, partition = "{partition}")\n'
        code += '@workflow.shellcmd("cp --preserve=timestamps {input} {output}")\n\n'
        code += "@workflow.run\n"
        code += (
            f"def __rule_{rule_name}(input, output, params, wildcards, threads, resources, log, version, rule, "
            "conda_env, container_img, singularity_args, use_singularity, env_modules, bench_record, jobid, is_shell, "
            "bench_iteration, cleanup_scripts, shadow_dir, edit_notebook, conda_base_path, basedir, runtime_sourcecache_path, "
            "__is_snakemake_rule_func=True):\n"
            '\tshell ( "(cp --preserve=timestamps {input[0]} {output[0]}) &> {log}" , bench_record=bench_record, bench_iteration=bench_iteration)\n\n'
        )

    exec(compile(code, "result_to_copy", "exec"), workflow.globals)


generate_copy_code(workflow, output_spec)
