"""Run TOPO (viktorlj/tissue-classifier) on one sample made by topo_input.py.

Runs in the TOPO container. TOPO writes prediction.json, report.pdf and report.html to
<output_dir>/<sample>/; the feature tables it also writes there (features_fold*.csv) are removed.
hg38 input is lifted over to hg19 by TOPO; the chain file is read from TOPO_LIFTOVER_CHAIN (set in
the container) instead of being downloaded. The prediction table has one row: SAMPLE_ID, Pred1-3
and Conf1-3 (calibrated probabilities), TOPO status, confidence tier, model mode, no-call reason,
input counts and sex. The SV table is given to TOPO only when DNA fusion calling was run for the
sample (use_sv); otherwise TOPO treats SVs as not measured and usable_svs is empty. A sample TOPO
cannot call (TECHNICAL_NO_CALL) has empty predictions.
TOPO's progress messages (INFO), such as when SHAP starts and how long it took, and Python warnings
are written to the rule's log file; the font subsetting messages of the PDF report are left out.
"""
import glob
import json
import logging
import os
from pathlib import Path

import pandas as pd

COLUMNS = ["SAMPLE_ID", "Pred1", "Conf1", "Pred2", "Conf2", "Pred3", "Conf3", "tier", "status", "mode",
           "no_call_reason", "usable_mutations", "usable_svs", "cna_observed_bin_fraction", "sex"]


def use_local_liftover_chain():
    from pyliftover import LiftOver
    import tissue_classifier.preprocessing.liftover as liftover

    chain = os.environ.get("TOPO_LIFTOVER_CHAIN")
    if chain:
        liftover._get_liftover = lambda: LiftOver(chain)


def prediction_row(sample, out, payload, sex):
    inputs = payload["inputs"]
    row = {"SAMPLE_ID": sample, "status": out.status, "mode": payload["active_model_mode"],
           "no_call_reason": payload["no_call_reason"] or "",
           "usable_mutations": inputs["usable_mutations_274g"],
           "usable_svs": inputs["usable_sv_274g"] if inputs.get("sv_supplied") else "",
           "cna_observed_bin_fraction": round(inputs["cna_observed_bin_fraction"], 3), "sex": sex}
    if out.prediction is not None:
        for c in out.prediction.top3:
            row[f"Pred{c.rank}"] = c.tumor_type
            row[f"Conf{c.rank}"] = round(c.probability, 4)
        row["tier"] = out.prediction.policy_tier_code
    return row


def setup_logging(log_file):
    handler = logging.FileHandler(log_file) if log_file else logging.StreamHandler()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        handlers=[handler], force=True)
    logging.captureWarnings(True)
    logging.getLogger("fontTools").setLevel(logging.WARNING)


def main(snakemake):
    log = getattr(snakemake, "log", None)
    setup_logging(log[0] if log else None)

    import torch
    from tissue_classifier.config import PipelineConfig
    from tissue_classifier.pipeline import run_pipeline

    torch.set_num_threads(snakemake.threads)
    logging.info("TOPO on %s: %d threads, %d SHAP permutations", snakemake.params.sample, snakemake.threads,
                 snakemake.params.shap_permutations)
    use_local_liftover_chain()
    p = snakemake.params
    sex = pd.read_csv(snakemake.input.sex, sep="\t", dtype=str).sex.iloc[0]
    cfg = PipelineConfig(
        maf_path=Path(snakemake.input.maf), seg_path=Path(snakemake.input.seg), sample_id=p.sample,
        sv_path=Path(snakemake.input.sv) if p.use_sv else None,
        genome=p.genome, sex=None if sex == "Unknown" else sex, output_dir=Path(p.output_dir), device="cpu",
        compute_shap=p.shap_permutations > 0, shap_permutations=p.shap_permutations, generate_html=True,
    )
    out = run_pipeline(cfg)
    for features in glob.glob(os.path.join(p.output_dir, p.sample, "features_fold*.csv")):
        os.remove(features)
    payload = json.loads(out.prediction_json_path.read_text())
    pd.DataFrame([prediction_row(p.sample, out, payload, sex)]).reindex(columns=COLUMNS).to_csv(
        snakemake.output.tsv, sep="\t", index=False)


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
