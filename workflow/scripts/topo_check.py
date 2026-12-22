"""Compare the TOPO prediction with the tumour type given for the sample in samples.tsv.

The value is read from the samples.tsv column set by topo_check: metadata_column (e.g. analyskod)
and reported as expected_from. The expected TOPO classes are looked up in the optional classes
file (columns value and topo_classes, '|'-separated). A value missing from the file is used as it
is when it consists of TOPO class names (e.g. LUNG or BREAST|GYN).
status:
    FLAG         none of the expected classes is in TOPO's top 3 and the top class has probability
                 >= flag_min_probability, or the top class is another class with probability
                 >= flag_probability; check for a sample mix-up or another primary
    UNCERTAIN    none of the expected classes is in TOPO's top 3, but the top class has probability
                 < flag_min_probability; TOPO has too little signal to point to a mix-up
    OK           otherwise
    NO_CALL      TOPO could not make a prediction (see no_call_reason)
    NOT_CHECKED  the sample has no value, or the value gives no TOPO classes (e.g. CUP or a
                 panel-wide analysis)
"""
import pandas as pd

TOPO_CLASSES = {"BLADDER", "BREAST", "CNS", "COLORECTAL", "ESOPHAGOGASTRIC", "GERM_CELL", "GIST", "GYN", "HEAD_NECK",
                "HEPATO", "LUNG", "MBL", "MESOTHELIOMA", "NEUROBLASTOMA", "PANCREATOBILIARY", "PROSTATE", "RENAL",
                "RETINOBLASTOMA", "SKIN_AND_MELANOMA", "SOFT_TISSUE", "THYROID", "UVEAL_MEL"}
COLUMNS = ["sample", "expected_from", "expected", "Pred1", "Conf1", "Pred2", "Conf2", "Pred3", "Conf3", "tier",
           "status", "comment", "sex", "usable_mutations", "usable_svs", "cna_observed_bin_fraction"]


def expected_classes(classes_file, value):
    """TOPO classes expected for a samples.tsv value: from the classes file, else the value itself."""
    if not value:
        return []
    if classes_file:
        classes = pd.read_csv(classes_file, sep="\t", dtype=str, keep_default_na=False).set_index("value")
        if value in classes.index:
            return [c for c in classes.at[value, "topo_classes"].split("|") if c]
    names = value.split("|")
    return names if set(names) <= TOPO_CLASSES else []


def check(prediction, expected, flag_probability, flag_min_probability):
    """Status and comment for one prediction row (dict)."""
    if not prediction.get("Pred1"):
        return "NO_CALL", prediction.get("no_call_reason", "")
    if not expected:
        return "NOT_CHECKED", "no expected TOPO classes for this sample"
    top3 = [prediction.get(f"Pred{i}") for i in (1, 2, 3)]
    conf1 = float(prediction["Conf1"])
    if not set(expected) & set(top3):
        if conf1 < flag_min_probability:
            return "UNCERTAIN", f"expected class not in TOPO top 3; top probability < {flag_min_probability}"
        return "FLAG", "expected class not in TOPO top 3"
    if prediction["Pred1"] not in expected and conf1 >= flag_probability:
        return "FLAG", f"another class with probability >= {flag_probability}"
    return "OK", ""


def topo_check(prediction_file, classes_file, sample, value, flag_probability, flag_min_probability):
    prediction = pd.read_csv(prediction_file, sep="\t", dtype=str, keep_default_na=False).iloc[0].to_dict()
    expected = expected_classes(classes_file, value)
    status, comment = check(prediction, expected, flag_probability, flag_min_probability)
    row = {**prediction, "sample": sample, "expected_from": value, "expected": "|".join(expected),
           "status": status, "comment": comment}
    return pd.DataFrame([row]).reindex(columns=COLUMNS)


def main(snakemake):
    p = snakemake.params
    classes = getattr(snakemake.input, "classes", None) or None
    topo_check(snakemake.input.prediction, classes, p.sample, p.expected_from, p.flag_probability,
               p.flag_min_probability).to_csv(snakemake.output.tsv, sep="\t", index=False)


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
