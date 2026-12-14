import csv
import math
import sys

import pandas as pd

CANCER_TYPES = ["Breast", "Ovary", "Pancreas", "Prostate"]
HEADER = ["method", "purity", "ploidy", "DNA_fraction", "calibrated"] + CANCER_TYPES + ["HRD", "manual_review"]
DEFAULT_CUTOFF = 0.5


def normalise_tc(value):
    """Tumor content as a fraction, or None when missing, invalid or 0. Values above 1 are percentages."""
    try:
        tc = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(tc) or tc <= 0:
        return None
    return round(tc / 100, 2) if tc > 1 else tc


def to_float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(number) else number


def read_purecn(path):
    """Purity and ploidy from the same PureCN fit (its csv), or None for each when missing."""
    try:
        row = pd.read_csv(path).iloc[0]
    except (FileNotFoundError, pd.errors.EmptyDataError, IndexError):
        return None, None
    ploidy = to_float(row.get("Ploidy"))
    return normalise_tc(row.get("Purity")), ploidy if ploidy and ploidy > 0 else None


def read_ichorcna(path):
    """Tumor fraction and ploidy from an ichorCNA params.txt ('Tumor Fraction:' and 'Ploidy:' lines)."""
    values = {}
    with open(path) as f:
        for line in f:
            for key in ("Tumor Fraction", "Ploidy"):
                if line.startswith(f"{key}:") and key not in values:
                    values[key] = line.split(":", 1)[1].strip()
    ploidy = to_float(values.get("Ploidy"))
    return normalise_tc(values.get("Tumor Fraction")), ploidy if ploidy and ploidy > 0 else None


def dna_fraction(purity, ploidy):
    """Tumor DNA fraction, the fraction the JumbleHRD table is indexed by, from tumor cell purity and ploidy."""
    if purity is None or ploidy is None:
        return None
    return purity * ploidy / (purity * ploidy + 2 * (1 - purity))


def read_hrd_table(path):
    """JumbleHRD table: one row per assumed tumor DNA fraction, one probability column per cancer type."""
    df = pd.read_csv(path)
    missing = [c for c in ["fraction", "calibrated"] + CANCER_TYPES if c not in df.columns]
    if missing:
        print(f"Error: JumbleHRD CSV file {path} is missing columns {missing}.", file=sys.stderr)
        sys.exit(1)
    return df


def hrd_at(df, fraction):
    """The table row at the fraction closest to fraction, or None without a fraction or table."""
    if fraction is None or df.empty:
        return None
    return df.loc[(df["fraction"] - fraction).abs().idxmin()]


def fmt(value, digits):
    # "-" rather than NA: the general report reads NA as a missing number and shows NaN
    if value is None or pd.isna(value):
        return "-"
    return round(float(value), digits)


def fmt_calibrated(value):
    if value is None or pd.isna(value):
        return "-"
    return "yes" if str(value).upper() == "TRUE" else "no"


def cutoffs(configured):
    """HRD cutoff per cancer type: the configured value, else DEFAULT_CUTOFF."""
    configured = configured or {}
    return {t: float(configured.get(t, DEFAULT_CUTOFF)) for t in CANCER_TYPES}


def hrd_call(scores, cutoff):
    """Cancer types whose probability is at or above its cutoff, 'negative' when none, '-' without scores."""
    known = {t: s for t, s in scores.items() if s is not None and not pd.isna(s)}
    if not known:
        return "-"
    positive = [t for t in CANCER_TYPES if t in known and known[t] >= cutoff[t]]
    return ";".join(positive) if positive else "negative"


def review(score_sets, cutoff, margin):
    """'yes' when, for any cancer type, the scores give different calls or any is within margin of the cutoff."""
    for t in CANCER_TYPES:
        values = [s[t] for s in score_sets if s[t] is not None and not pd.isna(s[t])]
        if not values:
            continue
        different_calls = min(values) < cutoff[t] <= max(values)
        close_to_cutoff = any(abs(v - cutoff[t]) <= margin for v in values)
        if different_calls or close_to_cutoff:
            return True
    return False


def main(snakemake):
    df = read_hrd_table(snakemake.input.hrd_csv)

    # Each method's purity and ploidy come from the same fit and are only combined with each other.
    # Without a ploidy (pathology) the tumor DNA fraction is the purity, which holds at ploidy 2.
    methods = [
        ("pathology", normalise_tc(snakemake.params.pathology_tc), None),
        ("PureCN", *read_purecn(snakemake.input.purecn_csv)),
        ("ichorCNA", *read_ichorcna(snakemake.input.ichorcna_params)),
    ]
    rows = []
    for name, purity, ploidy in methods:
        fraction = purity if ploidy is None else dna_fraction(purity, ploidy)
        rows.append((name, purity, ploidy, fraction))
    rows.insert(0, ("best estimate (PureCN)",) + rows[1][1:])

    cutoff = cutoffs(snakemake.params.hrd_cutoff)
    table_rows = [hrd_at(df, fraction) for _, _, _, fraction in rows]
    scores = [{t: None if row is None else row[t] for t in CANCER_TYPES} for row in table_rows]

    # Manual review on the best estimate, as for the GIS: the best estimate, ichorCNA and pathology scores
    # give different calls or are close to a cutoff, the PureCN and ichorCNA DNA fractions differ,
    # or the best estimate is read below the fraction JumbleHRD is calibrated for
    best, pathology, purecn, ichorcna = rows
    dna_fractions_differ = (
        purecn[3] is not None
        and ichorcna[3] is not None
        and abs(purecn[3] - ichorcna[3]) > float(snakemake.params.dna_fraction_review_margin)
    )
    scores_differ = review([scores[0], scores[3], scores[1]], cutoff, float(snakemake.params.review_margin))
    best_uncalibrated = fmt_calibrated(None if table_rows[0] is None else table_rows[0]["calibrated"]) == "no"
    flag = "yes" if scores_differ or dna_fractions_differ or best_uncalibrated else "no"

    with open(snakemake.output.hrd_score, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(HEADER)
        for i, (name, purity, ploidy, fraction) in enumerate(rows):
            row = table_rows[i]
            calibrated = fmt_calibrated(None if row is None else row["calibrated"])
            writer.writerow(
                [name, fmt(purity, 2), fmt(ploidy, 2), fmt(fraction, 2), calibrated]
                + [fmt(scores[i][t], 3) for t in CANCER_TYPES]
                + [hrd_call(scores[i], cutoff), flag if i == 0 else "-"]
            )


if __name__ == "__main__":
    main(snakemake)
