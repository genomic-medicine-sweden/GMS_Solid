import csv
import math
import sys

import pandas as pd

CANCER_TYPES = ["Breast", "Ovary", "Pancreas", "Prostate"]
HEADER = ["method", "purity", "ploidy", "DNA_fraction", "calibrated"] + CANCER_TYPES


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

    with open(snakemake.output.hrd_score, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(HEADER)
        for name, purity, ploidy, fraction in rows:
            row = hrd_at(df, fraction)
            scores = [fmt(None if row is None else row[t], 3) for t in CANCER_TYPES]
            calibrated = fmt_calibrated(None if row is None else row["calibrated"])
            writer.writerow([name, fmt(purity, 2), fmt(ploidy, 2), fmt(fraction, 2), calibrated] + scores)


if __name__ == "__main__":
    main(snakemake)
