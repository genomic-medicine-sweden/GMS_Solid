import os
import sys
import tempfile
import unittest
from types import SimpleNamespace

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from extract_jumble_hrd_score import HEADER, main  # noqa: E402

BEST = "best estimate (PureCN)"


class TestExtractJumbleHrdScore(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.hrd_csv = os.path.join(self.temp_dir.name, "S_T.jumble_hrd.csv")
        self.output_txt = os.path.join(self.temp_dir.name, "jumble_hrd.txt")
        self.purecn = os.path.join(self.temp_dir.name, "purecn.csv")
        self.ichorcna = os.path.join(self.temp_dir.name, "params.txt")

        # As JumbleCNV writes it: 0.01 to 1.00, NA below 0.05, calibrated from 0.10
        fractions = [round(0.01 * i, 2) for i in range(1, 101)]
        table = pd.DataFrame({"fraction": fractions})
        for offset, cancer_type in enumerate(["Breast", "Ovary", "Pancreas", "Prostate"]):
            table[cancer_type] = [None if f < 0.05 else round(f / 2 + offset / 10, 3) for f in fractions]
        table["calibrated"] = ["TRUE" if f >= 0.10 else "FALSE" for f in fractions]
        table["at_supplied_fraction"] = "FALSE"
        table.to_csv(self.hrd_csv, index=False, na_rep="NA")

    def tearDown(self):
        self.temp_dir.cleanup()

    def run_main(self, pathology_tc="0", purecn=(None, None), ichorcna=("0", "2")):
        with open(self.purecn, "w") as f:
            f.write('"Sampleid","Purity","Ploidy","Sex"\n')
            if purecn[0] is not None:
                f.write(f'"S_T",{purecn[0]},{purecn[1]},"F"\n')
        with open(self.ichorcna, "w") as f:
            f.write(f"Gender:\tfemale\nTumor Fraction:\t{ichorcna[0]}\nPloidy:\t{ichorcna[1]}\n")
        snakemake = SimpleNamespace(
            input=SimpleNamespace(hrd_csv=self.hrd_csv, purecn_csv=self.purecn, ichorcna_params=self.ichorcna),
            params=SimpleNamespace(pathology_tc=pathology_tc),
            output=SimpleNamespace(hrd_score=self.output_txt),
        )
        main(snakemake)
        return pd.read_csv(self.output_txt, dtype=str, keep_default_na=False).set_index("method")

    def test_header_and_rows(self):
        out = self.run_main(purecn=(0.3, 2))
        self.assertEqual(list(out.reset_index().columns), HEADER)
        self.assertEqual(list(out.index), [BEST, "pathology", "PureCN", "ichorCNA"])

    def test_all_cancer_types_at_dna_fraction(self):
        # PureCN: 0.4 * 3.5 / (0.4 * 3.5 + 2 * 0.6) = 0.54
        out = self.run_main(purecn=(0.4, 3.5))
        self.assertEqual(out.loc["PureCN", "DNA_fraction"], "0.54")
        self.assertEqual(out.loc["PureCN", "Breast"], "0.27")
        self.assertEqual(out.loc["PureCN", "Prostate"], "0.57")
        self.assertEqual(out.loc["PureCN", "calibrated"], "yes")
        self.assertEqual(list(out.loc[BEST]), list(out.loc["PureCN"]))

    def test_pathology_percent_read_at_purity(self):
        out = self.run_main(pathology_tc="30")
        self.assertEqual(out.loc["pathology", "DNA_fraction"], "0.3")
        self.assertEqual(out.loc["pathology", "ploidy"], "-")
        self.assertEqual(out.loc["pathology", "Ovary"], "0.25")

    def test_low_fraction_uncalibrated_and_below_floor(self):
        out = self.run_main(pathology_tc="0.07", ichorcna=("0.03", "2"))
        self.assertEqual(out.loc["pathology", "calibrated"], "no")
        self.assertEqual(out.loc["pathology", "Breast"], "0.035")
        self.assertEqual(out.loc["ichorCNA", "Breast"], "-")

    def test_missing_estimates(self):
        out = self.run_main()
        for method in [BEST, "pathology", "PureCN", "ichorCNA"]:
            self.assertEqual(out.loc[method, "Breast"], "-")
            self.assertEqual(out.loc[method, "calibrated"], "-")


if __name__ == "__main__":
    unittest.main()
