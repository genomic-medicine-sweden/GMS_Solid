import os
import sys
import tempfile
import unittest

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from topo_check import check, expected_classes, topo_check  # noqa: E402

CLASSES = "value\ttopo_classes\tdescription\nGMSLUN\tLUNG\tLung\nGMSBRC\tPROSTATE|GYN|BREAST\tBRCA\nGMS560\t\tPanel\n"


def prediction(pred, conf):
    row = {"no_call_reason": ""}
    for i, (p, c) in enumerate(zip(pred, conf), 1):
        row[f"Pred{i}"], row[f"Conf{i}"] = p, str(c)
    return row


class TestTopoCheck(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.classes = os.path.join(self.tmp.name, "classes.tsv")
        with open(self.classes, "w") as fh:
            fh.write(CLASSES)

    def tearDown(self):
        self.tmp.cleanup()

    def test_expected_classes(self):
        self.assertEqual(expected_classes(self.classes, "GMSBRC"), ["PROSTATE", "GYN", "BREAST"])
        self.assertEqual(expected_classes(self.classes, "GMS560"), [])
        self.assertEqual(expected_classes(self.classes, "GMSXXX"), [])
        self.assertEqual(expected_classes(self.classes, ""), [])

    def test_expected_classes_topo_names(self):
        self.assertEqual(expected_classes(self.classes, "LUNG"), ["LUNG"])
        self.assertEqual(expected_classes(self.classes, "BREAST|GYN"), ["BREAST", "GYN"])
        self.assertEqual(expected_classes(self.classes, "BREAST|NOT_A_CLASS"), [])
        self.assertEqual(expected_classes(None, "LUNG"), ["LUNG"])
        self.assertEqual(expected_classes(None, "GMSLUN"), [])

    def test_ok(self):
        p = prediction(["LUNG", "BREAST", "GYN"], [0.9, 0.05, 0.02])
        self.assertEqual(check(p, ["LUNG"], 0.73, 0.46)[0], "OK")

    def test_ok_low_confidence_other_class(self):
        p = prediction(["BREAST", "LUNG", "GYN"], [0.6, 0.3, 0.05])
        self.assertEqual(check(p, ["LUNG"], 0.73, 0.46)[0], "OK")

    def test_flag_not_in_top3(self):
        p = prediction(["BREAST", "GYN", "COLORECTAL"], [0.46, 0.3, 0.1])
        self.assertEqual(check(p, ["LUNG"], 0.73, 0.46), ("FLAG", "expected class not in TOPO top 3"))

    def test_uncertain_not_in_top3_low_probability(self):
        p = prediction(["BREAST", "GYN", "COLORECTAL"], [0.4, 0.3, 0.1])
        self.assertEqual(check(p, ["LUNG"], 0.73, 0.46),
                         ("UNCERTAIN", "expected class not in TOPO top 3; top probability < 0.46"))

    def test_flag_confident_other_class(self):
        p = prediction(["BREAST", "LUNG", "GYN"], [0.73, 0.2, 0.05])
        self.assertEqual(check(p, ["LUNG"], 0.73, 0.46)[0], "FLAG")

    def test_any_expected_class_counts(self):
        p = prediction(["PROSTATE", "LUNG", "BLADDER"], [0.95, 0.03, 0.01])
        self.assertEqual(check(p, ["PROSTATE", "GYN", "BREAST"], 0.73, 0.46)[0], "OK")

    def test_not_checked(self):
        p = prediction(["LUNG", "BREAST", "GYN"], [0.9, 0.05, 0.02])
        self.assertEqual(check(p, [], 0.73, 0.46)[0], "NOT_CHECKED")

    def test_no_call(self):
        p = {"Pred1": "", "no_call_reason": "CNA coverage too low"}
        self.assertEqual(check(p, ["LUNG"], 0.73, 0.46), ("NO_CALL", "CNA coverage too low"))

    def test_topo_check_table(self):
        path = os.path.join(self.tmp.name, "prediction.tsv")
        with open(path, "w") as fh:
            fh.write("SAMPLE_ID\tPred1\tConf1\tPred2\tConf2\tPred3\tConf3\ttier\tstatus\tno_call_reason\t"
                     "usable_mutations\tcna_observed_bin_fraction\tsex\n")
            fh.write("S1_T\tCOLORECTAL\t0.95\tLUNG\t0.02\tGYN\t0.01\tHIGH\tSUCCESS\t\t7\t0.98\tFemale\n")
        df = topo_check(path, self.classes, "S1_T", "GMSLUN", 0.73, 0.46)
        self.assertEqual(df.iloc[0]["sample"], "S1_T")
        self.assertEqual(df.iloc[0]["expected_from"], "GMSLUN")
        self.assertEqual(df.iloc[0]["expected"], "LUNG")
        self.assertEqual(df.iloc[0]["status"], "FLAG")
        self.assertEqual(df.iloc[0]["Pred1"], "COLORECTAL")
        self.assertEqual(df.columns[-4:].tolist(), ["sex", "usable_mutations", "usable_svs", "cna_observed_bin_fraction"])
        self.assertEqual(df.iloc[0][["sex", "usable_mutations", "cna_observed_bin_fraction"]].tolist(),
                         ["Female", "7", "0.98"])


if __name__ == "__main__":
    unittest.main()
