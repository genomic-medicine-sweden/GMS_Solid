import gzip
import os
import sys
import tempfile
import unittest

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from topo_input import (cnv_segments, fusion_gene, germline_keep, in_hotspot, infer_sex,  # noqa: E402
                        isoform_overrides, load_hotspots, splice_hgvsp_short, sv_table, variant_info)

CSQ_HEADER = '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence. Format: Allele|SYMBOL|Feature|MAX_AF|AF">\n'
VCF_HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1_T\n"


def write(path, text, gz=False):
    with (gzip.open(path, "wt") if gz else open(path, "w")) as fh:
        fh.write(text)
    return path


def germline_vcf(afs, chrom="chrX", start=3000000):
    lines = ["##fileformat=VCFv4.2\n", VCF_HEADER]
    for i, af in enumerate(afs):
        lines.append(f"{chrom}\t{start + i}\t.\tA\tG\t.\tPASS\t.\tGT:AF\t0/1:{af}\n")
    return "".join(lines)


class TestTopoInput(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def path(self, name):
        return os.path.join(self.dir, name)

    def test_infer_sex_female(self):
        vcf = write(self.path("g.vcf.gz"), germline_vcf([0.5] * 35), gz=True)
        self.assertEqual(infer_sex(vcf, "hg19"), ("Female", 35, 35))

    def test_infer_sex_male(self):
        vcf = write(self.path("g.vcf"), germline_vcf([0.5] * 5 + [1.0] * 100))
        self.assertEqual(infer_sex(vcf, "hg19"), ("Male", 5, 5))

    def test_infer_sex_contaminated_male_uses_narrow_count(self):
        # 22 SNPs in the wide window is between the limits; only 7 are in the narrow window
        vcf = write(self.path("g.vcf"), germline_vcf([0.5] * 7 + [0.1] * 15))
        self.assertEqual(infer_sex(vcf, "hg19"), ("Male", 7, 22))

    def test_infer_sex_unknown(self):
        vcf = write(self.path("g.vcf"), germline_vcf([0.5] * 25))
        self.assertEqual(infer_sex(vcf, "hg19")[0], "Unknown")

    def test_infer_sex_skips_par_and_autosomes(self):
        par = germline_vcf([0.5] * 40, start=100000)
        autosome = germline_vcf([0.5] * 40, chrom="chr1").split("\n", 2)[2]
        vcf = write(self.path("g.vcf"), par + autosome)
        self.assertEqual(infer_sex(vcf, "hg19"), ("Male", 0, 0))

    def test_infer_sex_hg38_par(self):
        # 2.75 Mb is outside PAR1 in hg19 but inside it in hg38
        vcf = write(self.path("g.vcf"), germline_vcf([0.5] * 40, start=2750000))
        self.assertEqual(infer_sex(vcf, "hg19")[0], "Female")
        self.assertEqual(infer_sex(vcf, "hg38")[0], "Male")

    def test_fusion_gene(self):
        self.assertEqual(fusion_gene("TMPRSS2"), "TMPRSS2")
        self.assertEqual(fusion_gene("Compl_ERG"), "ERG")
        self.assertEqual(fusion_gene("Flanking_ANKRD30BL"), "")
        self.assertEqual(fusion_gene("Flanking_TTTY23&TTTY23B"), "")
        self.assertEqual(fusion_gene("ETV6&NTRK3"), "ETV6")
        self.assertEqual(fusion_gene("MRE11"), "MRE11A")
        self.assertEqual(fusion_gene("."), "")

    def test_sv_table(self):
        juli = write(self.path("s.juli.txt"), "ChrA\tGeneA\tGeneB\tEvent\n"
                     "chr21\tTMPRSS2\tCompl_ERG\tDeletion\n"
                     "chr1\tCDC27\tFlanking_ANKRD30BL\tInterchromosomal_translocation\n"
                     "chr2\tFlanking_A\tFlanking_B\tInterchromosomal_translocation\n")
        fuseq = write(self.path("s.fuseq_wes.report.csv"), "fusion\tbreak_point1\n"
                      "ERG--TMPRSS2\tx\nETV6--NTRK3\ty\n")
        sv = sv_table([juli, fuseq], "S1_T")
        self.assertEqual(list(sv.columns), ["Sample_Id", "Site1_Hugo_Symbol", "Site2_Hugo_Symbol", "SV_Status", "Class",
                                            "Caller"])
        self.assertEqual(sv[["Site1_Hugo_Symbol", "Site2_Hugo_Symbol", "Caller"]].values.tolist(),
                         [["TMPRSS2", "ERG", "JuLI"], ["CDC27", "", "JuLI"], ["ETV6", "NTRK3", "FuSeq_WES"]])
        self.assertTrue((sv.SV_Status == "SOMATIC").all())
        empty = write(self.path("e.juli.txt"), "ChrA\tGeneA\tGeneB\tEvent\n")
        self.assertTrue(sv_table([empty], "S1_T").empty)
        self.assertTrue(sv_table([], "S1_T").empty)

    def test_cnv_segments(self):
        vcf = write(self.path("svdb.vcf"), "##fileformat=VCFv4.2\n" + VCF_HEADER
                    + "chr1\t100\t.\tN\t<DEL>\t.\tPASS\tEND=5000;CALLER=gatk;LOG_ODDS_RATIO=-0.4;PROBES=12\tGT\t0/1\n"
                    + "chr1\t100\t.\tN\t<DEL>\t.\tPASS\tEND=5000;CALLER=cnvkit;LOG_ODDS_RATIO=-0.6;PROBES=10\tGT\t0/1\n"
                    + "chrX\t200\t.\tN\t<COPY_NORMAL>\t.\tPASS\tEND=900;CALLER=gatk;LOG_ODDS_RATIO=0.01;PROBES=3\tGT\t0/0\n")
        seg = cnv_segments(vcf, "S1_T", "gatk")
        self.assertEqual(list(seg.columns), ["ID", "chrom", "loc.start", "loc.end", "num.mark", "seg.mean"])
        self.assertEqual(seg.values.tolist(), [["S1_T", "1", 100, 5000, 12, -0.4], ["S1_T", "X", 200, 900, 3, 0.01]])
        self.assertEqual(cnv_segments(vcf, "S1_T", "cnvkit").values.tolist(), [["S1_T", "1", 100, 5000, 10, -0.6]])
        self.assertTrue(cnv_segments(vcf, "S1_T", "jumble").empty)

    def test_hotspots(self):
        translation = write(self.path("tr.tsv"), "#Chr name\tNC ID\n"
                            "chr7\tNC_000007.13\t.\t1\nchr12\tNC_000012.11\t.\t1\n")
        hotspots = write(self.path("hs.csv"), "#Chr\tStart\tEnd\tReport\n"
                         "NC_000007.13\t140453136\t140453136\thotspot\n"
                         "NC_000012.11\t25398280\t25398285\tindel\n"
                         "NC_000012.11\t25000000\t25000000\tregion\n")
        hs = load_hotspots(hotspots, translation)
        self.assertTrue(in_hotspot(hs, "7", "140453136", "A"))
        self.assertTrue(in_hotspot(hs, "12", "25398278", "AAAT"))
        self.assertFalse(in_hotspot(hs, "12", "25000000", "A"))
        self.assertFalse(in_hotspot(hs, "7", "140453137", "A"))

    def test_germline_filter(self):
        vcf = write(self.path("v.vcf"), "##fileformat=VCFv4.2\n" + CSQ_HEADER + VCF_HEADER
                    + "chr1\t10\t.\tA\tG\t.\tPASS\tAF=0.3;CSQ=G|G1|NM_1.1|0.2|0.1\tGT\t0/1\n"
                    + "chr1\t20\t.\tA\tG\t.\tPASS\tAF=0.3;CSQ=G|G1|NM_1.1||\tGT\t0/1\n"
                    + "chr1\t30\t.\tA\tG\t.\tPASS\tAF=0.02;CSQ=G|G1|NM_1.1||\tGT\t0/1\n"
                    + "chr1\t40\t.\tA\tG\t.\tPASS\tAF=0.5;CSQ=G|G1|NM_1.1|0.3|0.3\tGT\t0/1\n")
        maf = pd.DataFrame({"Chromosome": ["1"] * 4, "vcf_pos": [10, 20, 30, 40], "vcf_ref": ["A"] * 4,
                            "vcf_alt": ["G"] * 4})
        hotspots = {"1": [(40, 40)]}
        keep = germline_keep(maf, variant_info(vcf), hotspots, 0.05, 0.0001)
        # population variant out, somatic-like in, low VAF out, hotspot kept despite population AF
        self.assertEqual(keep.tolist(), [False, True, False, True])

    def test_isoform_overrides(self):
        vcf = write(self.path("v.vcf"), "##fileformat=VCFv4.2\n" + CSQ_HEADER + VCF_HEADER
                    + "chr1\t10\t.\tA\tG\t.\tPASS\tCSQ=G|TP53|NM_000546.6||,G|TP53|NM_001126112.3||\tGT\t0/1\n")
        msk = write(self.path("msk.tsv"), "#enst_id\tgene_name\trefseq_id\nENST1\tTP53\tNM_000546.5\n"
                    "ENST2\tKRAS\tNM_033360.3\n")
        self.assertEqual(isoform_overrides(msk, vcf), {"NM_000546.6": "TP53"})

    def test_splice_hgvsp_short(self):
        self.assertEqual(splice_hgvsp_short("c.1234+1G>A"), "p.X412_splice")
        self.assertEqual(splice_hgvsp_short("c.-5G>A"), "p.X1_splice")
        self.assertEqual(splice_hgvsp_short("n.12A>G"), "")


if __name__ == "__main__":
    unittest.main()
