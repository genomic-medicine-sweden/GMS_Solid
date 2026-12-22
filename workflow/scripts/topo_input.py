"""Make the TOPO input files for one tumour sample.

Mutations: the hard-filtered exon VCF annotated by VEP without --pick is converted to MAF with
vcf2maf-py, choosing the MSK (MSKCC) RefSeq isoform of each gene when VEP reports it. With the
germline filter, a variant is kept when it lies in a hotspot (Report hotspot or indel in the hotspot
list), or when VAF >= min_vaf and both MAX_AF and 1000G AF in the CSQ are <= max_pop_af. TOPO
uses GENIE v20 gene symbols, so the current HGNC symbols VEP reports are renamed (GENIE_SYMBOLS).
The FILTER column is dropped because TOPO keeps only PASS rows, and the pipeline has already chosen
which variants to report.

Copy number: the segments of one caller (cnv_caller: gatk, cnvkit or jumble) in the svdb query
VCF, with the raw log2 ratio (LOG_ODDS_RATIO) as seg.mean.

Structural variants: the DNA fusion reports made for the sample (filtered JuLI, columns GeneA and
GeneB, and filtered FuSeq_WES, column fusion as GENEA--GENEB) become one SV row per gene pair, with
GENIE v20 symbols. In JuLI gene fields, Compl_ is removed, Flanking_ fields (breakpoint outside a
gene) are left out and of genes joined by & the first is used. A pair called by both callers is kept
once. Without fusion reports the SV table has only a header.

Sex: SNPs on chrX outside the PARs in the germline VCF, counted with VAF 0.05-0.95 (wide) and
0.2-0.8 (narrow). A count >= 30 is Female and <= 20 Male, using the wide count first and the
narrow count when the wide count is between the limits; Unknown if both are. The wide window keeps
heterozygous SNPs in tumours that have lost one X; the narrow one ignores low-VAF SNPs from
contamination in male samples.
"""
import collections
import gzip
import re
import urllib.parse

import pandas as pd

GENIE_SYMBOLS = {"H3-3A": "H3F3A", "H3C2": "HIST1H3B", "MRE11": "MRE11A", "PRKN": "PARK2",
                 "TENT5C": "FAM46C", "ELOC": "TCEB1"}
NCBI_BUILD = {"hg19": "GRCh37", "hg38": "GRCh38"}
PAR = {"hg19": (2699520, 154931044), "hg38": (2781479, 155701383)}  # end of PAR1, start of PAR2
FEMALE_MIN_HET, MALE_MAX_HET = 30, 20
WIDE_AF = (0.05, 0.95)
NARROW_AF = (0.2, 0.8)
SEG_COLUMNS = ["ID", "chrom", "loc.start", "loc.end", "num.mark", "seg.mean"]
SV_COLUMNS = ["Sample_Id", "Site1_Hugo_Symbol", "Site2_Hugo_Symbol", "SV_Status", "Class", "Caller"]
MAF_COLUMNS = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Reference_Allele", "Tumor_Seq_Allele2",
               "Variant_Classification", "Variant_Type", "Tumor_Sample_Barcode"]


def strip_chr(chrom):
    return chrom[3:] if chrom.startswith("chr") else chrom


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_info(field):
    return dict(x.split("=", 1) for x in field.split(";") if "=" in x)


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def csq_format(line):
    return line.split("Format: ")[1].rstrip('">\n').split("|")


def vcf_sample_name(vcf):
    with open_text(vcf) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9]
    raise ValueError(f"no sample column in {vcf}")


def csq_transcripts(vcf):
    """Versioned transcript IDs present in the CSQ field."""
    feature_idx = None
    found = set()
    with open_text(vcf) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                feature_idx = csq_format(line).index("Feature")
            elif not line.startswith("#"):
                info = parse_info(line.split("\t")[7])
                for entry in info.get("CSQ", "").split(","):
                    parts = entry.split("|")
                    if feature_idx is not None and len(parts) > feature_idx and parts[feature_idx]:
                        found.add(parts[feature_idx])
    return found


def isoform_overrides(msk_isoforms, vcf):
    """MSK RefSeq isoforms, matched on unversioned ID to the versions in this VCF: {transcript: gene}."""
    msk = pd.read_csv(msk_isoforms, sep="\t", comment="#", names=["enst_id", "gene", "refseq_id"])
    versioned = {t.split(".")[0]: t for t in csq_transcripts(vcf) if t.startswith("NM_")}
    return {versioned[r.split(".")[0]]: g for r, g in zip(msk.refseq_id, msk.gene) if r.split(".")[0] in versioned}


def variant_info(vcf):
    """VAF and population AFs per (chrom, pos, ref, alt), from the first CSQ entry."""
    csq_fields = []
    info_by_key = {}
    with open_text(vcf) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                csq_fields = csq_format(line)
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            info = parse_info(cols[7])
            fmt = dict(zip(cols[8].split(":"), cols[9].split(":"))) if len(cols) > 9 else {}
            csq = dict(zip(csq_fields, info.get("CSQ", "").split(",")[0].split("|")))
            for alt in cols[4].split(","):
                info_by_key[(strip_chr(cols[0]), cols[1], cols[3], alt)] = {
                    "vaf": to_float(info.get("AF", fmt.get("AF"))),
                    "max_af": to_float(csq.get("MAX_AF")),
                    "af_1000g": to_float(csq.get("AF")),
                }
    return info_by_key


def load_hotspots(path, chr_translation):
    """Hotspot positions (Report hotspot or indel) per chromosome as (start, end) ranges."""
    nc_to_chr = {}
    with open(chr_translation) as fh:
        for line in fh:
            if not line.startswith("#"):
                parts = line.split("\t")
                nc_to_chr[parts[1]] = strip_chr(parts[0])
    hs = pd.read_csv(path, sep="\t", dtype=str)
    hs = hs[hs.Report.isin(["hotspot", "indel"])]
    ranges = collections.defaultdict(list)
    for nc, start, end in zip(hs["#Chr"], hs.Start, hs.End):
        if nc in nc_to_chr:
            ranges[nc_to_chr[nc]].append((int(start), int(end)))
    return ranges


def in_hotspot(hotspots, chrom, pos, ref):
    start, end = int(pos), int(pos) + max(len(ref), 1) - 1
    return any(s <= end and e >= start for s, e in hotspots.get(chrom, []))


def germline_keep(maf, info, hotspots, min_vaf, max_pop_af):
    """Boolean mask of the MAF rows that pass the germline filter."""
    keep = []
    for chrom, pos, ref, alt in zip(maf.Chromosome, maf.vcf_pos.astype(str), maf.vcf_ref, maf.vcf_alt):
        r = info.get((chrom, pos, ref, alt), {})
        population_ok = r.get("max_af", 0.0) <= max_pop_af and r.get("af_1000g", 0.0) <= max_pop_af
        keep.append(in_hotspot(hotspots, chrom, pos, ref) or (r.get("vaf", 0.0) >= min_vaf and population_ok))
    return pd.Series(keep, index=maf.index, dtype=bool)


def splice_hgvsp_short(hgvsc):
    """p.X<codon>_splice from the first c. position, as in mskcc/vcf2maf."""
    m = re.match(r"c\.(-?\d+)", hgvsc)
    if not m:
        return ""
    c_pos = max(int(m.group(1)), 1)
    return f"p.X{round((c_pos + c_pos % 3) / 3)}_splice"


def convert_vcf(vcf, sample, genome, msk_isoforms):
    from vcf2maf_py import convert_vcf_to_maf

    rows = convert_vcf_to_maf(vcf, tumor_id=vcf_sample_name(vcf), ncbi_build=NCBI_BUILD[genome],
                              isoform_overrides=isoform_overrides(msk_isoforms, vcf))
    maf = pd.DataFrame(rows)
    if maf.empty:
        return pd.DataFrame(columns=MAF_COLUMNS)
    for col in ("HGVSc", "HGVSp", "HGVSp_Short"):
        maf[col] = maf[col].fillna("").map(urllib.parse.unquote)
    splice = (maf.Variant_Classification == "Splice_Site") & (maf.HGVSp_Short == "")
    maf.loc[splice, "HGVSp_Short"] = maf.loc[splice, "HGVSc"].map(splice_hgvsp_short)
    maf["Hugo_Symbol"] = maf["Hugo_Symbol"].fillna("").replace("", "Unknown").replace(GENIE_SYMBOLS)
    maf["Tumor_Sample_Barcode"] = sample
    maf["Chromosome"] = maf["Chromosome"].map(strip_chr)
    maf["Mutation_Status"] = "SOMATIC"
    return maf.drop(columns=[c for c in ("FILTER",) if c in maf.columns])


def make_maf(vcf, sample, genome, msk_isoforms, hotspots, germline_filter, min_vaf, max_pop_af):
    maf = convert_vcf(vcf, sample, genome, msk_isoforms)
    if maf.empty:
        return maf
    if germline_filter:
        maf = maf[germline_keep(maf, variant_info(vcf), hotspots, min_vaf, max_pop_af)]
    return maf


def cnv_segments(svdb_vcf, sample, caller):
    """Segments called by one caller (CALLER in the svdb query VCF) in SEG format."""
    rows = []
    with open_text(svdb_vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            info = parse_info(cols[7])
            if info.get("CALLER") != caller:
                continue
            rows.append([sample, strip_chr(cols[0]), int(cols[1]), int(info["END"]), int(info["PROBES"]),
                         float(info["LOG_ODDS_RATIO"])])
    return pd.DataFrame(rows, columns=SEG_COLUMNS)


def fusion_gene(name):
    """GENIE gene symbol from a fusion caller's gene field, or "" when the breakpoint is outside a gene."""
    name = str(name).strip()
    if name.startswith("Flanking_"):
        return ""
    gene = name.removeprefix("Compl_").split("&")[0].strip()
    if gene in ("", ".", "NA", "nan"):
        return ""
    return GENIE_SYMBOLS.get(gene, gene)


def fusion_calls(path):
    """(gene1, gene2, event, caller) per call in a filtered JuLI or FuSeq_WES report."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "fusion" in df.columns:
        pairs = [f.partition("--") for f in df["fusion"]]
        return [(fusion_gene(a), fusion_gene(b), "FUSION", "FuSeq_WES") for a, _, b in pairs]
    return [(fusion_gene(a), fusion_gene(b), e, "JuLI") for a, b, e in zip(df.GeneA, df.GeneB, df.Event)]


def sv_table(fusion_files, sample):
    rows, seen = [], set()
    for path in fusion_files:
        for a, b, event, caller in fusion_calls(path):
            pair = tuple(sorted({a, b} - {""}))
            if pair and pair not in seen:
                seen.add(pair)
                rows.append([sample, a, b, "SOMATIC", event, caller])
    return pd.DataFrame(rows, columns=SV_COLUMNS)


def infer_sex(germline_vcf, genome):
    """Sex and the VAF 0.2-0.8 and 0.05-0.95 counts of chrX SNPs outside the PARs."""
    par1_end, par2_start = PAR[genome]
    narrow, wide = 0, 0
    with open_text(germline_vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.split("\t", 10)
            if cols[0] not in ("chrX", "X") or not par1_end < int(cols[1]) < par2_start:
                continue
            fmt = dict(zip(cols[8].split(":"), cols[9].strip().split(":")))
            try:
                af = float(fmt.get("AF", "nan"))
            except ValueError:
                continue
            narrow += NARROW_AF[0] < af < NARROW_AF[1]
            wide += WIDE_AF[0] < af < WIDE_AF[1]
    for count in (wide, narrow):
        if count >= FEMALE_MIN_HET:
            return "Female", narrow, wide
        if count <= MALE_MAX_HET:
            return "Male", narrow, wide
    return "Unknown", narrow, wide


def main(snakemake):
    i, o, p = snakemake.input, snakemake.output, snakemake.params
    hotspots = load_hotspots(i.hotspots, i.chr_translation)
    maf = make_maf(i.vcf, p.sample, p.genome, i.msk_isoforms, hotspots,
                   p.germline_filter, p.min_vaf, p.max_pop_af)
    maf.to_csv(o.maf, sep="\t", index=False)
    cnv_segments(i.svdb_vcf, p.sample, p.cnv_caller).to_csv(o.seg, sep="\t", index=False)
    fusions = getattr(i, "fusions", [])
    fusions = [fusions] if isinstance(fusions, str) else list(fusions)
    sv_table(fusions, p.sample).to_csv(o.sv, sep="\t", index=False)
    sex, narrow, wide = infer_sex(i.germline_vcf, p.genome)
    pd.DataFrame([{"sample": p.sample, "sex": sex, "chrX_het_snps": narrow, "chrX_het_snps_wide": wide}]).to_csv(
        o.sex, sep="\t", index=False)


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
