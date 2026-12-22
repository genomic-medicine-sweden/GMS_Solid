# Fusion calling in DNA
See the [fusions hydra-genetics module](https://hydra-genetics-fusions.readthedocs.io/en/latest/) documentation for more details on the softwares for fusion calling. Default hydra-genetics settings/resources are used if no configuration is specified.

<br />
![dag plot](images/fusions.png){: style="height:25%;width:25%"}

## Pipeline output files:

* `results/dna/{sample}_{type}/fusion/{sample}_{type}.gene_fuse_report.tsv` (with UMI option only)
* `results/dna/{sample}_{type}/fusion/{sample}_{type}.fuseq_wes.report.csv`

## Fusions calling using GeneFuse
DNA fusion calling is performed by **[GeneFuse](https://github.com/OpenGene/GeneFuse)** v0.6.1 on fastq-files. It uses a gene transcript target file to limit the number of targets to analyze.

### Configuration

**References**

* [Fasta reference](references.md#genefuse_fasta) genome
* [Gene transcript](references.md#genefuse_transcripts) file with genomic positions for all exons include in the analysis  

<br />
**Cluster resources**

| **Options** | **Value** |
|-------------|-|
| mem_mb | 36864 |
| mem_per_cpu | 6144 |
| threads | 6 |
| time | "8:00:00" |

## GeneFuse Filtering and report
The output from GeneFuse is filtered and then reported into a fusion report using the in-house script [report_gene_fuse.py](https://github.com/genomic-medicine-sweden/Twist_Solid/blob/develop/workflow/scripts/report_gene_fuse.py) ([rule and config](softwares.md#report_gene_fuse)). The following filter criteria is used:

* Fusions must have at least 6 unique supporting reads.
* Very noisy fusion pairs found in almost all samples (defined in [`filter_fusions_20230214.csv`](references.md#genefuse_filter_fusions)) are removed:
    - NPM1::ALK
    - CLTC::NTRK3
    - MSH2_ALK
    - MSH2_HIP1
* Noisy fusion pairs found in some samples (defined in [`filter_fusions_20230214.csv`](references.md#genefuse_filter_fusions)) are filtered individually on the number of uniquely supporting reads:
    - LMNA::EZR 9
    - ABL1::STRN 7
    - EZR::ALK 8
    - RSPO2::BRAF 8
    - LMNA::HIP1 12
    - NPM1::BICC1 11
    - RSPO2::ERG 13

### Result file

* `results/dna/{sample}_{type}/fusion/{sample}_{type}.gene_fuse_report.tsv`

<br />

## Fusions calling using FuSeq_WES
DNA fusion calling is performed by **[FuSeq_WES](https://github.com/nghiavtr/FuSeq_WES)** v1.0.1 on bam-files. It uses a gene transcript target file to limit the number of targets to analyze.

### Configuration
**References**

* [Transcript json](references.md#fuseq_wes_json)
* [Transcript sqlite](references.md#fuseq_wes_sqlite)
* [Fusion database](references.md#fuseq_wes_fusion_db)
* [Paralog database](references.md#fuseq_wes_paralog_db)

<br />

**Software settings**

| **Options** | **Value** | **Description** |
|-------------|-|-|
| params | [`cnv_amplfication_genes.tsv`](references.md#call_small_cnv_amplifications) | Genes and surrounding regions to call small CNVs in |

**Cluster resources**

| **Options** | **Value** |
|-------------|-|
| mem_mb | 12288 |
| mem_per_cpu | 6144 |
| threads | 2 |
| time | "24:00:00" |

## FuSeq_WES Filtering and report
The output from FuSeq_WES is filtered and then reported into a fusion report using the in-house script [filter_report_fuseq_wes.py](https://github.com/genomic-medicine-sweden/Twist_Solid/blob/develop/workflow/scripts/filter_report_fuseq_wes.py) ([rule and config](softwares.md#report_fuseq_wes)). The following filter criteria is used:

### Configuration
**Software settings**

| **Options** | **Value** | **Description** |
|-------------|-|-|
| filter_on_fusiondb | True | Only keep fusions found in the fusion database |
| gene_white_list | [`fuseq_wes_gene_white_list_261222.txt`](references.md#fuseq_wes_white_list) | Only keep fusions with at least one gene in the gene white list |
| gene_fusion_black_list | [`false_positive_fusion_pairs.txt`](references.md#gene_fusion_black_list) | Remove fusions pairs in fusion pair gene black list |
| gtf | [`hg19.refGene.gtf`](references.md#filter_report_fuseq_wes) | Transcript annotation |
| min_support | 30 | Minimal total number of supporting reads |
| transcript_black_list | [`fuseq_wes_transcript_black_list.txt`](references.md#fuseq_wes_transcript_black_list) | Transcripts that should not be used in annotation |

### Result files

* `results/dna/{sample}_{type}/fusion/{sample}_{type}.fuseq_wes.report.csv`
* `results/dna/{sample}_{type}/additional_files/fusion/{sample}_{type}.fuseq_wes.unfiltered.results.csv` (unfiltered, only for analyskod GMS560 or no analyskod)


## Fusions calling using JuLI
Fusion calling in DNA is also performed by **[JuLI](https://github.com/sgilab/JuLI)**, on the deduplicated bam file. The process involves:
1.  **Calling**: Call fusions in DNA data, restricted to the regions in a target bed (see below).
2.  **Annotation**: Annotate fusions called by JuLI with genes, frame and the COSMIC fusion export (`juli_annotate: cosmic`). A fusion only gets a COSMIC annotation if both genes are found together in the same COSMIC fusion.
3.  **Filtering**: Filter fusions using the in-house script `filter_juli.py`, which by default only keeps fusions with a COSMIC annotation.

### Target bed
JuLI only looks for breakpoints in the regions of `juli_call: target_bed`, and both breakpoints of a fusion must be inside these regions to be called. Without a target bed JuLI runs genome-wide.

By default the data configs use a negative target bed (`juli_negative_bed_*.bed`, one per genome and design) that covers all genes (+-1 kb), minus the on-target regions of genes that are not fusion drivers. Driver genes (genes in the COSMIC fusion export plus 57 core genes) are kept whole with 10 kb padding, so a driver gene can still be called with any partner gene. JuLI only reports breakpoints inside genes, and most candidate breakpoints are in on-target regions of non-driver genes, so this makes JuLI about 2.5-3 times faster. The unfiltered result file then only contains fusions within the bed regions. The bed files are built with `juli/build_juli_negative_bed.py` in [Twist_Solid_pipeline_files](https://github.com/genomic-medicine-sweden/Twist_Solid_pipeline_files/tree/main/juli).

JuLI can instead be restricted to the genes in the COSMIC fusion export by setting `juli_call: target_bed` to `fusions/juli_target_bed/juli_target_bed.bed`. The bed file is then created by the rule `juli_target_bed` from all genes in the COSMIC fusion export (from `juli_annotate: cosmic`) with 10 kb padding, using the refGene file of `juli_call`. Both breakpoints of a fusion must be inside the bed regions to be called, but since the filtering requires both genes to be found together in the COSMIC fusion export, no reported fusions are lost. This makes JuLI considerably faster, but the unfiltered result file then only contains fusions within the bed regions.

### Configuration
**Software settings**

| **Options** | **Value** | **Description** |
|-------------|-|-|
| cosmic_filter | true | Only keep fusions with a COSMIC annotation |
| discordant_limit | 0 | Minimal number of discordant read pairs |
| split_reads_limit | 0 | Minimal number of split reads |
| total_support_limit | 0 | Minimal total number of supporting reads |

### Result files

* `results/dna/{sample}_{type}/fusion/{sample}_{type}.juli.filtered.fusions.txt`
* `results/dna/{sample}_{type}/additional_files/fusion/{sample}_{type}.juli.fusions.txt` (unfiltered, only for analyskod GMS560 or no analyskod)

The filtered JuLI and FuSeq_WES results are created for all DNA samples and are shown in both the GMS560 and the prio report.

<br />
