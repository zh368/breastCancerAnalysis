# RNA-seq Downstream Analysis Scripts

PCA, differential expression, volcano plot, box plot and GSEA for **nf-core/rnaseq (STAR + Salmon)** output — replicating Liu et al. 2014.

## 1. Overview

This folder contains seven Python scripts that take the gene count table produced by the **nf-core/rnaseq** pipeline (STAR + Salmon route) and run the downstream analysis:

| Script | What it does | Main output |
| --- | --- | --- |
| `utils.py` | Holds every command-line argument (input files, group labels, cutoffs). Not run on its own. | — |
| `differential_expression.py` | Finds differentially expressed (DE) genes with DESeq2 and draws a heat map of the top DE genes. | `de_results.tsv`, `heatmap.png` |
| `pca.py` | Principal component analysis of the samples. | `pca.png`, `pca_coordinates.tsv` |
| `volcano.py` | Volcano plot of the DE results. | `volcano.png` |
| `boxplot.py` | Box plots of individual genes, one dot per replicate. | `boxplot.png` |
| `gsea.py` | Pre-ranked gene set enrichment analysis (MSigDB Hallmark). | `gsea.png`, `gsea_results.tsv` |
| `main.py` | Runs all five analysis scripts in order with one command. | Everything above |

The default settings follow the paper being replicated:

> Liu Y, Zhou J, White KP. **RNA-seq differential expression studies: more sequence or more replication?** *Bioinformatics* 2014; 30(3): 301–304.
>
> DOI: [10.1093/bioinformatics/btt688](https://doi.org/10.1093/bioinformatics/btt688)
>
> GEO: [GSE51403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51403)

In that study, MCF-7 breast cancer cells were treated for 24 h with 10 nM 17β-estradiol (E2) or a control treatment, and seven biological replicates of each were sequenced (50-bp single-end reads). Section 7 lists which script defaults come from the paper.

Nothing about the data is hard-coded in the scripts: file names, sample names, group names and cutoffs are all given on the command line through `utils.py`.

---

## 2. Background: nf-core/rnaseq, STAR + Salmon route

### 2.1 What the pipeline does

[nf-core/rnaseq](https://nf-co.re/rnaseq) is a community-maintained Nextflow pipeline that turns raw RNA-seq reads (FASTQ files) into gene expression tables, with quality control at every step. Each tool runs inside its own container (Singularity on Expanse), so the software versions are fixed and the run can be reproduced.

With `--aligner star_salmon` (the default route), the pipeline runs these main steps:

1. **Pre-processing.** Multiple sequencing runs of the same sample are merged. FastQC checks raw read quality, and Trim Galore! removes adapters and low-quality bases.

2. **Alignment with STAR.** Reads are aligned to the reference genome. STAR is splice-aware: it can split a read across an intron, which RNA-seq needs because mature mRNA has its introns removed.

3. **Quantification with Salmon.** Salmon takes STAR's alignments to the transcriptome and estimates how many reads came from each transcript. It handles reads that could come from more than one transcript of the same gene. Transcript estimates are then summed to the gene level.

4. **Post-processing and QC.** SAMtools sorts and indexes the alignments, Picard marks duplicate reads, and RSeQC, Qualimap, dupRadar, Preseq and featureCounts check the libraries. MultiQC gathers every QC result into one HTML report.

### 2.2 Inputs

| Input | Description |
| --- | --- |
| `samplesheet.csv` | One row per sequencing run, with columns `sample`, `fastq_1`, `fastq_2`, `strandedness`. Leave `fastq_2` empty for single-end reads. |
| FASTQ files | The raw reads (`.fastq`), downloaded from SRA. |
| Reference genome | For human data, GRCh38. |

### 2.3 Outputs

The pipeline writes many folders into its `--outdir`. The ones that matter here:

```text
results/
├── star_salmon/
│   ├── salmon.merged.gene_counts.tsv
│   ├── salmon.merged.gene_tpm.tsv
│   ├── salmon.merged.transcript_counts.tsv
│   ├── <sample>.markdup.sorted.bam
│   └── <sample>/quant.sf
├── multiqc/star_salmon/multiqc_report.html
├── fastqc/
├── trimgalore/
└── pipeline_info/
```

| Output | Description |
| --- | --- |
| `salmon.merged.gene_counts.tsv` | Raw gene counts (used as `data.tsv`). |
| `salmon.merged.gene_tpm.tsv` | Gene TPM values. |
| `salmon.merged.transcript_counts.tsv` | Transcript-level counts. |
| `<sample>.markdup.sorted.bam` | Aligned reads for each sample. |
| `<sample>/quant.sf` | Salmon output for each sample. |
| `multiqc_report.html` | One QC report for every sample. |
| `fastqc/`, `trimgalore/` | Read QC and trimming reports. |
| `pipeline_info/` | Software versions, run report and timeline. |

`salmon.merged.gene_counts.tsv` holds the raw read counts: one row per gene and one column per sample. It has two label columns, `gene_id` (Ensembl ID) and `gene_name` (gene symbol), followed by one column per sample, named as in the samplesheet. This file is the `data.tsv` for the Python scripts.

Salmon counts can contain decimals, because a read shared between genes is split between them. `differential_expression.py` rounds them to whole numbers, because DESeq2 needs integer counts.

---

## 3. Where the data comes from: running the pipeline on Expanse

The counts were produced by running nf-core/rnaseq on SDSC's Expanse cluster under the `gtw111` allocation. Run the pipeline itself on the cluster; the Python scripts in this folder run afterwards on a laptop (in PyCharm).

### Workflow

1. **Software setup (once).** Install Nextflow in a conda environment on the Lustre project storage and use Expanse's `singularitypro` module for containers. Set `NXF_SINGULARITY_CACHEDIR` to a project folder so containers are downloaded only once. Run the small built-in test profile (`-profile test,singularity`) first to confirm everything works.

2. **Download the reads.** Use the SRA Toolkit (`prefetch` and `fasterq-dump`) to download the runs listed in `metadata.tsv`, then gzip the FASTQ files. Keep the SRA cache on Lustre, not in the home folder.

3. **Write the samplesheet.** One row per run, pointing to its FASTQ file. The sample names in the samplesheet become the column names in `salmon.merged.gene_counts.tsv`, so they must match the `sample` column of `metadata.tsv`.

4. **Configure Slurm.** An `expanse.config` file tells Nextflow to submit each pipeline step as its own Slurm job (`executor = 'slurm'`, `queue = 'shared'`, the `-A gtw111` account) and where the Singularity cache is.

5. **Submit the run.** A small `sbatch` script loads the modules, activates the conda environment and starts `nextflow run nf-core/rnaseq` with `-profile singularity`, `--aligner star_salmon`, the genome and GTF, and `-resume`. That job is only the Nextflow "head": it submits and watches the per-step jobs. Track them with:

   ```bash
   squeue -u $USER
   ```

   If the run stops, resubmit with `-resume` to skip steps that already finished.

6. **Collect the output.** When the run finishes, copy `results/star_salmon/salmon.merged.gene_counts.tsv` to your computer, rename it `data.tsv` (optional), and run the Python scripts.

### Pipeline configuration

| Parameter | Setting |
| --- | --- |
| Pipeline | nf-core/rnaseq |
| Version | 3.26.0 |
| Reference genome | GRCh38 |
| Gene annotation | GENCODE v40 |
| Aligner | STAR |
| Quantification | Salmon |
| Container platform | Singularity |
| Computing environment | SDSC Expanse |

Version 3.26.0 was chosen over older releases because a container registry used by the 2021-era versions now has an expired security certificate.

### Reads used in this project

The 10 SRA runs in `metadata.tsv` (5 E2-treated, labelled `experimental`; 5 control-treated, labelled `control`) come from the paper's GEO [GSE51403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51403).

---

## 4. Required files

Every run of the scripts needs these inputs.

### 4.1 `data.tsv`: gene counts (required, `--data`)

The nf-core file `star_salmon/salmon.merged.gene_counts.tsv`, used as-is. It is tab-separated, with one row per gene:

```tsv
gene_id	gene_name	SRR1012918	SRR1012920	...
ENSG00000000003.15	TSPAN6	512.000	498.214	...
ENSG00000000005.6	TNMD	0.000	1.000	...
```

### 4.2 `metadata.tsv`: sample conditions (required, `--metadata`)

A tab-separated file with one row per sample, giving its condition:

```tsv
sample	condition
SRR1012918	experimental
SRR1012920	experimental
SRR1012922	experimental
SRR1012924	experimental
SRR1012927	experimental
SRR1012936	control
SRR1012939	control
SRR1012942	control
SRR1012945	control
SRR1012948	control
```

The sample names must match the column names in `data.tsv` exactly. 

### 4.3 Group labels (required, `--treatment` and `--control`)

These tell the scripts which condition is which. They must be words that appear in the condition column, e.g.:

```bash
--treatment experimental --control control
```

Fold changes are calculated as treatment / control, so a positive log2 fold change means a gene is higher in the treatment group.

### 4.4 Gene set file (optional, `--gene-sets`, needed only for GSEA)

A GMT file of gene sets. For human data, use the MSigDB Hallmark collection:

```text
h.all.v2024.1.Hs.symbols.gmt
```

This is a free download from [MSigDB](https://www.gsea-msigdb.org/) after registering.

If it is not given, `gsea.py` is skipped.

---

## 5. Installation and running

### 5.1 Install

Python 3.10 or newer is recommended. In a terminal (or PyCharm's Terminal tab), from this folder:

```bash
pip install -r requirements.txt
```

This installs:

- pandas
- numpy
- matplotlib
- seaborn
- scikit-learn
- pydeseq2
- gseapy

### 5.2 Run everything

```bash
python main.py --data data.tsv --metadata metadata.tsv \
    --treatment experimental --control control \
    --gene-sets h.all.v2024.1.Hs.symbols.gmt --outdir results
```

To run only some steps, add `--steps`, e.g.:

```bash
python main.py --data data.tsv --metadata metadata.tsv \
    --treatment experimental --control control \
    --outdir results \
    --steps differential_expression volcano
```

`differential_expression` must run before `volcano`, `boxplot` and `gsea`, because those read the `de_results.tsv` it writes.

Each script can also be run on its own with the same arguments, e.g. `python volcano.py ...`.

To list every option with its default, run:

```bash
python main.py --help
```

### 5.3 Outputs

| File | Made by | Contents |
| --- | --- | --- |
| `de_results.tsv` | `differential_expression.py` | One row per gene: `gene`, `baseMean`, `logFC`, `lfcSE`, `stat`, `PValue`, `FDR`, `direction` (up/down/not DE), sorted by FDR. |
| `heatmap.png` | `differential_expression.py` | Top DE genes, z-scored log2(CPM + 1), with genes and samples clustered. |
| `pca.png`, `pca_coordinates.tsv` | `pca.py` | PC1 vs PC2 of the most variable genes, colored by condition. |
| `volcano.png` | `volcano.py` | log2 fold change vs -log10(FDR), with the top genes labelled. |
| `boxplot.png` | `boxplot.py` | log2(CPM + 1) per group for selected genes, one dot per replicate. |
| `gsea.png`, `gsea_results.tsv`, `gsea/` | `gsea.py` | Normalized enrichment scores (NES) and FDRs for each gene set, plus gseapy's enrichment plots. |

---

## 6. How each analysis works

### 6.1 Differential expression (`differential_expression.py`)

Counts are rounded to whole numbers, and genes with 5 or fewer reads are removed.

DESeq2 then:

1. Normalizes for sequencing depth (median-of-ratios size factors).
2. Estimates a dispersion (replicate-to-replicate variability) for each gene under a negative binomial model.
3. Tests treatment against control with a Wald test.
4. Adjusts p-values for multiple testing with Benjamini–Hochberg.

A gene is called DE when:

- FDR < 0.05
- Absolute log2 fold change is at least `--logfc`, which is 0 by default.

DESeq2 leaves the FDR blank for genes it sets aside, such as count outliers; those are treated as not DE.

The heat map shows the top DE genes as log2(CPM + 1), z-scored per gene, so the colors show how each gene differs between samples rather than how highly it is expressed.

### 6.2 PCA (`pca.py`)

Counts are converted to log2(CPM + 1), and the 500 most variable genes are reduced to two principal components.

Samples from the same condition should cluster together. A sample far from its group may be an outlier.

### 6.3 Volcano plot (`volcano.py`)

Every tested gene is plotted by effect size (log2 fold change) against significance (-log10 FDR), colored by its DE call, with the FDR cutoff as a dashed line.

- **X-axis:** log2 fold change.
- **Y-axis:** -log10(FDR).
- **Color:** Differential expression classification.
- **Dashed line:** FDR cutoff.

### 6.4 Box plots (`boxplot.py`)

For the genes given with `--genes` (or the top DE genes), log2(CPM + 1) is shown for each group with every replicate as a dot.

This lets you check that a result is consistent across replicates.

### 6.5 GSEA (`gsea.py`)

All tested genes are ranked by:

```text
sign(log2FC) × -log10(p-value)
```

Genes are ranked from most up to most down, and gseapy's pre-ranked GSEA tests whether each Hallmark gene set sits mostly at the top or the bottom of that list.

A positive normalized enrichment score (NES) means the set is higher in the treatment group.

For E2-treated MCF-7 cells, the estrogen-response sets are expected near the top.

---

## 7. Default parameters and where they come from

All defaults are set in `utils.py` and can be changed on the command line.

### 7.1 Differential expression parameters

| Argument | Default | Source | Notes |
| --- | --- | --- | --- |
| `--min-reads` | `5` | Paper | Genes with ≤5 reads are removed before testing. |
| `--fdr` | `0.05` | Paper | DE genes were called at FDR 0.05. The paper's stricter "gold standard" list used FDR 0.001 (7 replicates, 30 M reads); use `--fdr 0.001` to mirror it. |
| `--logfc` | `0` | Paper | The paper used no fold-change cutoff, only the FDR. |
| Normalization | DESeq2 median-of-ratios | Differs from paper | The paper used upper-quartile normalization in edgeR. |
| Dispersion | DESeq2 per-gene | Close to paper | The paper estimated tag-wise (per-gene) negative binomial dispersions in edgeR 2.6.9. |
| Statistical test | DESeq2 Wald test, BH FDR | Differs from paper | The paper used edgeR's `exactTest`. Both are negative binomial tests and give similar gene lists. |
| `--treatment` / `--control` | None (required) | Paper design | E2 (10 nM, 24 h) vs control treatment, labelled `experimental` and `control` in `metadata.tsv`. |

### 7.2 Visualization parameters

| Argument | Default | Source | Notes |
| --- | --- | --- | --- |
| `--pca-genes` | `500` | This project | Same as the default of DESeq2's `plotPCA`. The paper had no PCA. |
| `--heatmap-genes` | `50` | This project | The paper had no heat map. |
| `--label-genes` | `10` | This project | Number of genes labelled on the volcano plot. |
| `--boxplot-top` | `6` | This project | Genes plotted when `--genes` is not given. |

### 7.3 GSEA parameters

| Argument | Default | Source |
| --- | --- | --- |
| `--gene-sets` | — | This project |
| `--permutations` | `1000` | This project |
| `--seed` | `42` | This project |
| `--gsea-top` | `20` | This project |

**The paper did not run GSEA.** It is added here to interpret the DE genes at the pathway level. 1000 permutations is the standard GSEA default.

---

## 8. Troubleshooting

| Problem | Fix |
| --- | --- |
| `the following arguments are required: ...` | Add the missing arguments; in PyCharm, check the Parameters field. |
| `These samples are in metadata.tsv but not in data.tsv` | Sample names in `metadata.tsv` must match the `data.tsv` column headers exactly, i.e. the sample names used in the nf-core samplesheet. |
| `KeyError: 'gene_name'` (or the sample/condition column) | Your file uses different column names; set `--gene-column`, `--sample-column` or `--condition-column`. |
| `FileNotFoundError: results/de_results.tsv` | Run the `differential_expression` step first, with the same `--outdir`. |
| GSEA finds almost no gene sets | Check that the GMT file matches the species and identifier type (human gene symbols for `h.all...Hs.symbols.gmt`). |
| Plots don't appear on screen | That is expected: every plot is saved as a `.png` in `--outdir`. |

---

## 9. References

- Liu Y, Zhou J, White KP. RNA-seq differential expression studies: more sequence or more replication? *Bioinformatics* 2014; 30(3): 301–304. [DOI](https://doi.org/10.1093/bioinformatics/btt688).

- Ewels PA, et al. The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol* 2020; 38: 276–278. Pipeline documentation: [nf-co.re/rnaseq](https://nf-co.re/rnaseq).

- Dobin A, et al. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics* 2013; 29: 15–21.

- Patro R, et al. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods* 2017; 14: 417–419.

- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014; 15: 550.

- Muzellec B, et al. PyDESeq2. *Bioinformatics* 2023; 39: btad547.

- Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis. *Bioinformatics* 2010; 26: 139–140.

- Subramanian A, et al. Gene set enrichment analysis. *PNAS* 2005; 102: 15545–15550.

- Fang Z, et al. GSEApy. *Bioinformatics* 2023; 39: btac757.

- Liberzon A, et al. The Molecular Signatures Database Hallmark gene set collection. *Cell Syst* 2015; 1: 417–425.
