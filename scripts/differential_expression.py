### Differential Gene Expression ###
# Finds differentially expressed genes with PyDESeq2
# Heatmap includes top DE genes

# To run on its own: python differential_expression.py --data data.tsv --metadata metadata.tsv \ --treatment experimental --control control
# Output: <outdir>/de_results.tsv (which gets read by volcano.py, boxplot.py and gsea.py) and <outdir>/heatmap.png

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

import utils

def run(args):
    # read in input files
    data = pd.read_csv(args.data, sep="\t")
    metadata = pd.read_csv(args.metadata, sep="\t")

    counts = data.groupby(args.gene_column).sum(numeric_only=True)

    treatment_or_control = metadata[args.condition_column].isin([args.treatment, args.control])
    metadata = metadata[treatment_or_control]

    samples = list(metadata[args.sample_column])

    for sample in samples:
        if sample not in counts.columns:
            print("ERROR: this sample is in metadata.tsv but not in data.tsv:", sample)
            raise SystemExit()

    counts = counts[samples]

    # Salmon counts can have decimals, but DESeq2 only works with whole numbers
    counts = counts.round()
    counts = counts.astype(int)

    # Remove genes with very few reads (paper removed genes with 5 reads or fewer (added up over all samples))
    total_reads_per_gene = counts.sum(axis=1)
    genes_to_keep = total_reads_per_gene > args.min_reads
    genes_before = len(counts)
    counts = counts[genes_to_keep]
    print("Kept", len(counts), "of", genes_before, "genes with more than", args.min_reads, "reads")

    # Run DESeq2
    print("Running DESeq2 (this can take a minute)...")
    sample_info = pd.DataFrame({"condition": groups}, index=samples)
    dds = DeseqDataSet(counts=counts.T, metadata=sample_info, design="~condition")
    dds.deseq2()

    # Compare treatment vs control
    stats = DeseqStats(dds, contrast=["condition", args.treatment, args.control], alpha=args.fdr)
    stats.summary()

    # Results table
    results = stats.results_df
    results.index.name = "gene"
    results = results.reset_index()   # turns the gene names into a normal column
    results = results.rename(columns={"log2FoldChange": "logFC"})   # log2 fold change (treatment vs control)
    results = results.rename(columns={"pvalue": "PValue"})          # p-value
    results = results.rename(columns={"padj": "FDR"})               # adjusted p-value (Benjamini-Hochberg)

    # Label each gene as "up", "down" or "not DE"
    results["direction"] = "not DE"

    significant = results["FDR"] < args.fdr
    big_enough_change = results["logFC"].abs() >= args.logfc
    higher_in_treatment = results["logFC"] > 0
    lower_in_treatment = results["logFC"] < 0

    results.loc[significant & big_enough_change & higher_in_treatment, "direction"] = "up"
    results.loc[significant & big_enough_change & lower_in_treatment, "direction"] = "down"

    # sort so the most significant genes are at the top
    results = results.sort_values("FDR")

    # Save results
    results.to_csv(args.de_results, sep="\t", index=False)

    number_up = (results["direction"] == "up").sum()
    number_down = (results["direction"] == "down").sum()
    print("DE genes at FDR <", args.fdr, ":", number_up + number_down)
    print("   up:", number_up)
    print("   down:", number_down)
    print("Saved", args.de_results)

    # Make heatmap
    make_heatmap(args, counts, metadata, results)


def make_heatmap(args, counts, metadata, results):
    # pick the top DE genes (results are already sorted by FDR)
    de_genes = results[results["direction"] != "not DE"]
    top_genes = de_genes["gene"].head(args.heatmap_genes)

    # a heat map needs at least 2 genes
    if len(top_genes) < 2:
        print("Fewer than 2 DE genes, so no heat map was made")
        return

    # convert counts to log2(CPM + 1)
    library_sizes = counts.sum(axis=0)
    cpm = counts / library_sizes * 1000000
    log_cpm = np.log2(cpm + 1)
    log_cpm = log_cpm.loc[top_genes]

    # z-score each gene
    row_means = log_cpm.mean(axis=1)
    row_sds = log_cpm.std(axis=1)
    z_scores = log_cpm.sub(row_means, axis=0)
    z_scores = z_scores.div(row_sds, axis=0)

    # for the colored bar above the heat map that shows each sample's group
    metadata_by_sample = metadata.set_index(args.sample_column)
    sample_groups = metadata_by_sample.loc[z_scores.columns, args.condition_column]
    group_colors = {args.control: "steelblue", args.treatment: "firebrick"}
    column_colors = sample_groups.map(group_colors)

    # to draw the heat map
    height = max(6, 0.18 * len(top_genes) + 3)   # taller figure when there are more genes
    grid = sns.clustermap(z_scores,
                          cmap="RdBu_r",
                          center=0,
                          col_colors=column_colors,
                          figsize=(8, height),
                          yticklabels=True,
                          cbar_kws={"label": "z-score of log2(CPM + 1)"})

    title = "Top " + str(len(top_genes)) + " DE genes: " + args.treatment + " (red) vs " + args.control + " (blue)"
    grid.fig.suptitle(title, y=1.02)

    # to save the heat map
    output_file = os.path.join(args.outdir, "heatmap.png")
    grid.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close("all")
    print("Saved heat map to", output_file)


if __name__ == "__main__":
    args = utils.get_args()
    run(args)
