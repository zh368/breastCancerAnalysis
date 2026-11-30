### PCA ####
# To run on its own: python pca.py --data data.tsv --metadata metadata.tsv --treatment experimental --control control
# Output: <outdir>/pca.png and <outdir>/pca_coordinates.tsv

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

import utils

def run(args):
    # Read the input files
    data = pd.read_csv(args.data, sep="\t")
    metadata = pd.read_csv(args.metadata, sep="\t")

    # one row per gene name (add together gene IDs that share a name)
    counts = data.groupby(args.gene_column).sum(numeric_only=True)

    # keep only the samples in our two groups
    metadata = metadata[metadata[args.condition_column].isin([args.treatment, args.control])]
    samples = list(metadata[args.sample_column])
    counts = counts[samples]

    counts = counts[counts.sum(axis=1) > args.min_reads]

    # Transform the counts
    cpm = counts / counts.sum(axis=0) * 1e6
    log_cpm = np.log2(cpm + 1)

    top_genes = log_cpm.var(axis=1).sort_values(ascending=False).index[:args.pca_genes]
    pca_input = log_cpm.loc[top_genes].T  # PCA wants samples as rows and genes as columns

    # PCA
    pca = PCA(n_components=2)
    coordinates = pca.fit_transform(pca_input)
    percent_variance = pca.explained_variance_ratio_ * 100  # how much of the variation each PC explains

    table = pd.DataFrame(coordinates, index=pca_input.index, columns=["PC1", "PC2"])
    table["condition"] = metadata.set_index(args.sample_column).loc[table.index, args.condition_column]
    table.to_csv(os.path.join(args.outdir, "pca_coordinates.tsv"), sep="\t")

    plt.figure(figsize=(7, 6))
    for condition, rows in table.groupby("condition"):
        plt.scatter(rows["PC1"], rows["PC2"], s=70, label=condition, edgecolor="black")
    for sample, row in table.iterrows():
        plt.annotate(sample, (row["PC1"], row["PC2"]), fontsize=7,
                     xytext=(4, 4), textcoords="offset points")

    plt.xlabel(f"PC1 ({percent_variance[0]:.1f}% of variance)")
    plt.ylabel(f"PC2 ({percent_variance[1]:.1f}% of variance)")
    plt.title(f"PCA of the top {len(top_genes)} most variable genes")
    plt.legend(title=args.condition_column)
    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "pca.png"), dpi=300)
    plt.close()
    print(f"Saved PCA plot to {args.outdir}")


if __name__ == "__main__":
    run(utils.get_args())
