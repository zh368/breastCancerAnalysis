### Volcano Plot ###
# Volcano plot using the differential gene expression results
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import utils


def run(args):
    results = pd.read_csv(args.de_results, sep="\t")
    results = results.dropna(subset=["FDR"])

    results["neg_log10_FDR"] = -np.log10(results["FDR"] + np.finfo(float).tiny)

    # colors each gene by its DE call from differential_expression.py
    colors = {"up": "firebrick", "down": "steelblue", "not DE": "lightgrey"}

    plt.figure(figsize=(8, 7))
    for direction, color in colors.items():
        genes = results[results["direction"] == direction]
        plt.scatter(genes["logFC"], genes["neg_log10_FDR"], s=6, color=color,
                    label=f"{direction} ({len(genes)})")

    # labels for the most significant genes so the key ones can be identified
    for _, gene in results.head(args.label_genes).iterrows():
        plt.annotate(gene["gene"], (gene["logFC"], gene["neg_log10_FDR"]), fontsize=7,
                     xytext=(3, 3), textcoords="offset points")

    # dashed lines show the cutoffs used to call DE genes
    plt.axhline(-np.log10(args.fdr), color="black", linestyle="--", linewidth=0.8)
    if args.logfc > 0:
        plt.axvline(args.logfc, color="black", linestyle="--", linewidth=0.8)
        plt.axvline(-args.logfc, color="black", linestyle="--", linewidth=0.8)

    plt.xlabel(f"log2 fold change ({args.treatment} / {args.control})")
    plt.ylabel("-log10(FDR)")
    plt.title(f"{args.treatment} vs {args.control} (FDR < {args.fdr})")
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "volcano.png"), dpi=300)
    plt.close()
    print(f"Saved volcano plot to {args.outdir}")


if __name__ == "__main__":
    run(utils.get_args())
