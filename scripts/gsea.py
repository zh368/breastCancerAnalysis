### GSEA ###
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import gseapy

import utils

def run(args):
    if args.gene_sets is None:
        print("No --gene-sets file given, so GSEA was skipped")
        return

    results = pd.read_csv(args.de_results, sep="\t")
    results = results.dropna(subset=["PValue"])

    results["rank"] = np.sign(results["logFC"]) * -np.log10(results["PValue"] + np.finfo(float).tiny)
    ranked_genes = results.set_index("gene")["rank"].sort_values(ascending=False)


    gsea = gseapy.prerank(rnk=ranked_genes, gene_sets=args.gene_sets,
                          permutation_num=args.permutations, seed=args.seed,
                          outdir=os.path.join(args.outdir, "gsea"))

    table = gsea.res2d.copy()
    table["NES"] = table["NES"].astype(float)
    table["FDR q-val"] = table["FDR q-val"].astype(float)
    table = table.sort_values("NES", ascending=False)
    table.to_csv(os.path.join(args.outdir, "gsea_results.tsv"), sep="\t", index=False)


    top = table.reindex(table["NES"].abs().sort_values(ascending=False).index).head(args.gsea_top)
    top = top.sort_values("NES")
    colors = ["firebrick" if nes > 0 else "steelblue" for nes in top["NES"]]

    plt.figure(figsize=(8, 0.35 * len(top) + 1.5))
    plt.barh(top["Term"], top["NES"], color=colors)
    plt.axvline(0, color="black", linewidth=0.8)
    plt.xlabel(f"NES (red = higher in {args.treatment}, blue = higher in {args.control})")
    plt.title("Pre-ranked GSEA")
    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "gsea.png"), dpi=300)
    plt.close()
    print(f"Saved GSEA results to {args.outdir}; "
          f"{(table['FDR q-val'] < args.fdr).sum()} gene sets with FDR < {args.fdr}")


if __name__ == "__main__":
    run(utils.get_args())
