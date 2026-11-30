### Box Plot ###
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import utils

def run(args):
    data = pd.read_csv(args.data, sep="\t")
    metadata = pd.read_csv(args.metadata, sep="\t")

    counts = data.groupby(args.gene_column).sum(numeric_only=True)
    metadata = metadata[metadata[args.condition_column].isin([args.treatment, args.control])]
    samples = list(metadata[args.sample_column])
    counts = counts[samples]

    # log2(CPM + 1): corrects for sequencing depth and makes the scale easier to read
    cpm = counts / counts.sum(axis=0) * 1e6
    log_cpm = np.log2(cpm + 1)

    # choosing which genes to plot
    if args.genes:
        genes = [g for g in args.genes if g in log_cpm.index]
        not_found = [g for g in args.genes if g not in log_cpm.index]
        if not_found:
            print(f"Not found in data.tsv, skipped: {not_found}")
    else:
        # top DE genes (de_results.tsv is already sorted by FDR)
        results = pd.read_csv(args.de_results, sep="\t")
        de_genes = results[results["direction"] != "not DE"]
        genes = list(de_genes["gene"].head(args.boxplot_top))

    if not genes:
        print("No genes to plot")
        return


    plot_data = log_cpm.loc[genes].T
    plot_data["condition"] = metadata.set_index(args.sample_column).loc[plot_data.index, args.condition_column]
    plot_data = plot_data.melt(id_vars="condition", var_name="gene", value_name="log2_CPM")

    # one box per group, plus a dot for every replicate
    order = [args.control, args.treatment]
    grid = sns.catplot(data=plot_data, x="condition", y="log2_CPM", col="gene", kind="box",
                       order=order, col_wrap=min(len(genes), 4), sharey=False,
                       height=3, aspect=0.8, showfliers=False)
    grid.map_dataframe(sns.stripplot, x="condition", y="log2_CPM", order=order, color="black")
    grid.set_titles("{col_name}")
    grid.set_axis_labels("", "log2(CPM + 1)")
    grid.savefig(os.path.join(args.outdir, "boxplot.png"), dpi=300)
    plt.close("all")
    print(f"Saved box plot for {', '.join(genes)} to {args.outdir}")


if __name__ == "__main__":
    run(utils.get_args())
