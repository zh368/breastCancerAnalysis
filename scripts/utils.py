# Utils.py
import argparse
import os

def get_args():
    parser = argparse.ArgumentParser(
        description="Downstream analysis of nf-core/rnaseq (STAR + Salmon) gene counts")

    # Input files (required)
    parser.add_argument("--data", required=True,
                        help="data.tsv: the gene count table from nf-core/rnaseq")
    parser.add_argument("--metadata", required=True,
                        help="metadata.tsv: which condition each sample belongs to")


    # Group labels (required): which condition is which
    parser.add_argument("--treatment", required=True,
                        help="Condition label of the treated / disease group")
    parser.add_argument("--control", required=True,
                        help="Condition label of the control group")

    # Output directory
    parser.add_argument("--outdir", default="results", help="Folder where all results are saved")

    # Differential expression settings (defaults follow the paper)
    parser.add_argument("--min-reads", type=int, default=5,
                        help="Genes with this many reads or fewer (summed over samples) are removed (paper: <=5)")
    parser.add_argument("--fdr", type=float, default=0.05,
                        help="False discovery rate cutoff for calling a gene DE (paper: 0.05)")
    parser.add_argument("--logfc", type=float, default=0.0,
                        help="Minimum |log2 fold change| for calling a gene DE (paper: no cutoff)")
    parser.add_argument("--de-results", default=None,
                        help="DE results table to read (default: <outdir>/de_results.tsv, "
                             "written by differential_expression.py)")

    # Heat map (made by differential_expression.py)
    parser.add_argument("--heatmap-genes", type=int, default=50,
                        help="Number of top DE genes shown in the heat map")
    # PCA
    parser.add_argument("--pca-genes", type=int, default=500,
                        help="Number of most variable genes used for the PCA")
    # Volcano plot
    parser.add_argument("--label-genes", type=int, default=10,
                        help="Number of most significant genes to label on the volcano plot")
    # Box plot
    parser.add_argument("--genes", nargs="*", default=[],
                        help="Genes for the box plot, e.g. --genes GREB1 PGR TFF1")
    parser.add_argument("--boxplot-top", type=int, default=6,
                        help="If --genes is not given, plot this many of the top DE genes")

    # GSEA settings
    parser.add_argument("--gene-sets", default=None,
                        help="Gene set file in GMT format, e.g. h.all.v2024.1.Hs.symbols.gmt (MSigDB Hallmark)")
    parser.add_argument("--permutations", type=int, default=1000,
                        help="Number of GSEA permutations")
    parser.add_argument("--seed", type=int, default=42,
                        help="Random seed, so GSEA gives the same result every run")
    parser.add_argument("--gsea-top", type=int, default=20,
                        help="Number of gene sets shown in the GSEA bar plot")

    # main.py only: which scripts to run
    parser.add_argument("--steps", nargs="+",
                        default=["differential_expression", "pca", "volcano", "boxplot", "gsea"],
                        choices=["differential_expression", "pca", "volcano", "boxplot", "gsea"],
                        help="Scripts for main.py to run, in order")

    args = parser.parse_args()

    # make the output folder if it doesn't exist yet
    os.makedirs(args.outdir, exist_ok=True)

    # if no DE results file was given, use the one differential_expression.py writes
    if args.de_results is None:
        args.de_results = os.path.join(args.outdir, "de_results.tsv")

    return args
