# Main - runs the whole analysis, with the 5 scripts imported as modules

# To run with all steps:
# python main.py --data data.tsv --metadata metadata.tsv \
#         --treatment experimental --control control \
#         --gene-sets h.all.v2024.1.Hs.symbols.gmt --outdir results

# To run with specific steps only:
# python main.py --data data.tsv --metadata metadata.tsv \
#         --treatment experimental --control control --steps differential_expression volcano

import utils
import differential_expression
import pca
import volcano
import boxplot
import gsea


def main():
    args = utils.get_args()

    # differential_expression.py has to run first because it makes the DE results table that volcano.py, boxplot.py and gsea.py read in
    if "differential_expression" in args.steps:
        print("Heatmap")
        differential_expression.run(args)

    if "pca" in args.steps:
        print("PCA")
        pca.run(args)

    if "volcano" in args.steps:
        print("Volcano Plot")
        volcano.run(args)

    if "boxplot" in args.steps:
        print("Box Plot")
        boxplot.run(args)

    if "gsea" in args.steps:
        print("GSEA")
        gsea.run(args)

    print("Results are in", args.outdir)


if __name__ == "__main__":
    main()
