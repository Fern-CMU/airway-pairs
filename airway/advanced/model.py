"""Fit the donor-blocked negative binomial model on raw integer counts."""
import numpy as np
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from .common import model_inputs, options, save_json, save_table, symbols


def main():
    settings = options("model")
    alpha, cutoff = settings["alpha"], settings["min_abs_log2fc"]
    if not 0 < alpha < 1 or not 0 <= cutoff < np.inf:
        raise ValueError("Invalid model thresholds")
    counts, meta, screen = model_inputs()
    formula = "~ donor + condition"
    contrast = ["condition", "trt", "untrt"]
    dds = DeseqDataSet(counts=counts, metadata=meta, design=formula, n_cpus=1, quiet=True)
    design = dds.obsm["design_matrix"]
    rank = int(np.linalg.matrix_rank(design))
    if rank != design.shape[1] or rank >= len(meta):
        raise ValueError("The paired design must be full rank with residual degrees of freedom")
    dds.deseq2()
    # Keep one multiplicity family for the expression-filtered genes.
    test = DeseqStats(dds, contrast=contrast, alpha=alpha, independent_filter=False,
                      n_cpus=1, quiet=True)
    test.summary()
    result = test.results_df.copy()
    result.index.name = "gene"
    result.insert(0, "symbol", result.index.map(symbols()).fillna(""))
    hit = result.padj < alpha
    large = hit & (result.log2FoldChange.abs() >= cutoff)
    result["significant"] = hit.astype(int)
    result["large_significant"] = large.astype(int)
    result["screen_both"] = screen.both
    # PyDESeq2 falls back to a grid search if its dispersion optimizer fails.
    result["map_grid_fallback"] = (~dds.var["_MAP_converged"]).astype(int)
    result["lfc_converged"] = dds.var["_LFC_converged"].astype(int)
    observed = meta[["donor", "condition"]].copy()
    observed["size_factor"] = dds.obs["size_factors"]
    save_table("design.tsv", observed.join(design).reset_index())
    save_table("differential.tsv", result.reset_index())

    def totals(mask):
        return {"total": int(mask.sum()), "up": int((mask & (result.log2FoldChange > 0)).sum()),
                "down": int((mask & (result.log2FoldChange < 0)).sum())}

    report = {
        "design": formula, "contrast": contrast, "design_rank": rank,
        "residual_df": len(meta) - rank, "thresholds": settings,
        "genes": len(result), "with_symbol": int(result.symbol.ne("").sum()),
        "tested": int(result.padj.notna().sum()), "significant": totals(hit),
        "large_significant": totals(large), "screen_both": int(screen.both.sum()),
        "overlap": totals(large & result.screen_both.eq(1)),
        "diagnostic_counts": {col: int(dds.var[col].sum()) for col in (
            "_MAP_converged", "_LFC_converged", "refitted", "_pvalue_cooks_outlier")},
    }
    save_json("model.json", report)
    print(report)


if __name__ == "__main__":
    main()
