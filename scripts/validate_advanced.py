"""Independently check the saved paired model, PCA and weighted enrichment results."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from scipy.stats import false_discovery_control, norm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build/advanced"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def table(path, key):
    df = pd.read_csv(path, sep="\t", index_col=key, float_precision="round_trip")
    check(df.index.is_unique and not df.index.hasnans, f"Invalid {key} in {path.name}")
    return df


def check_samples(info):
    samples = table(ROOT / "data/samples.tsv", "run")[["donor", "condition"]].sort_index()
    pairs = pd.crosstab(samples.donor, samples.condition)
    check(set(pairs) == {"trt", "untrt"} and pairs.eq(1).all().all()
          and pairs.sum().sum() == len(samples), "Incomplete or duplicated pairs")
    design = table(OUT / "design.tsv", "run").sort_index()
    scores = table(OUT / "pca_scores.tsv", "run").sort_index()
    for df in (design, scores):
        pd.testing.assert_frame_equal(df[samples.columns], samples)
    x = design.drop(columns=["donor", "condition", "size_factor"]).to_numpy()
    expected = np.column_stack([np.ones(len(samples)), pd.get_dummies(samples.donor, drop_first=True),
                                samples.condition.eq("trt")])
    assert_allclose(x, expected)
    rank = np.linalg.matrix_rank(x)
    check(rank == x.shape[1] == info["design_rank"] and len(x) - rank == info["residual_df"] > 0,
          "Invalid design rank or residual degrees of freedom")
    check(np.isfinite(design.size_factor).all() and design.size_factor.gt(0).all(), "Bad size factors")
    return scores[["PC1", "PC2"]].to_numpy(), design.size_factor


def check_pca(scores, genes, top):
    load = table(OUT / "pca_loadings.tsv", "gene")
    info = json.loads((OUT / "pca.json").read_text())
    shares = np.asarray(info["variance_fraction"])
    check(info["genes"] == len(genes) and info["top_variable"] == len(load) == top
          and load.index.isin(genes).all() and load.variance.is_monotonic_decreasing
          and load.variance.ge(0).all(), "Unexpected PCA features")
    check(len(shares) == min(len(scores), top) and (shares >= 0).all()
          and (np.diff(shares) <= 0).all(), "Invalid PCA variance fractions")
    assert_allclose(shares.sum(), 1)
    vectors = load[["PC1", "PC2"]].to_numpy()
    assert_allclose(vectors.T @ vectors, np.eye(2), atol=1e-10)
    assert_allclose(scores.mean(axis=0), 0, atol=1e-10)
    assert_allclose(np.cov(scores.T), np.diag(shares[:2] * load.variance.sum()), atol=1e-10)


def check_model(de, factors, settings, info):
    screen = table(ROOT / "build/workflow/default/effects.tsv", "gene")
    pd.testing.assert_series_equal(de.screen_both.sort_index(), screen.both.sort_index(), check_names=False)
    counts = table(ROOT / "data/counts.tsv", "gene").loc[de.index, factors.index]
    assert_allclose(de.baseMean, counts.div(factors).mean(axis=1))
    check(de.lfcSE.gt(0).all() and np.isfinite(de[["lfcSE", "stat"]]).all().all(), "Invalid Wald inputs")
    assert_allclose(de.stat, de.log2FoldChange / de.lfcSE)
    tested = de.pvalue.notna()
    check(tested.equals(de.padj.notna()) and tested.sum() == info["tested"]
          and info["genes"] == len(de) and info["thresholds"] == settings,
          "Inconsistent tested genes or thresholds")
    p = 2 * norm.sf(de.stat[tested].abs())
    assert_allclose(de.pvalue[tested], p)
    assert_allclose(de.padj[tested], false_discovery_control(p, method="bh"))
    hits = de.padj < settings["alpha"]
    large = hits & (de.log2FoldChange.abs() >= settings["min_abs_log2fc"])
    check(de.significant.eq(hits).all() and de.large_significant.eq(large).all(), "Bad DE flags")
    screen_pass = de.screen_both.eq(1)
    check(info["screen_both"] == screen_pass.sum(), "Wrong original screen size")
    for field, mask in [("significant", hits), ("large_significant", large),
                        ("overlap", large & screen_pass)]:
        changes = de.log2FoldChange[mask]
        check(info[field] == {"up": changes.gt(0).sum(), "down": changes.lt(0).sum(),
                              "total": len(changes)}, f"Wrong directional counts in {field}")
    diagnostics = info["diagnostic_counts"]
    check(de[["lfc_converged", "map_grid_fallback"]].isin([0, 1]).all().all()
          and de.lfc_converged.sum() == diagnostics["_LFC_converged"]
          and de.map_grid_fallback.eq(0).sum() == diagnostics["_MAP_converged"],
          "Inconsistent convergence flags")
    ranked = de.stat[tested].sort_index().sort_values(ascending=False, kind="stable")
    pd.testing.assert_series_equal(table(OUT / "rank.tsv", "gene").stat, ranked, check_exact=True)
    return ranked


def enrichment(rank, positions):
    """The running sum peaks just after a hit and bottoms out just before one."""
    weights = np.abs(rank.to_numpy()[positions])
    misses = positions - np.arange(len(positions))
    after = weights.cumsum() / weights.sum() - misses / (len(rank) - len(positions))
    before = after - weights / weights.sum()
    if after.max() >= -before.min():
        return after.max(), rank.index[positions[:after.argmax() + 1]]
    return before.min(), rank.index[positions[before.argmin():][::-1]]


def check_gsea(rank, symbols, settings):
    gsea = table(OUT / "gsea.tsv", "wp_id")
    info = json.loads((OUT / "gsea.json").read_text())
    check(info["settings"] == settings and info["ranked"] == len(rank)
          and info["tested"] == len(gsea) and info["significant"] == gsea.significant.sum(),
          "Stale enrichment summary")
    check(gsea[["pval", "fdr", "fwer"]].apply(lambda s: s.between(0, 1)).all().all()
          and np.isfinite(gsea.NES).all() and (gsea.ES * gsea.NES > 0).all()
          and gsea.significant.eq(gsea.fdr < settings["fdr"]).all(), "Bad GSEA scores or flags")
    passing = gsea.loc[gsea.significant.eq(1), "NES"]
    check(info["positive"] == passing.gt(0).sum() and info["negative"] == passing.lt(0).sum(),
          "Wrong direction counts in enrichment summary")
    curves = table(OUT / "curves.tsv", "gene")
    check(curves.index.equals(rank.index) and np.array_equal(curves["rank"], np.arange(1, len(rank) + 1)),
          "Wrong gene order in enrichment curves")
    extremes = {gsea.NES.idxmin(), gsea.NES.idxmax()}
    eligible = set()
    for line in (ROOT / "references/pathways/pathways.gmt").read_text().splitlines():
        label, url, *members = line.split("\t")
        key, name = label.split(" | ", 1)
        pos = rank.index.get_indexer(members)
        pos = np.sort(pos[pos >= 0])
        if settings["min_size"] <= len(pos) <= settings["max_size"] and len(pos) < len(rank):
            eligible.add(key)
            row = gsea.loc[key]
            check((row["name"], row.url, row["size"], row.overlap) == (name, url, len(members), len(pos)),
                  f"Incorrect pathway metadata for {key}")
            if key in extremes:
                hit = rank.index.isin(members)
                assert_allclose(curves[key + "_hit"], hit)
                increments = np.where(hit, rank.abs() / rank[hit].abs().sum(), -1 / (~hit).sum())
                assert_allclose(curves[key], np.cumsum(increments), atol=1e-10, err_msg=key)
            score, edge = enrichment(rank, pos)
            assert_allclose(row.ES, score, err_msg=key)
            check(row.leading_edge_ids == ";".join(edge)
                  and row.leading_edge_symbols == ";".join(symbols.get(g, g) for g in edge),
                  f"Wrong leading edge for {key}")
    check(set(gsea.index) == eligible, "Incorrect set of eligible pathways")
    return len(gsea)


def main():
    config = json.loads((ROOT / "config/advanced.json").read_text())
    de = table(OUT / "differential.tsv", "gene")
    info = json.loads((OUT / "model.json").read_text())
    scores, factors = check_samples(info)
    check_pca(scores, de.index, config["pca"]["top_variable"])
    rank = check_model(de, factors, config["model"], info)
    n = check_gsea(rank, de.symbol.dropna().to_dict(), config["gsea"])
    print(f"Validated paired design, PCA, {len(rank)} Wald tests and {n} pathway scores.")


if __name__ == "__main__":
    main()
