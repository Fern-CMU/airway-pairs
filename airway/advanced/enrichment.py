"""Test versioned human pathways against the complete signed Wald ranking."""
import gseapy as gp
import numpy as np
import pandas as pd

from .common import OUT, options, reference, save_json, save_table


def pathways():
    sets, details = {}, {}
    path = reference("pathways", "pathways.gmt")
    for line in path.read_text().splitlines():
        label, url, *genes = line.split("\t")
        key, title = label.split(" | ", 1)
        if key in sets or len(genes) != len(set(genes)):
            raise ValueError(f"Duplicate identifier in {key}")
        sets[key] = genes
        details[key] = {"wp_id": key, "name": title, "url": url, "size": len(genes)}
    return sets, details


def main():
    settings = options("gsea")
    lo, hi = settings["min_size"], settings["max_size"]
    if not (1 <= lo <= hi and settings["permutations"] > 0 and 0 < settings["fdr"] < 1):
        raise ValueError("Invalid gene set thresholds or permutation count")
    df = pd.read_csv(OUT / "differential.tsv", sep="\t", float_precision="round_trip",
                     keep_default_na=False, na_values={"stat": ["NA"], "pvalue": ["NA"]})
    labels = dict(zip(df.gene, df.symbol))
    valid = np.isfinite(df.stat) & np.isfinite(df.pvalue)
    # Explicit secondary order resolves ties without jittering any test statistic.
    rank = df.loc[valid, ["gene", "stat"]].sort_values(["stat", "gene"], ascending=[False, True])
    save_table("rank.tsv", rank)
    sets, details = pathways()
    ranked = set(rank.gene)
    run = gp.prerank(rnk=rank.set_index("gene").stat, gene_sets=sets, ascending=None,
                     min_size=lo, max_size=hi, weight=1, permutation_num=settings["permutations"],
                     seed=settings["seed"], threads=1, no_plot=True, outdir=None)
    if list(run.ranking.index) != rank.gene.tolist():
        raise ValueError("Rank order changed during enrichment")
    rows = []
    for key, item in run.results.items():
        leading = item["lead_genes"]
        rows.append({**details[key], "overlap": len(ranked.intersection(sets[key])),
                     "ES": item["es"], "NES": item["nes"], "pval": item["pval"],
                     "fdr": item["fdr"], "fwer": item["fwerp"],
                     "significant": int(item["fdr"] < settings["fdr"]),
                     "leading_edge_ids": leading,
                     "leading_edge_symbols": ";".join(labels[g] or g for g in leading.split(";") if g)})
    table = pd.DataFrame(rows).sort_values(["fdr", "wp_id"])
    save_table("gsea.tsv", table)
    hits = table.loc[table.significant.eq(1)]
    report = {"settings": settings, "ranked": len(rank),
              "duplicate_scores_beyond_first": int(rank.stat.duplicated().sum()),
              "available": len(sets), "tested": len(table), "significant": len(hits),
              "positive": int((hits.NES > 0).sum()), "negative": int((hits.NES < 0).sum())}
    save_json("gsea.json", report)
    # Save the full running sums and positions of set members at both extremes.
    curves = rank[["gene"]].copy()
    curves.insert(0, "rank", np.arange(1, len(rank) + 1))
    for key in table.loc[[table.NES.idxmax(), table.NES.idxmin()], "wp_id"]:
        item = run.results[key]
        curves[key] = item["RES"]
        curves[key + "_hit"] = np.isin(np.arange(len(rank)), item["hits"]).astype(int)
    save_table("curves.tsv", curves)
    print(report)


if __name__ == "__main__":
    main()
