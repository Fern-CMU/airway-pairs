"""Unsupervised PCA after a blind variance-stabilizing transformation."""
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet

from .common import model_inputs, options, save_json, save_table


def components(values, genes, top):
    """Center each gene across samples, without scaling it to unit variance."""
    if not np.isfinite(values).all() or not 2 <= top <= values.shape[1]:
        raise ValueError("Check the VST matrix or the requested number of genes")
    variance = np.var(values, axis=0, ddof=1)
    idx = np.lexsort((np.asarray(genes), -variance))[:top]
    x = values[:, idx]
    u, singular, vt = np.linalg.svd(x - x.mean(axis=0), full_matrices=False)
    # Remove the arbitrary sign ambiguity by anchoring on each largest loading.
    signs = np.sign(vt[np.arange(len(vt)), np.argmax(np.abs(vt), axis=1)])
    shares = singular ** 2 / np.sum(singular ** 2)
    return idx, variance[idx], (u * singular * signs)[:, :2], (vt.T * signs)[:, :2], shares


def main():
    counts, meta, _ = model_inputs()
    n = options("pca")["top_variable"]
    blind = DeseqDataSet(counts=counts, metadata=meta, design="~ 1", n_cpus=1, quiet=True)
    blind.vst(use_design=False)
    idx, variances, coords, loads, shares = components(
        blind.layers["vst_counts"], counts.columns, n)
    scores = meta.reset_index()[["run", "donor", "condition"]].copy()
    scores[["PC1", "PC2"]] = coords
    loadings = pd.DataFrame({"gene": counts.columns[idx], "variance": variances,
                             "PC1": loads[:, 0], "PC2": loads[:, 1]})
    save_table("pca_scores.tsv", scores)
    save_table("pca_loadings.tsv", loadings)
    save_json("pca.json", {"genes": len(counts.columns), "top_variable": n,
                           "variance_fraction": shares.tolist(), "transformation": "blind VST"})
    print(f"PC1 {shares[0]:.1%}, PC2 {shares[1]:.1%}")


if __name__ == "__main__":
    main()
