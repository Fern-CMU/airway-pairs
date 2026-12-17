# Airway Pairs

[![Reproduce airway analysis](https://github.com/Fern-CMU/airway-pairs/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/Fern-CMU/airway-pairs/actions/workflows/reproduce.yml)

**Does a twofold average change in RNA expression hold up across donors?**

In four donor-matched human airway smooth muscle cell lines, **716 of 1,049
genes (68.3%)** with a twofold average response to dexamethasone passed both
checks. All four donors agreed on the direction, and the average still met
the twofold cutoff after any one donor was left out.

[中文说明](README.zh-CN.md) · [Source data](data/README.md) · [Summary](results/summary.json) · [Sample QC](results/samples.tsv)

![Donor expression ratios for GLI1 and CRISPLD2](results/donors.svg)

[CRISPLD2](https://www.ncbi.nlm.nih.gov/gene/83716), highlighted in the
[original study](https://doi.org/10.1371/journal.pone.0099625), rose in
every donor. Its geometric mean ratio was **6.18×**. Reproducing that direction
is a check against a known finding from these same samples.

[GLI1](https://www.ncbi.nlm.nih.gov/gene/2735) illustrates why the two checks
give different answers. Its mean ratio was **0.33×**. Each three-donor mean
stayed below 0.5×, yet donor N61311 had a ratio of **1.18×**. GLI1 was selected
after screening to illustrate this pattern. Six genes passed the omission
check despite a reversal.

## A paired model revisits the 716 candidates

Of the original 716 genes, **695 (97.1%)** also had an adjusted P below 0.05
and an estimated change of at least twofold in the paired model. The other
21 missed the adjusted P cutoff. Another 241 genes met both model cutoffs
without passing the original screen. This compares two methods on the same
eight libraries. Independent replication would need new donors.

![Paired PCA, volcano plot and ranked pathway enrichment](results/overview.png)

| Analysis | Reading the results |
|---|---|
| PCA | PC1 explains 42.9% of the variance and PC2 explains 25.4%. Each donor shifts in the same direction along PC1. |
| PyDESeq2 | Among 15,994 tests, 3,863 pass the Benjamini–Hochberg cutoff. Of these, 2,090 estimates are positive and 1,773 are negative. |
| Volcano plot | Color marks 936 genes that also have an absolute log₂ fold change of at least 1. Of these, 485 increase and 451 decrease. |
| Preranked GSEA | Of 574 eligible WikiPathways sets, 43 have FDR q < 0.05. Of these, 34 concentrate near the high end of the ranking and 9 near the low end. |

**Two genes link the analyses.** The model estimates a 6.17-fold rise in
CRISPLD2 (adjusted P = 1.43 × 10⁻⁶⁰). GLI1 has an estimated ratio of 0.37
(adjusted P = 0.0510). Its large average decrease coexists with a reversal
in one donor and uncertainty around the model estimate.

**One pathway illustrates the ranking.** [WP5095](https://www.wikipathways.org/instance/WP5095)
groups proinflammatory and profibrotic mediators. Its 28 represented genes
tend toward the lower end (NES −2.10, q = 0.00246). CXCL12, TSLP and LIF
are among 14 genes contributing to the leading edge. Pathways share genes.
For instance, the positive score for “Caffeine in myocytes” draws on actin
and tropomyosin genes. Only dexamethasone and untreated samples enter this
comparison. A pathway label alone cannot establish exposure or mechanism.

### Run all four analyses

Use a new project environment with Python 3.12. The advanced lock includes
Snakemake 9.27.2. Installing dependencies needs package access once. The
analysis then reads the packaged counts, annotations and pathways offline.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install --require-hashes -r requirements-analysis-py312.lock
.venv/bin/python -m pip check
make advanced PYTHON=.venv/bin/python
```

With the environment active, the equivalent commands without Make are
`python -m snakemake --cores 2 advanced` and `python scripts/validate_advanced.py`.
The baseline `make verify` and `make reproduce` commands remain separate.

```mermaid
flowchart TD
    A["Expression filter"] --> B["Blind VST and PCA"]
    A --> C["Raw counts and donor-blocked model"]
    C --> D["Rank all valid Wald statistics"]
    D --> E["WikiPathways GSEA"]
    B --> F["Figures and validation"]
    C --> F
    E --> F
```

[Stage definitions](workflow/advanced.smk) and [settings](config/advanced.json)
control the analysis. Results go to `build/advanced/`.

| Output | Contents |
|---|---|
| `pca_scores.tsv`, `pca_loadings.tsv`, `pca.json` | Sample coordinates, gene weights and explained variance |
| `design.tsv`, `differential.tsv`, `model.json` | Design matrix, size factors, gene tests, flags and overlap counts |
| `rank.tsv`, `gsea.tsv`, `curves.tsv`, `gsea.json` | Ordered statistics, every tested pathway, leading-edge genes, running sums and totals |
| `overview.png`, `pca.png`, `volcano.png`, `pathways.png`, `curves.png` | Summary and four standalone figures |

To inspect the 21 discrepant genes, select `screen_both = 1` and
`large_significant = 0` in `differential.tsv`. To find the 241 additional
genes, reverse both flags. Ensembl IDs are the join keys throughout.
[HGNC](references/genes/) supplies 14,867 unique labels among tested genes.

### Methods and uncertainty

- **PCA.** Use the default expression filter before any effect selection.
  Fit a blind variance-stabilizing transformation with an intercept-only
  design. Center the 500 most variable genes and compute the singular value
  decomposition without rescaling each gene. Component signs are arbitrary.
- **Differential expression.** [PyDESeq2](https://doi.org/10.1093/bioinformatics/btad547)
  re-estimates size factors on the retained raw counts. The negative binomial
  model `~ donor + condition` compares dexamethasone with untreated cells.
  Two-sided Wald tests assess zero change. Apply BH across all valid tests
  with independent filtering disabled. Apply the twofold cutoff separately
  to unshrunk estimates. The screen's pseudocount is absent from the model.
- **Model diagnostics.** Eight samples and five coefficients leave three
  residual degrees of freedom. PyDESeq2 warns that the dispersion prior can
  be imprecise. Four genes used the dispersion grid fallback (MMP2, PEA15,
  HEG1 and GAS6). None met both model cutoffs. All fold-change fits converged.
- **Enrichment.** [GSEApy](https://doi.org/10.1093/bioinformatics/btac757)
  orders all 15,994 valid Wald statistics from high to low. Ensembl ID breaks
  ties (six repeated scores beyond the first). Use [991 human gene sets](references/pathways/),
  15–500 ranked members inclusive, weight 1, 2,000 gene-set permutations,
  one thread and seed 42. The empirical GSEA FDR differs from gene-level BH.
  A zero nominal permutation estimate means no observed exceedances at this
  resolution. Gene-set permutations do not resample donors.
- **Verification.** The [independent checks](scripts/validate_advanced.py)
  verify pairing, PCA geometry, normalized means, Wald tests, BH correction,
  the full ranking, eligible sets, weighted enrichment scores, leading edges,
  curve coordinates and reported totals. Numerical libraries can differ
  across systems. Compare estimates with tolerance when changing platforms.

### Replay checks for the advanced target

A fresh Linux x86-64 clone with Python 3.12.16 and the hash-locked packages
regenerated all 15 advanced files byte for byte. An unchanged run scheduled
no jobs. Removing the volcano plot rebuilt the figures and left all
numerical results untouched. A dry run with a different GSEA seed scheduled
only enrichment and plotting, plus the aggregate target. On Apple Silicon
only package resolution was checked. The [first GitHub Actions run](https://github.com/Fern-CMU/airway-pairs/actions/runs/49982311401)
reproduced the 695 overlapping genes and 43 enriched gene sets on Ubuntu.

## Reproduce the descriptive screen offline

Run from the repository root with Python 3.9 or later. The descriptive screen uses only
the standard library and the included data. With Make installed, run

```sh
make verify
```

The equivalent Python commands run the test suite and generate fresh results.

```sh
python3 -m unittest discover -s tests -v
python3 -m airway --out build
```

The tests check input integrity, pairing after shuffling, synthetic edge cases,
reference totals and a byte-for-byte comparison with the sample table, summary and figure in
[results](results/). The optional [GitHub Actions workflow](.github/workflows/reproduce.yml)
runs the same checks on Python 3.11 and 3.13. R is only used to reconstruct
the original input tables if desired. See the [export instructions](data/README.md).

## Run the incremental workflow

From the project root, `make -j2 workflow` runs both profiles with GNU Make and
Python's standard library. The [Snakefile](Snakefile) describes the same file
dependencies for Snakemake. Both runners write to `build/workflow/`. Use one
runner per checkout at a time.

```mermaid
flowchart TD
    A["Validate counts and normalize once"] --> D["Default · floor 10"]
    A --> S["Strict · floor 20"]
    D --> F["Default figure"]
    S --> G["Strict figure"]
    D --> C["Compare selected gene IDs"]
    S --> C
```

| Stage | Files produced under `build/workflow/` | When it runs |
|---|---|---|
| Prepare | `normalized.json.gz` | Input counts, sample labels, checksums or preparation code change |
| Screen | Each profile's `effects.tsv`, `samples.tsv`, `summary.json`, `config.json` and `plot.json` | The shared matrix, relevant profile or screen code changes |
| Plot | Each profile's `donors.svg` | Its plot values, settings or rendering code change |
| Compare | `comparison.tsv` | Either profile's effect table, saved settings or comparison code changes |

The matrix preserves unrounded values for all 63,677 genes. The small
`plot.json` files keep full-precision values for the illustrated genes only.
Deleting one figure lets the runner redraw it without reading the matrix.
A profile comparison requires that only `min_count` differs and that the
strict floor is higher. For unrelated settings use the single-run CLI below.

### Reproduce with Snakemake

If Snakemake 9.27.2 is already installed in your Python environment, run
`make reproduce PYTHON=python` in the repository root. This schedules both
profiles and checks the 11 final files against [reference hashes](results/workflow.sha256).
The command does not install packages. Use the supplied profiles for this check.

For an independent replay, start from a fresh clone and create a dedicated
Python 3.12 environment. The first installation needs package access.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install --require-hashes -r requirements-workflow-py312.lock
.venv/bin/python -m pip check
make reproduce PYTHON=.venv/bin/python
```

Without Make, use `python -m snakemake --cores 2` followed by
`python scripts/verify_outputs.py` with the same interpreter.
For custom profiles run the scheduler alone. Different settings can change
the outputs and will invalidate the reference hashes.

The [lock file](requirements-workflow-py312.lock) pins Python runtime dependencies
and package hashes. The Python interpreter, OS and temporary build tools remain
outside the lock. To deliberately refresh it, use
`uv pip compile requirements-workflow.txt --python-version 3.12 --universal --generate-hashes --no-header --no-annotate --upgrade -o requirements-workflow-py312.lock`
and repeat the integration checks.

### Verification

Both checks below run in temporary copies, leaving the input files untouched.
The integration suite uses GNU Make to run the direct Python reference analyses.

```sh
python scripts/check_workflow.py --runner make
python scripts/check_workflow.py --runner snakemake
```

| Check | Observed result |
|---|---|
| Fresh Linux x86-64 environment | Python 3.12.16, Snakemake 9.27.2, GNU Make 4.4.1. All 25 tests passed. |
| Full run | All seven scheduled jobs completed. The 11 final files matched the archived macOS Make outputs byte for byte. |
| Repeat with no changes | All output timestamps stayed unchanged. |
| Raise the strict count floor from 20 to 25 | The strict result changed from 612 to 582 hits. The default stayed at 716 and the shared matrix was reused. |
| Remove one SVG | Only that figure was restored. |
| Edit the input sample sheet | The checksum check stopped the run. |

The manifest covers five files per profile and the comparison table. The two
full-precision plot inputs and compressed matrix are intermediate files. Between
macOS and Linux, the largest difference in the default plot inputs was below
5 × 10⁻¹⁶ and the decompressed matrices were identical. Apple Silicon package
resolution was checked separately by dry run. The full Snakemake test ran on
Linux. All five [CI jobs](https://github.com/Fern-CMU/airway-pairs/actions/runs/49982311401) passed,
including the Make and Snakemake integration checks.

## Change one setting and compare gene IDs

Run `make compare` to analyze [the default profile](config/config.json) and
[the stricter profile](config/strict.json) in separate folders. Only
`min_count` changes, from 10 to 20. The stricter filter retains 612 of the
716 original hits (85.5%). The 104 missing genes fail the stricter
expression filter. Read `build/comparison.tsv` for individual Ensembl IDs.

| Setting | Meaning |
|---|---|
| min_count | Minimum normalized count in each qualifying library |
| min_samples | Number of qualifying libraries required, from 1 to 8 |
| log2fc_threshold | Absolute mean log2 ratio cutoff, also applied to each omission |
| pseudocount | Positive offset added after normalization |
| count_grid, pseudocount_grid | Values for one-at-a-time sensitivity checks, with duplicates removed |

For a custom run, copy the JSON, edit the values, and pass the new path
to `--config`. Use a separate output folder for each run. Every folder
includes a reusable `config.json` snapshot. For example, reproduce the
strict run from the saved settings with

```sh
python3 -m airway --config build/strict/config.json --out build/replay
```

These settings are specific to the eight libraries in this dataset.
The saved reference files and figures below describe the default profile.
Keep the two checked-in profiles intact for `make verify`.

## What changes when the criterion changes?

| Criterion | Higher | Lower | Total |
|---|---:|---:|---:|
| Average ratio ≥2 or ≤0.5 | 532 | 517 | 1,049 |
| Average cutoff and all donors agree on direction | 507 | 497 | 1,004 |
| Average cutoff and every omission passes | 379 | 343 | 722 |
| Average cutoff and both checks | 377 | 339 | **716** |
| Each donor reaches twofold in the same direction | 220 | 189 | 409 |

The second and third rows are separate checks on the first row. Only 409 of
the 716 genes reached the same twofold cutoff in each donor individually.

## Analysis choices

1. **Match by donor.** The [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)
   subset contains eight libraries. Each donor has one untreated sample and
   one exposed to 1 μM dexamethasone for 18 hours. The other arms are excluded.
   [Input checks](airway/inputs.py) verify SHA-256 hashes, IDs and count values.
2. **Normalize for library composition.** For each of 18,870 genes positive in
   all eight libraries, divide each raw count by that gene's geometric mean.
   The median across genes gives the sample size factor. Divide raw counts by
   this factor. [Keep](airway/normalize.py) genes with normalized counts ≥10 in
   at least four libraries. This retains 15,994 of 63,677 genes, including
   genes expressed in just one condition.
3. **Compute within-donor changes.** For each pair, calculate
   `d = log2((treated + 0.5) / (untreated + 0.5))` on normalized counts.
   The offset handles zeros. The mean of four d values weights each donor
   equally. Exponentiating base two gives the geometric mean ratio.
4. **Check agreement and influence.** An absolute mean ≥1 on the log2 scale
   qualifies. Agreement requires four strictly matching signs. For each
   omission, average the remaining three effects and require the original
   direction and absolute mean ≥1. [Omission](airway/effects.py) holds
   normalization and filtering fixed to isolate the influence of each donor.
   Calculations precede output rounding.

## Sensitivity

Each row varies one setting while retaining the four-library rule.
The set of genes depends on the expression floor, particularly near zero.

| Count floor | Offset | Retained | Twofold average | Both checks | Shared with baseline |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.5 | 15,994 | 1,049 | 716 | 716 |
| 5 | 0.5 | 17,746 | 1,363 | 875 | 716 |
| 20 | 0.5 | 14,485 | 864 | 612 | 612 |
| 10 | 1.0 | 15,994 | 1,018 | 708 | 708 |

## Output guide

- `build/effects.tsv` has one row per retained gene. The `log2_*` fields give
  individual effects and `without_*` fields give three-donor means on the
  log2 scale. Filter `both` to 1 for the main set, or `omission_pass` to 1
  and `concordant` to 0 for the six counterexamples. Symbols are supplied
  only for the two illustrated genes. All rows carry Ensembl IDs.
- `build/samples.tsv` lists counts summed over genes and size factors by run.
- `build/summary.json` stores directional counts and sensitivity results.
- `build/donors.svg` is the figure above.

## Limits and attribution

The original screen describes agreement across four donors. The overlapping
three-donor means are sensitivity checks. The paired model and enrichment
estimates remain exploratory. This cell culture experiment cannot establish
clinical benefit. The workflow starts from gene counts and cannot assess read quality.

Data from Himes et al. (2014), [PLoS ONE 9, e99625](https://doi.org/10.1371/journal.pone.0099625),
via Michael Love's [Bioconductor airway](https://doi.org/10.18129/B9.bioc.airway).
[Provenance and upstream terms](data/README.md).
