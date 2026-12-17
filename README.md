# Airway Pairs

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

## Reproduce offline

Run from the repository root with Python 3.9 or later. The analysis uses only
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
reference totals and a byte-for-byte comparison with the three files in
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

### Optional Snakemake runner

The following commands use an isolated, project-local Python 3.12 environment.
The first installation needs package access. Skip creation if using an existing
project venv and substitute its interpreter path. No shell activation is needed.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-workflow.txt
.venv/bin/python -m snakemake --cores 2 --dry-run
.venv/bin/python -m snakemake --cores 2
```

For the integration check use the command for your runner. Each test works
on a fresh temporary copy and leaves your own profiles and input data intact.

```sh
python3 scripts/check_workflow.py --runner make
.venv/bin/python scripts/check_workflow.py --runner snakemake
```

The checks compare 11 output files to the direct Python runs, repeat without
changes, raise the strict floor to 25, restore a missing figure, and verify
that a modified sample sheet fails its checksum. At 25, 582 of 818 large
responses pass both checks. The original profile remains at 716 of 1,049.

Local verification covered GNU Make 3.81 with Python 3.12 and a syntax check
using the Snakemake 9.27.2 parser. The full Snakemake integration check is
configured in [CI](.github/workflows/reproduce.yml) and awaits execution.
The runner version is pinned. Its transitive dependencies are not locked.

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

Four donors support a descriptive comparison. This screen estimates no
p-values, false discovery rates or treatment benefits. The overlapping
three-donor means are sensitivity checks. Broader conclusions would require
additional independent donors and an inferential model appropriate for paired
counts. The workflow starts from gene counts, so it does not assess read quality.

Data from Himes et al. (2014), [PLoS ONE 9, e99625](https://doi.org/10.1371/journal.pone.0099625),
via Michael Love's [Bioconductor airway](https://doi.org/10.18129/B9.bioc.airway).
[Provenance and upstream terms](data/README.md).
