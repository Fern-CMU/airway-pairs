"""Optional numerical analysis, enabled by requesting the advanced target."""
import json
from pathlib import Path

ADVANCED = "build/advanced/"
SETTINGS = json.loads(Path("config/advanced.json").read_text())
NUMERICAL = ["airway/advanced/__init__.py", "airway/advanced/common.py",
             "requirements-analysis-py312.lock"]
EXPERIMENT = NUMERICAL + ["data/counts.tsv", "data/samples.tsv", "data/SHA256SUMS",
                          "airway/inputs.py", "build/workflow/default/effects.tsv"]


rule pca:
    input:
        EXPERIMENT, "airway/advanced/pca.py"
    output:
        [ADVANCED + name for name in ("pca_scores.tsv", "pca_loadings.tsv", "pca.json")]
    params:
        settings=SETTINGS["pca"]
    shell:
        "{PYTHON:q} -m airway.advanced.pca"


rule differential:
    input:
        EXPERIMENT, "airway/advanced/model.py",
        "references/genes/genes.tsv", "references/genes/SHA256SUMS"
    output:
        [ADVANCED + name for name in ("design.tsv", "differential.tsv", "model.json")]
    params:
        settings=SETTINGS["model"]
    shell:
        "{PYTHON:q} -m airway.advanced.model"


rule enrichment:
    input:
        NUMERICAL, ADVANCED + "differential.tsv", "airway/advanced/enrichment.py",
        "references/pathways/pathways.gmt", "references/pathways/SHA256SUMS"
    output:
        [ADVANCED + name for name in ("rank.tsv", "gsea.tsv", "curves.tsv", "gsea.json")]
    params:
        settings=SETTINGS["gsea"]
    shell:
        "{PYTHON:q} -m airway.advanced.enrichment"


rule figures:
    input:
        NUMERICAL, rules.pca.output, rules.differential.output, rules.enrichment.output,
        "airway/advanced/figures.py"
    output:
        [ADVANCED + name + ".png" for name in ("pca", "volcano", "pathways", "curves", "overview")]
    shell:
        "{PYTHON:q} -m airway.advanced.figures"


rule advanced:
    input:
        rules.all.input, rules.figures.input, rules.figures.output
