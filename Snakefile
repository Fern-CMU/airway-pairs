"""One validated expression matrix, two screens and independently rebuildable figures."""
import sys

PYTHON = sys.executable
PROFILES = {"default": "config/config.json", "strict": "config/strict.json"}
ROOT = "build/workflow"
MATRIX = ROOT + "/normalized.json.gz"
FOLDER = ROOT + "/{profile}"
TABLES = ["config.json", "effects.tsv", "samples.tsv", "summary.json", "plot.json"]
COMMON = ["airway/__init__.py", "airway/stages.py"]

wildcard_constraints:
    profile="default|strict"


rule all:
    input:
        MATRIX,
        expand(FOLDER + "/{name}", profile=list(PROFILES), name=TABLES + ["donors.svg"]),
        ROOT + "/comparison.tsv"


rule prepare:
    input:
        "data/counts.tsv", "data/samples.tsv", "data/SHA256SUMS",
        "airway/prepare.py", "airway/inputs.py", "airway/normalize.py", COMMON
    output:
        MATRIX
    shell:
        "{PYTHON:q} -m airway.stages prepare data {output:q}"


rule screen:
    input:
        matrix=MATRIX,
        settings=lambda wc: PROFILES[wc.profile],
        code=COMMON + ["airway/analysis.py", "airway/config.py", "airway/effects.py",
                       "airway/tables.py", "airway/normalize.py"]
    output:
        [FOLDER + "/" + name for name in TABLES]
    params:
        folder=FOLDER
    shell:
        "{PYTHON:q} -m airway.stages screen {input.matrix:q} {input.settings:q} {params.folder:q}"


rule plot:
    input:
        FOLDER + "/config.json", FOLDER + "/plot.json",
        "airway/figure.py", "airway/config.py", COMMON
    output:
        FOLDER + "/donors.svg"
    params:
        folder=FOLDER
    shell:
        "{PYTHON:q} -m airway.stages plot {params.folder:q}"


rule compare:
    input:
        expand(FOLDER + "/{name}", profile=list(PROFILES), name=["config.json", "effects.tsv"]),
        "scripts/compare_profiles.py"
    output:
        ROOT + "/comparison.tsv"
    shell:
        "{PYTHON:q} scripts/compare_profiles.py {ROOT:q}"


include: "workflow/advanced.smk"
