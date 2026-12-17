PYTHON ?= python3

.PHONY: all test analyze verify
all: verify

test:
	"$(PYTHON)" -m unittest discover -s tests -v

analyze:
	"$(PYTHON)" -m airway

verify: test analyze
	@for f in samples.tsv summary.json donors.svg; do \
		cmp results/$$f build/$$f || exit 1; \
	done
	@echo "Verified the analysis against the saved results."

.PHONY: compare
compare:
	"$(PYTHON)" -m airway --config config/config.json --out build/default
	"$(PYTHON)" -m airway --config config/strict.json --out build/strict
	"$(PYTHON)" scripts/compare_profiles.py

# Offline runner for the same file-based stages as the Snakefile.
WF := build/workflow
MATRIX := $(WF)/normalized.json.gz
TABLES := config.json effects.tsv samples.tsv summary.json plot.json
COMMON := airway/stages.py airway/__init__.py
DEFAULT_TABLES := $(addprefix $(WF)/default/,$(TABLES))
STRICT_TABLES := $(addprefix $(WF)/strict/,$(TABLES))
PROFILE_default := config/config.json
PROFILE_strict := config/strict.json

.PHONY: workflow
workflow: $(MATRIX) $(DEFAULT_TABLES) $(STRICT_TABLES) \
          $(WF)/default/donors.svg $(WF)/strict/donors.svg $(WF)/comparison.tsv

$(MATRIX): data/counts.tsv data/samples.tsv data/SHA256SUMS \
           airway/prepare.py airway/inputs.py airway/normalize.py $(COMMON)
	"$(PYTHON)" -m airway.stages prepare data "$@"

# A grouped pattern rule also works with GNU Make 3.81 on macOS.
$(DEFAULT_TABLES): $(PROFILE_default)
$(STRICT_TABLES): $(PROFILE_strict)
$(addprefix $(WF)/%/,$(TABLES)): $(MATRIX) $(COMMON) airway/analysis.py \
                                 airway/config.py airway/effects.py airway/tables.py airway/normalize.py
	"$(PYTHON)" -m airway.stages screen "$(MATRIX)" "$(PROFILE_$*)" "$(WF)/$*"

$(WF)/%/donors.svg: $(WF)/%/config.json $(WF)/%/plot.json airway/figure.py airway/config.py $(COMMON)
	"$(PYTHON)" -m airway.stages plot "$(WF)/$*"

$(WF)/comparison.tsv: $(WF)/default/effects.tsv $(WF)/strict/effects.tsv \
                       $(WF)/default/config.json $(WF)/strict/config.json scripts/compare_profiles.py
	"$(PYTHON)" scripts/compare_profiles.py "$(WF)"

# Reproduce the two checked-in profiles. This command never installs packages.
CORES ?= 2
.PHONY: reproduce
reproduce:
	"$(PYTHON)" -m snakemake --cores "$(CORES)"
	"$(PYTHON)" scripts/verify_outputs.py

.PHONY: advanced
advanced:
	"$(PYTHON)" -m snakemake --cores "$(CORES)" advanced
	"$(PYTHON)" scripts/validate_advanced.py
