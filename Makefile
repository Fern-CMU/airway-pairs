PYTHON ?= python3

.PHONY: all test analyze verify
all: verify

test:
	$(PYTHON) -m unittest discover -s tests -v

analyze:
	$(PYTHON) -m airway

verify: test analyze
	@for f in samples.tsv summary.json donors.svg; do \
		cmp results/$$f build/$$f || exit 1; \
	done
	@echo "Verified the analysis against the saved results."

.PHONY: compare
compare:
	$(PYTHON) -m airway --config config/config.json --out build/default
	$(PYTHON) -m airway --config config/strict.json --out build/strict
	$(PYTHON) scripts/compare_profiles.py
