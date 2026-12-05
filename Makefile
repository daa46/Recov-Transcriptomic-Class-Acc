# Recovering Transcriptomic Classification Accuracy from Unlabelled Prediction Scores
#
#   make setup     create .venv with the tested environment (requirements.txt)
#   make test      run the tests
#   make outputs   regenerate every figure and table of the paper from results/, into outputs/

PYTHON ?= .venv/bin/python
SCRIPTS := fig1_decomposition fig2_recovery fig3_stage3 fig4_stage4 label_budget \
	tables_main tables_supplement tables_supplement_stage4 tables_stage5 tables_bg14

.PHONY: setup test outputs clean

setup:
	python3.12 -m venv .venv
	$(PYTHON) -m pip install -r requirements.txt
	$(PYTHON) -m pip install --no-deps -e .

test:
	$(PYTHON) -m pytest -q

outputs:
	@for script in $(SCRIPTS); do echo "scripts/$$script.py"; $(PYTHON) scripts/$$script.py || exit 1; done
	@echo "Figures in outputs/figures/, tables in outputs/tables/"

clean:
	rm -rf outputs
