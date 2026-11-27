PYTHON ?= python3

.PHONY: help setup test bench pdf clean

help:
	@echo "make setup   install pytest (optional) into the current environment"
	@echo "make test    run the checkpoint tests"
	@echo "make bench   run the scaling benchmark (about a minute)"
	@echo "make pdf     rebuild solutions/Term_Project_Solutions.pdf (needs pandoc + Chrome)"
	@echo "make clean   remove Python caches"

setup:
	$(PYTHON) -m pip install -r code/requirements.txt

test:
	PYTHON=$(PYTHON) code/run_tests.sh

bench:
	cd code && $(PYTHON) -m benchmarks.run_experiments

pdf:
	solutions/build_pdf.sh

clean:
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
	rm -rf code/.pytest_cache
