PYTHON ?= python3

.PHONY: help setup test verify bench pdf clean

help:
	@echo "make setup   install pytest (optional) into the current environment"
	@echo "make test    run the checkpoint tests"
	@echo "make verify  write the correctness log to code/results/ (about 20 seconds)"
	@echo "make bench   run the scaling benchmark and write the timing plots (about a minute)"
	@echo "make pdf     rebuild solutions/Term_Project_Solutions.pdf (needs pandoc + Chrome)"
	@echo "make clean   remove Python caches"

setup:
	$(PYTHON) -m pip install -r code/requirements.txt

test:
	PYTHON=$(PYTHON) code/run_tests.sh

verify:
	cd code && $(PYTHON) -m benchmarks.correctness_log

bench:
	cd code && $(PYTHON) -m benchmarks.run_experiments

pdf:
	solutions/build_pdf.sh

clean:
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
	rm -rf code/.pytest_cache
