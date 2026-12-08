PYTHON ?= python3
PDFLATEX ?= pdflatex
PDFLATEX_FLAGS ?= -interaction=nonstopmode -halt-on-error -file-line-error

.PHONY: all pdf examples multiplicity-check optimization-check general-check check normalized-check archive-check clean

all: pdf check

check: examples multiplicity-check optimization-check general-check normalized-check
	$(PYTHON) scripts/verify_records.py

normalized-check:
	$(PYTHON) -m examples.normalized_packet
	$(PYTHON) examples/check_zeta_transfer.py

archive-check:
	$(PYTHON) scripts/verify_records.py --archives

pdf:
	mkdir -p output/pdf
	cd paper && $(PDFLATEX) $(PDFLATEX_FLAGS) -output-directory=../output/pdf effective-measures.tex
	cd paper && $(PDFLATEX) $(PDFLATEX_FLAGS) -output-directory=../output/pdf effective-measures.tex
	cd paper && $(PDFLATEX) $(PDFLATEX_FLAGS) -output-directory=../output/pdf effective-measures.tex

examples:
	mkdir -p tmp/checks
	$(PYTHON) examples/root_measure_checks.py
	$(PYTHON) examples/effective_e_triple.py --height 1000 --output tmp/checks/effective_e_triple_results.json
	$(PYTHON) examples/partial_e_triple_finite_scan.py --prefixes 10 100 1000 --taylor-order 35 --output tmp/checks/partial_e_triple_finite_scan_results.json
	$(PYTHON) examples/polyexponential_family.py --parameters 1 2 4 8 16 32 64 --height 100 --digits 70 --output tmp/checks/polyexponential_family_results.json
	$(PYTHON) examples/bessel_selected_values.py --prefixes 10 100 1000 --digits 70 --output tmp/checks/bessel_selected_values_results.json

multiplicity-check:
	$(PYTHON) -m multiplicity.tests --write-certificates tmp/checks/multiplicity

optimization-check:
	$(PYTHON) -m multiplicity.optimization_tests --write-certificates tmp/checks/optimized-multiplicity
	$(PYTHON) -m quantitative.tests --write-certificates tmp/checks/quantitative
	$(PYTHON) examples/partial_e_triple_optimized.py --output tmp/checks/partial_e_triple_optimized_results.json

general-check:
	$(PYTHON) -m unittest general.tests
	$(PYTHON) -m general.measure examples/apery_cubic.input.json --verify examples/apery_cubic_results.json

clean:
	rm -f output/pdf/*.aux output/pdf/*.log output/pdf/*.out output/pdf/*.toc output/pdf/*.fls output/pdf/*.fdb_latexmk
