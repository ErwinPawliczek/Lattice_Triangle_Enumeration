PYTHON ?= python3
CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra

.PHONY: build test counts annuli symbolic figures verify reproduce clean
build: build/exact_counts

build/exact_counts: src/exact_counts.cpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@

test: build
	$(PYTHON) -m unittest discover -s tests -v

counts:
	$(PYTHON) scripts/generate_count_data.py
	cmp data/exact_counts.csv build/exact_counts.csv

annuli:
	$(PYTHON) scripts/generate_annular_data.py

symbolic:
	$(PYTHON) symbolic/verify_configurations.py
	$(PYTHON) symbolic/verify_closed_forms.py
	$(PYTHON) symbolic/verify_exceptional_arc.py

figures:
	$(PYTHON) scripts/generate_figures.py

verify: test symbolic figures
	$(PYTHON) scripts/verify_all.py

reproduce: counts annuli symbolic figures verify

clean:
	rm -rf build scripts/directional/out scripts/arithmetic_N25/out scripts/annuli/out
	rm -rf scripts/__pycache__ symbolic/__pycache__ scripts/directional/__pycache__ scripts/arithmetic_N25/__pycache__ scripts/annuli/__pycache__
