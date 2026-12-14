# experiments/Makefile -- reproduce the experiments of the paper (see README.md).
#
#   make tools            fetch the pinned third-party tools and build them (+ HTSlib, fp-pbwt)
#   make smoke            end-to-end check in about a minute: simulated toy panel, every tool, counts cross-checked
#   make small            simulated 4000 x 100000 panel, every tool, 3 repetitions (about an hour on a laptop)
#   make small-kg         1000 Genomes chromosome 22 (download ~200 MB), every tool (a few hours)
#   make paper-kg         the 1000 Genomes experiments of the paper (chromosomes 1, 5, 10, 20; days of CPU time)
#   make paper-150k       the 150k-haplotype experiments of the paper (needs the Zenodo panel; days)
#   make summary PROFILE=small       tables of a finished run
#   make figures-run PROFILE=small   figures of a finished run
#   make figures          regenerate the paper figures from the committed results (results/paper); nothing is rerun
#   make dry-run PROFILE=paper       print every command of a profile
#   make cells            regenerate run/cells/*.tsv
# Variables (also in config.sh): FP_THREADS="1 2 4", FP_MAX_THREADS, FP_MAXMEM_GB, FP_REPS, FP_PANEL_DIR, FP_WORK.
SHELL := /bin/bash
HERE := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
PROFILE ?= smoke
RSCRIPT ?= Rscript
RUNS_DIR = $(shell bash -c '. $(HERE)/config.sh; echo $$FP_RUNS')

.PHONY: tools cells data-smoke data-small data-kg22 data-kg data-150k smoke small small-kg paper-kg paper-150k paper \
        summary figures figures-run dry-run

tools:
	bash $(HERE)/tools/fetch.sh
	bash $(HERE)/tools/build.sh

cells:
	python3 $(HERE)/run/make_cells.py

data-smoke:
	bash $(HERE)/data/make_sim.sh smoke
data-small:
	bash $(HERE)/data/make_sim.sh small
data-kg22:
	bash $(HERE)/data/prepare_1000g.sh 22
data-kg:
	bash $(HERE)/data/prepare_1000g.sh 1 5 10 20
data-150k:
	bash $(HERE)/data/fetch_zenodo.sh

smoke: tools data-smoke
	bash $(HERE)/run/run_cells.sh --profile smoke --reps 1
	python3 $(HERE)/summary/summarize.py $(RUNS_DIR)/smoke
	@echo "smoke test passed: $(RUNS_DIR)/smoke/summary"
small: tools data-small
	bash $(HERE)/run/run_cells.sh --profile small
	python3 $(HERE)/summary/summarize.py $(RUNS_DIR)/small
small-kg: tools data-kg22
	bash $(HERE)/run/run_cells.sh --profile small-kg
	python3 $(HERE)/summary/summarize.py $(RUNS_DIR)/small-kg
paper-kg: tools data-kg
	bash $(HERE)/run/run_cells.sh --profile paper-kg
	python3 $(HERE)/summary/summarize.py $(RUNS_DIR)/paper-kg
paper-150k: tools data-150k
	bash $(HERE)/run/run_cells.sh --profile paper-150k
	python3 $(HERE)/summary/summarize.py $(RUNS_DIR)/paper-150k
paper: paper-kg paper-150k

summary:
	python3 $(HERE)/summary/summarize.py $(RUNS_DIR)/$(PROFILE)

dry-run:
	bash $(HERE)/run/run_cells.sh --profile $(PROFILE) --dry-run

# figures of the paper, from the committed results (nothing is rerun); figures-run: from a finished run of PROFILE
figures:
	$(RSCRIPT) $(HERE)/plots/plot_150k.R $(HERE)/results/paper/plot_data/150k $(HERE)/figures/paper
	$(RSCRIPT) $(HERE)/plots/plot_1kg.R $(HERE)/results/paper/plot_data/1kg $(HERE)/figures/paper
figures-run:
	@for f in $$(ls -d $(RUNS_DIR)/$(PROFILE)/summary/*/); do \
	  case $$f in *1kg/) $(RSCRIPT) $(HERE)/plots/plot_1kg.R $$f $(RUNS_DIR)/$(PROFILE)/figures;; \
	  *) $(RSCRIPT) $(HERE)/plots/plot_150k.R $$f $(RUNS_DIR)/$(PROFILE)/figures;; esac; done
