SHELL = bash
PYTHON_FILES := $(shell find notebooks/*.py scripts/*.py)
MAMBA := $(if \
	$(shell command -v micromamba),micromamba,\
	$(if $(shell command -v mamba),mamba,conda))

lint: ## lint files
	@black $(PYTHON_FILES)
	@ruff $(PYTHON_FILES)
	@snakefmt Snakefile


bootstrap: ## boostrap local conda environment
	$(MAMBA) env create -f env.yml -p ./env

-include .task.cfg.mk
