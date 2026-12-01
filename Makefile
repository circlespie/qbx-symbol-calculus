PYTHON ?= python3

.PHONY: all light test
all light:
	$(PYTHON) run_light.py
test:
	$(PYTHON) run_light.py --skip-figures
