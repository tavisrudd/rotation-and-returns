SHELL := /bin/bash
export OPENBLAS_NUM_THREADS = 1
export OMP_NUM_THREADS = 1
PY ?= uv run -q --no-project --managed-python --python 3.13 --with numpy==2.3.5 --with scipy==1.17.1 --with numba==0.63.1 --with sympy==1.14.0 python
# output file, then the script that prints it
RUN = $(PY) $(1) 2>/dev/null | diff - $(2) && echo "PASS $(2)"
.PHONY: check exact slow first local log quartic figures paths manifest search
check: exact slow first local log quartic paths figures manifest
exact: ; $(PY) exact_identities.py
slow: ; $(call RUN,slow_aging_counts.py,slow-aging-counts.txt)
first: ; $(call RUN,first_return_counts.py,first-return-counts.txt)
local: ; $(call RUN,local_counts.py,local-counts.txt)
log: ; $(call RUN,log_term.py,log-term.txt)
quartic: ; $(call RUN,quartic_limit.py,quartic-limit.txt)
figures: ; $(PY) figure_data.py --check
paths: ; $(PY) varying_ratio_search.py check
manifest: ; python3 check_evidence.py
# Search again with one seed and print its best path: make search SEED=9. The path that a seed finds depends
# on the versions of the numerical libraries. `paths` evaluates the stored paths, which does not.
SEED ?= 0
search: ; $(PY) varying_ratio_search.py search $(SEED)
