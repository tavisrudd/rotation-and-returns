export SOURCE_DATE_EPOCH = 1798243200
export FORCE_SOURCE_DATE = 1
SHELL := /bin/bash
DOCS := main companion/poisson-clock
.PHONY: check update typeset verify

# toolchain/ holds only the flake files, so Nix does not copy the paper into its store.
check update:
	nix develop 'path:./toolchain#manuscript-pdf' --command $(MAKE) typeset ACTION=$@

typeset:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; mkdir "$$tmp/companion"; \
	for doc in $(DOCS); do \
	  for pass in 1 2 3; do \
	    pdflatex -halt-on-error -interaction=nonstopmode -file-line-error \
	      -output-directory="$$tmp/$$(dirname $$doc)" $$doc.tex >"$$tmp/build.log" || \
	      { tail -n 12 "$$tmp/build.log"; exit 1; }; \
	  done; \
	  if grep -m 10 -E 'Overfull|LaTeX Warning:|Package .* Warning:|Missing character:' "$$tmp/$$doc.log"; then exit 1; fi; \
	  pdfinfo "$$tmp/$$doc.pdf" | grep -E '^(Title|Author|Pages):'; \
	  if test "$(ACTION)" = update; then cp "$$tmp/$$doc.pdf" $$doc.pdf; \
	  else cmp "$$tmp/$$doc.pdf" $$doc.pdf; fi; \
	done

verify:
	$(MAKE) -C verification check
