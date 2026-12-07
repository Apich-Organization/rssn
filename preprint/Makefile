XELATEX ?= xelatex
BIBTEX  ?= bibtex

.PHONY: all clean

all: main.pdf

main.pdf: main.tex references.bib
	$(XELATEX) -interaction=nonstopmode -halt-on-error main.tex
	$(BIBTEX) main
	$(XELATEX) -interaction=nonstopmode -halt-on-error main.tex
	$(XELATEX) -interaction=nonstopmode -halt-on-error main.tex

clean:
	rm -f main.aux main.bbl main.blg main.log main.out main.toc main.pdf
