.PHONY: all clean

all: main.pdf

main.pdf: main.tex references.bib sections/*.tex tables/*.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex

clean:
	latexmk -C
	rm -f *.bbl *.blg *.aux *.log *.out *.toc *.fdb_latexmk *.fls
