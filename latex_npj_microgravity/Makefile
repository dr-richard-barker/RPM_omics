all: main.pdf main.docx

main.pdf: main.tex references.bib
	pdflatex -interaction=nonstopmode main.tex
	bibtex main
	pdflatex -interaction=nonstopmode main.tex
	pdflatex -interaction=nonstopmode main.tex

main.docx: main.tex references.bib pdf_to_png.lua
	pandoc main.tex \
		--from=latex \
		--to=docx \
		--citeproc \
		--bibliography=references.bib \
		--lua-filter=pdf_to_png.lua \
		--resource-path=.:figures:../docs/assets \
		--output=main.docx

sync-docs: main.pdf main.docx
	cp main.pdf ../docs/assets/npj_microgravity_manuscript.pdf
	cp main.docx ../docs/assets/npj_microgravity_manuscript.docx

clean:
	rm -f main.aux main.bbl main.blg main.log main.out main.toc main.fdb_latexmk main.fls

.PHONY: all sync-docs clean
