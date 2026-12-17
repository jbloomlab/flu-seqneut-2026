# Text, figures, and tables for the paper about this study

## Manuscript
The manuscript source is the LaTeX in [manuscript/](manuscript), which is where edits go.
[Snakefile](Snakefile) typesets it to `manuscript/preprint.pdf`, pulling in the
figures and table below. Its formatting follows the lab template at
[jbloomlab/manuscript_formatting](https://github.com/jbloomlab/manuscript_formatting);
`preprint.tex` holds the preamble and title block, `body.tex` the prose and the figure
and table floats, and `references.bib` the bibliography.

### Tracked changes since the original submission
[manuscript/](manuscript) also holds `preprint_original_submission.tex`,
`frontmatter_original_submission.tex`, and `body_original_submission.tex`: the manuscript
exactly as first submitted, kept as a record and never edited. The only difference from
the files they were copied from is that the first `\input`s the other two by these names.
They share `references.bib` and the figures with the current manuscript.
[Snakefile](Snakefile) runs `latexdiff` on the original and current manuscripts and
typesets the result to `manuscript/preprint_tracked_changes.pdf`, with additions
underlined in red and deletions struck out in red. This is what `latexdiff` does not mark:
- Figure images: a changed figure appears in its current form, though changed captions
  and text are marked.
- The title block and abstract in `frontmatter.tex`, which `preprint.tex` inputs in the
  preamble, so an edit there appears in the tracked-changes PDF without being marked.

When a later round is submitted, add its frozen copy under a new suffix beside these.

It was converted once from the Word version of the Google doc it used to live in; see
[data/manuscript_docx/](data/manuscript_docx), which keeps that document and the
conversion as a record and is not part of the workflow.

## Figures
Paper figures are in [./figures/](figures), and are built by [Snakefile](Snakefile) from
the plots the main pipeline and the other analyses in [../](..) already produce. Each is
kept both as the composed SVG and as the PDF the manuscript includes. Each
figure has its own rule and its own script in [scripts/](scripts), named for what the
figure shows; see [CLAUDE.md](CLAUDE.md) for the conventions those follow.

Figures are written into [./figures/](figures) under their descriptive names only. No
figure number appears here or in the manuscript source: `manuscript/body.tex` includes and
labels each figure by name, and LaTeX numbers them from the order their floats fall.

A figure built from one of the pipeline's interactive charts is frozen at a chosen
selection state and stripped to the panels that belong in print, rendered offline with
`vl_convert` rather than exported by hand from the chart's menu. A figure built from a
`prot-struct-viz` structure page works the same way, except that the page is a Mol\*
viewer and so has to be run to be rendered: a headless browser loads it, changes the
surface, and exports the image Mol\* renders offscreen, and the labels are then drawn
over that image as vector text. Those intermediate images land in this directory's own
`results/`, which is not tracked. Those pages and charts under `results/` are not tracked
in this repository, so rebuilding such a figure requires having run the main pipeline;
the figure's own SVG is tracked, so reading the paper's figures does not.

## Tables
Paper tables are in [./tables/](tables), and are built by [Snakefile](Snakefile) from the
summaries the main pipeline already writes. Each is written as LaTeX, which the manuscript inputs, and as HTML, which can be pasted
somewhere that wants the formatting inline. They are named and numbered exactly as the
figures are.

## Final submission to the journal
[final_submission/](final_submission) holds the files uploaded to the journal for the
accepted version, in the form it wanted them: one flattened LaTeX source, the figures
named by number, and the supplementary files. It is a frozen, hand-assembled snapshot
rather than part of the workflow. [Snakefile](Snakefile) does not build it and nothing
else here reads from it, so rebuilding it is a deliberate act, done only if the accepted
manuscript itself changes. Like the `*_original_submission.tex` files, it is a record of
what was sent.

It holds:
- `manuscript.tex`, the whole manuscript in one file: preamble, title block, abstract,
  prose, the table, the figure floats, and the bibliography. Two `filecontents` blocks
  carry the bibliography -- `references.bib`, the database, and the `.bbl`, the reference
  list already formatted from it. LaTeX reads the embedded `.bbl` directly, so the
  references typeset with no bibliography tool at all; where `biber` does run it reads the
  embedded `.bib` and rewrites the `.bbl` identically, so editing a reference still works
  the normal way. Carrying the formatted list rather than only the database is what
  ScholarOne's LaTeX guide asks for, since its converter is the part most likely to
  stumble over a separate `.bib`. The file needs no other `.tex`, `.sty`, `.bib` or `.bbl`
  beside it, and every package it loads is a stock CTAN one, so there are no style files
  to ship either. Where the manuscript used `xurl`, which is recent enough to be missing
  from some installations, that package's few settings are written out in the preamble
  instead and the dependency dropped; the typeset result is byte-identical either way.
- `Figure_1.pdf` through `Figure_9.pdf`, copied byte-for-byte from [./figures/](figures).
  They sit beside `manuscript.tex`, which declares no `\graphicspath`: the same guide asks
  that an image be named with no leading dot or slash, and from this directory `graphicx`
  finds them with no help.
- `Supplementary_File_1.csv` through `Supplementary_File_3.csv`, copied byte-for-byte
  from `../../results/final_titer_data/`, in the order the body numbers them.
- `manuscript.pdf`, the typeset result, kept as the record of what that source produces.

It compiles from its own contents with either engine:

    latexmk -xelatex -interaction=nonstopmode -halt-on-error manuscript.tex
    latexmk -pdf     -interaction=nonstopmode -halt-on-error manuscript.tex

XeLaTeX reproduces the accepted manuscript exactly: its extracted text is byte-identical
to what [manuscript/](manuscript) typesets. pdfLaTeX is supported so the source also
builds where only that engine is available; it sets the text in the Type 1 Palatino,
Helvetica and Courier that the TeX Gyre faces are clones of, so a line can break in a
different place. The text is the same to the character with one exception: the `⨉` in
"148 ⨉ 355" is set as `×`, because the Type 1 fonts have no N-ary times glyph.

### Why figure numbers appear in this one directory
Writing a figure's number out is a bug everywhere else here, as [CLAUDE.md](CLAUDE.md)
explains. This directory is the exception, because the journal requires figure files named
by number: the names answer its requirement, not this repository's. The numbers were read
from the `\newlabel` entries in the compiled `manuscript/preprint.aux`, so they are the
numbers LaTeX itself assigned from where the floats fell, not numbers chosen by hand. The
sources in [manuscript/](manuscript) are untouched and still carry no figure number
anywhere; only the `\includegraphics` keys in the flattened copy were rewritten. If a
float ever moves, these names have to be re-derived from the aux file rather than assumed.

## Building
Building the figures and tables needs the `seqneut-pipeline` conda environment used by
the main pipeline (see the top-level [README.md](../../README.md)). The structure figures
additionally need a `chromium-browser` on `PATH` and network access, since the pages
they render load Mol\* from a CDN. Converting the figures for the manuscript needs
`qpdf`, which makes them byte-reproducible. Typesetting the manuscript needs a TeX
distribution with XeLaTeX; that is a system-level dependency rather than a conda one, and
the rule declares the cluster's `texlive` module, so the build needs `--use-envmodules` to
load it. Run from this directory:

    snakemake -j 1 --use-envmodules

The manuscript can also be typeset by hand without Snakemake, since the figures it
includes are tracked: open [manuscript/preprint.tex](manuscript/preprint.tex), whose magic
comment selects XeLaTeX through `latexmk`, and the PDF appears beside it. In TeXShop that
needs the Latexmk engines activated, which ship inactive; the built-in engines are not
enough, because `biblatex` needs `biber` rather than `bibtex`.
