# Figures for presentations

Versions of the titer charts the main pipeline draws, adapted for talks: the same charts
with the controls and the labeling that are clutter on a slide removed, the strains
carrying a mutation of interest highlighted in place of the recent vaccine strains, and
everything drawn larger.

## Building

Run by hand from this directory, in the `seqneut-pipeline` conda environment the main
pipeline uses:

```
snakemake -j1
```

It reads the pipeline's chart HTMLs under `../../results/`, so the main pipeline must
have been run first. Those charts are not tracked in this repository, and neither are the
figures built here: they are large and regenerable.

The pipeline's docs index links these figures, and the rule that builds it takes them as
inputs that no rule produces, so a pipeline run without them fails at that rule naming
the ones it cannot find. Renaming one, or adding another, means editing the block that
lists them in the top-level [Snakefile](../../Snakefile).

## The figures

[Snakefile](Snakefile) names each figure and the pipeline chart it is built from, and
writes them to `results/`. They are the pipeline's H1N1 median-and-interquartile-range
chart, its individual-sera chart, and that same individual-sera chart cut down to the
example sera named in [config.yml](config.yml).

Each differs from the pipeline's chart in that it has no title or subtitle, no cohort
selection and no cohort faceting (it is drawn over one cohort, configured), and no sliders
selecting sera by their median titer. Its strain-label highlight marks the strains
carrying a configured mutation rather than the recent vaccine strains. Every pixel
dimension is multiplied by a configured scale factor. The age sliders, the tooltips, and
the highlighting on hover are untouched.

The example-sera figure also drops the median across the sera and the dashed line marking
the reference strain's median titer: both summarize whichever sera a chart draws, and a
few examples chosen for how far apart they lie are not there to be read as a summary.

## How a figure is built

A chart written by Altair carries its whole Vega-Lite spec, data included, inside its
HTML. `scripts/presentation_chart.py` reads that spec out, edits it, and writes it back
into a copy of the HTML; it never re-plots from the titer data, so these charts cannot
drift from the pipeline's.

Editing a spec means knowing its shape, so each step checks what it expects to find — that
there is one cohort legend to drop, one readout of the sliders, one layer of median points
— and fails rather than quietly dropping the wrong thing if a chart has changed. A chart
property that is a length in pixels but that the script has never seen stops it as well,
rather than being left unscaled. What each run did is in `logs/`.
