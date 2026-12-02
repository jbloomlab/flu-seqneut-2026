"""Top-level ``snakemake`` file that runs analysis.

The core analysis is done by the `seqneut-pipeline` submodule; the additional analyses
specific to this project are in the `.smk` files in `rules/`, each of which defines the
final outputs it contributes to `rule all`.

"""


configfile: "config.yml"


include: "seqneut-pipeline/seqneut-pipeline.smk"
include: "rules/library_qc.smk"
include: "rules/analyze_titers.smk"
include: "rules/trees.smk"
include: "rules/prot-struct-viz.smk"
include: "rules/reports.smk"


# Charts built by hand outside the pipeline that the docs link, each titled for what it
# shows. They are inputs to `build_docs` and no rule builds them, so the pipeline does not
# run until they have been built; see `non-pipeline_analyses/presentation-figures`.
_presentation_charts = {
    "median and interquartile range of H1N1 titers": "H1N1_median_interquartile_range.html",
    "titers of individual sera against H1N1 strains": "H1N1_individual_sera.html",
    "titers of two example sera, G155E-sensitive and not": "H1N1_individual_sera_G155E_extremes.html",
}

add_htmls_to_docs["Manual plots for presentations"] = {
    "Built by hand with `non-pipeline_analyses/presentation-figures`, not by the pipeline": {
        _title: f"non-pipeline_analyses/presentation-figures/results/{_chart}"
        for (_title, _chart) in _presentation_charts.items()
    }
}


rule all:
    input:
        seqneut_pipeline_outputs,
        library_qc_outputs,
        analyze_titers_outputs,
        trees_outputs,
        prot_struct_viz_outputs,
        reports_outputs,
