"""Rewrite one of the pipeline's interactive titer charts into a version for talks.

The pipeline's charts embed their whole Vega-Lite spec, data included, in the HTML they
are written to. This pulls that spec out, drops the controls and the labeling that are
clutter in a talk, marks the strains carrying a mutation of interest in place of the
recent vaccine strains, scales every dimension up, and writes the spec back into a copy
of the HTML. Nothing is re-plotted, so these charts cannot drift from the pipeline's.

Each step checks the shape it expects, so a chart that has changed fails here rather than
quietly losing a panel or a filter.
"""

import json
import re
import sys

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

# the Vega-Lite spec Altair embeds in a chart's HTML, captured so that it can be read out
# and written back
SPEC_IN_HTML = re.compile(r"(var spec = )(\{.*?\})(;\n\s*var embedOpt)", re.DOTALL)

# the title of the invisible chart that carries the clickable cohort legend
COHORT_LEGEND_TITLE = "serum cohort (click to select)"

# the part of their names that both sliders selecting sera by median titer share
MEDIAN_SLIDER_LABEL = "serum median titer"

# the fields built by the transforms that exist only to label the cohort facet
FACET_LABEL_FIELDS = {"cohort_n", "n_per_cohort"}

# the field the dashed line marking the reference strain's median titer is drawn at
REFERENCE_LINE_FIELD = "ref_value"

# `tree_annotated_plot` marks the strains its highlight checkbox restyles with a boolean
# column whose name starts with this, in the dataset holding the tree's strain labels
STYLE_COLUMN_PREFIX = "_tap_label_style"

# Properties that are a length in pixels, and so are multiplied by the scale factor.
# `size` is not among them: on a point it is an area and on a line or a rule a stroke
# width, so it is scaled against the mark it belongs to.
LINEAR_PROPERTIES = {
    "continuousHeight",
    "continuousWidth",
    "fontSize",
    "height",
    "labelFontSize",
    "labelPadding",
    "padding",
    "spacing",
    "step",
    "strokeDash",
    "strokeWidth",
    "symbolStrokeWidth",
    "titleFontSize",
    "width",
}

# properties that are a count, an angle, an opacity, or a position in the data's own units
UNSCALED_PROPERTIES = {
    "angle",
    "columns",
    "datum",
    "domain",
    "domainMax",
    "domainMin",
    "fillOpacity",
    "opacity",
    "strokeOpacity",
    "symbolOpacity",
    "titleLimit",
}

# Subtrees holding no pixel dimensions: the chart's own data, and the widgets and the
# parameters they set, whose `min`, `max`, `step`, and `value` are in the units of
# whatever each parameter sets.
SKIPPED_PROPERTIES = {"bind", "data", "datasets", "params"}

# marks whose `size` is an area in square pixels rather than a stroke width
AREA_MARKS = {"circle", "point", "square"}

# encoding channels whose fixed values are a length in pixels, and those whose are not
LINEAR_CHANNELS = {"fontSize", "strokeWidth", "x", "x2", "y", "y2"}
UNSCALED_CHANNELS = {
    "color",
    "detail",
    "fill",
    "fillOpacity",
    "opacity",
    "order",
    "shape",
    "stroke",
    "strokeOpacity",
    "text",
    "tooltip",
}


def read_spec(html_path):
    """The Vega-Lite spec embedded in a chart HTML written by Altair."""
    with open(html_path) as f:
        html = f.read()
    matches = SPEC_IN_HTML.findall(html)
    if len(matches) != 1:
        raise ValueError(
            f"{html_path}: found {len(matches)} embedded specs, expected 1"
        )
    return json.loads(matches[0][1])


def write_spec(html_path, spec, output_path):
    """Write `html_path` to `output_path` with its embedded spec replaced by `spec`."""
    with open(html_path) as f:
        html = f.read()
    rewritten, n = SPEC_IN_HTML.subn(
        lambda m: m.group(1) + json.dumps(spec) + m.group(3), html
    )
    if n != 1:
        raise ValueError(f"{html_path}: replaced {n} embedded specs, expected 1")
    with open(output_path, "w") as f:
        f.write(rewritten)


def mark_type(node):
    """A spec node's mark type, or `None` if it is not a single-mark chart."""
    mark = node.get("mark")
    return mark.get("type") if isinstance(mark, dict) else mark


def mentions(node, names):
    """The `names` that appear anywhere in `node`."""
    text = json.dumps(node)
    return sorted(name for name in names if name in text)


def strain_mutations(label):
    """The mutations a strain's axis label lists (`D.3.1.1:G155E` gives `['G155E']`)."""
    _, _, mutations = label.partition(":")
    return mutations.split(",") if mutations else []


def drop_title(spec):
    """Drop the chart's title, which takes its subtitle with it."""
    if "title" not in spec:
        raise ValueError("chart has no title to drop")
    del spec["title"]


def fix_cohort(spec, cohort):
    """Draw only `cohort`, and drop the legend that selects the cohorts.

    The cohort filter itself stays: it is what keeps a serum belonging to more than one
    cohort from being drawn once per cohort.
    """
    legends = [
        child
        for child in spec["vconcat"]
        if child.get("encoding", {}).get("fill", {}).get("title") == COHORT_LEGEND_TITLE
    ]
    if len(legends) != 1:
        raise ValueError(f"found {len(legends)} cohort legends, expected 1")
    legend = legends[0]
    in_chart = legend["encoding"]["fill"]["scale"]["domain"]
    if cohort not in in_chart:
        raise ValueError(f"no cohort {cohort} in this chart, which has {in_chart}")

    selections = [
        param
        for param in spec["params"]
        if param.get("select", {}).get("fields") == ["cohort"]
    ]
    if len(selections) != 1:
        raise ValueError(f"found {len(selections)} cohort selections, expected 1")
    selection = selections[0]
    selection["value"] = [{"cohort": cohort}]
    del selection["bind"]
    selection["views"] = [view for view in selection["views"] if view != legend["name"]]

    spec["vconcat"] = [child for child in spec["vconcat"] if child is not legend]
    print(f"drawing the {cohort} cohort, of {len(in_chart)} the chart offers")


def drop_median_titer_sliders(spec):
    """Drop the sliders selecting sera by their median titer, and all they drive."""
    sliders = [
        param
        for param in spec["params"]
        if MEDIAN_SLIDER_LABEL in param.get("bind", {}).get("name", "")
    ]
    if len(sliders) != 2:
        raise ValueError(f"found {len(sliders)} median titer sliders, expected 2")
    names = {slider["name"] for slider in sliders}
    spec["params"] = [param for param in spec["params"] if param["name"] not in names]

    readouts = [
        child
        for child in spec["vconcat"]
        if mark_type(child) == "text" and mentions(child, names)
    ]
    if len(readouts) != 1:
        raise ValueError(f"found {len(readouts)} readouts of the sliders, expected 1")
    spec["vconcat"] = [child for child in spec["vconcat"] if child is not readouts[0]]

    dropped = drop_filters(spec, names)
    if dropped != 2:
        raise ValueError(f"dropped {dropped} filters driven by the sliders, expected 2")
    if mentions(spec, names):
        raise ValueError(f"{mentions(spec, names)} is still referred to somewhere")
    print("dropped the median titer sliders, their readout, and the filters they drove")


def drop_filters(node, names):
    """Drop every filter transform in `node` that one of `names` drives."""
    dropped = 0
    if isinstance(node, list):
        for child in node:
            dropped += drop_filters(child, names)
    elif isinstance(node, dict):
        transforms = node.get("transform")
        if isinstance(transforms, list):
            kept = [
                transform
                for transform in transforms
                if not (
                    isinstance(transform.get("filter"), str)
                    and mentions(transform["filter"], names)
                )
            ]
            dropped += len(transforms) - len(kept)
            node["transform"] = kept
        for child in node.values():
            dropped += drop_filters(child, names)
    return dropped


def find_faceted(node):
    """The list holding the faceted chart in `node`, and its index in it."""
    if isinstance(node, dict):
        for child in node.values():
            found = find_faceted(child)
            if found:
                return found
    elif isinstance(node, list):
        for i, child in enumerate(node):
            if isinstance(child, dict) and "facet" in child:
                return (node, i)
            found = find_faceted(child)
            if found:
                return found
    return None


def drop_faceting(spec):
    """Replace the chart's faceted panel with the single panel it draws.

    Returns that panel, which is what the figures restricted to some sera then edit.
    """
    found = find_faceted(spec)
    if not found:
        raise ValueError("chart has no faceted panel")
    container, index = found
    faceted = container[index]
    faceted_on = [facet["field"] for facet in faceted["facet"].values()]
    if faceted_on != ["cohort_n"]:
        raise ValueError(f"chart is faceted on {faceted_on}, expected ['cohort_n']")

    panel = faceted["spec"]
    panel["data"] = faceted["data"]
    panel["transform"] = [
        transform
        for transform in faceted["transform"]
        if not builds_facet_label(transform)
    ]
    container[index] = panel
    if mentions(panel, FACET_LABEL_FIELDS):
        raise ValueError(f"{mentions(panel, FACET_LABEL_FIELDS)} is still referred to")
    print("dropped the cohort faceting, leaving one panel")
    return panel


def builds_facet_label(transform):
    """Whether a transform exists only to build the facet's label."""
    if "calculate" in transform:
        return transform["as"] in FACET_LABEL_FIELDS
    if "joinaggregate" in transform:
        return any(
            agg["as"] in FACET_LABEL_FIELDS for agg in transform["joinaggregate"]
        )
    return False


def highlight_mutation(spec, mutation):
    """Make the strain-label highlight checkbox mark the strains carrying `mutation`.

    The checkbox restyles the labels of the strains flagged by a boolean column of the
    tree's strain labels, so the strains it marks are changed by recomputing that column.
    """
    flagged = {
        name: rows
        for name, rows in spec["datasets"].items()
        if rows and any(column.startswith(STYLE_COLUMN_PREFIX) for column in rows[0])
    }
    if len(flagged) != 1:
        raise ValueError(f"found {len(flagged)} datasets of styled labels, expected 1")
    (rows,) = flagged.values()
    columns = [c for c in rows[0] if c.startswith(STYLE_COLUMN_PREFIX)]
    if len(columns) != 1:
        raise ValueError(f"found {len(columns)} label style columns, expected 1")
    (column,) = columns

    checkboxes = [
        param
        for param in spec["params"]
        if param.get("bind", {}).get("input") == "checkbox"
    ]
    if len(checkboxes) != 1:
        raise ValueError(f"found {len(checkboxes)} checkboxes, expected 1")
    (checkbox,) = checkboxes
    styled = [expr for expr in expressions(spec) if column in expr]
    if not styled or not all(checkbox["name"] in expr for expr in styled):
        raise ValueError(f"{column} is not styled by the checkbox {checkbox['name']}")

    highlighted = {
        row["name"] for row in rows if mutation in strain_mutations(row["name"])
    }
    if not highlighted:
        raise ValueError(f"no strain in this chart carries {mutation}")
    for row in rows:
        row[column] = row["name"] in highlighted
    checkbox["bind"]["name"] = f"highlight strains with {mutation}: "
    print(f"the checkbox highlights {len(highlighted)} of {len(rows)} strains:")
    for strain in sorted(highlighted):
        print(f"  {strain}")


def expressions(node):
    """Every Vega expression in `node`."""
    found = []
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "expr" and isinstance(value, str):
                found.append(value)
            else:
                found.extend(expressions(value))
    elif isinstance(node, list):
        for child in node:
            found.extend(expressions(child))
    return found


def keep_sera(spec, panel, sera, line_opacity):
    """Draw only `sera`, at `line_opacity`, without the lines summarizing a chart's sera.

    The median across the sera, and the line marking the reference strain's median
    titer, both summarize whichever sera the chart draws, which a few examples picked
    for how far apart they lie are not there to be read as.
    """
    drawn = {
        name: rows
        for name, rows in spec["datasets"].items()
        if rows and {"serum", "titer"} <= set(rows[0])
    }
    if len(drawn) != 1:
        raise ValueError(f"found {len(drawn)} datasets of per-serum titers, expected 1")
    (rows,) = drawn.values()
    missing = sorted(set(sera) - {row["serum"] for row in rows})
    if missing:
        raise ValueError(f"{missing} is not drawn by this chart")
    panel["transform"].append({"filter": {"field": "serum", "oneOf": sera}})

    medians = [
        layer
        for layer in panel["layer"]
        if mark_type(layer) == "circle"
        and any(
            agg["op"] == "median"
            for transform in layer.get("transform", [])
            for agg in transform.get("aggregate", [])
        )
    ]
    if len(medians) != 1:
        raise ValueError(f"found {len(medians)} layers of median points, expected 1")

    references = [
        layer
        for layer in panel["layer"]
        if mark_type(layer) == "rule"
        and layer["encoding"]["y"].get("field") == REFERENCE_LINE_FIELD
    ]
    if len(references) != 1:
        raise ValueError(f"found {len(references)} reference lines, expected 1")

    summarized = medians + references
    panel["layer"] = [layer for layer in panel["layer"] if layer not in summarized]

    lines = [layer for layer in panel["layer"] if mark_type(layer) == "line"]
    if len(lines) != 1:
        raise ValueError(f"found {len(lines)} layers of serum lines, expected 1")
    lines[0]["encoding"]["opacity"]["value"] = line_opacity
    print(
        f"drawing {len(sera)} sera at opacity {line_opacity} until hovered over, "
        f"without the median or the reference line"
    )


def is_numbers(value):
    """Whether `value` is a number or a non-empty list of numbers."""
    if isinstance(value, list):
        return bool(value) and all(is_numbers(child) for child in value)
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def scale_power(prop, channel, mark, at):
    """The power of the scale factor `prop` takes, or `None` where it is not scaled."""
    if prop in UNSCALED_PROPERTIES:
        return None
    if prop in LINEAR_PROPERTIES:
        return 1
    if prop == "size" or (prop == "value" and channel == "size"):
        if mark is None:
            raise ValueError(f"{at}: a size belonging to no mark")
        # a size is an area on a point, and a stroke width on a line or a rule
        return 2 if mark in AREA_MARKS else 1
    if prop == "value":
        if channel in LINEAR_CHANNELS:
            return 1
        if channel in UNSCALED_CHANNELS:
            return None
        raise ValueError(f"{at}: do not know whether to scale a value on {channel}")
    raise ValueError(f"{at}: do not know whether to scale {prop}")


def scale_chart(node, scale, mark=None, channel=None, at="spec"):
    """Multiply every pixel dimension in `node` by `scale`, in place."""
    scaled = 0
    if isinstance(node, list):
        for i, child in enumerate(node):
            scaled += scale_chart(child, scale, mark, channel, f"{at}[{i}]")
        return scaled
    if not isinstance(node, dict):
        return scaled
    if "mark" in node:
        mark = mark_type(node)
    for prop, value in node.items():
        where = f"{at}.{prop}"
        if (
            prop in SKIPPED_PROPERTIES
            or value is None
            or isinstance(value, (bool, str))
        ):
            continue
        if prop == "encoding":
            for encoded, encoding in value.items():
                scaled += scale_chart(
                    encoding, scale, mark, encoded, f"{where}.{encoded}"
                )
        elif not is_numbers(value):
            scaled += scale_chart(value, scale, mark, channel, where)
        else:
            power = scale_power(prop, channel, mark, where)
            if power is not None:
                factor = scale**power
                node[prop] = (
                    [round(child * factor, 4) for child in value]
                    if isinstance(value, list)
                    else round(value * factor, 4)
                )
                scaled += 1
    return scaled


spec = read_spec(snakemake.input.chart_html)
drop_title(spec)
fix_cohort(spec, snakemake.params.cohort)
drop_median_titer_sliders(spec)
panel = drop_faceting(spec)
highlight_mutation(spec, snakemake.params.highlight_mutation)

example_sera = snakemake.params.example_sera
if example_sera:
    keep_sera(spec, panel, example_sera["sera"], example_sera["line_opacity"])

scale = snakemake.params.scale
print(f"scaled {scale_chart(spec, scale)} properties by {scale}")
print(f"panel is now {panel['width']} wide by {panel['height']} high")

write_spec(snakemake.input.chart_html, spec, snakemake.output.chart_html)
print(f"wrote {snakemake.output.chart_html}")
