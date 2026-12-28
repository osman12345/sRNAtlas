"""
Submit Job page — user-friendly pipeline configuration and job submission.

Features:
  - Pipeline presets (Quick QC, Standard, Full Analysis)
  - Organism reference profile selection (multi-reference alignment)
  - Interactive sample table with add/remove rows
  - File browser for selecting FASTQ / reference files from mounted volumes
  - Drag-and-drop file upload
  - Novel miRNA backend selection
  - Step-by-step accordion layout
  - Real-time validation feedback
"""

import json

import dash
from dash import html, dcc, callback, Input, Output, State, ALL, ctx, no_update
import dash_bootstrap_components as dbc

from dashboard.components.file_browser import make_file_browser, register_file_browser_callbacks
from dashboard.components.file_upload import make_upload_zone, make_uploaded_file_list
from dashboard.components.confirm_dialog import make_confirm_dialog

dash.register_page(__name__, path="/submit", name="Submit Job", order=1)

# ── Pipeline steps ──────────────────────────────────────────────────────────
PIPELINE_STEPS = [
    {"value": "qc", "label": "Quality Control", "icon": "fa-chart-line",
     "description": "FastQC analysis and read quality assessment"},
    {"value": "trimming", "label": "Adapter Trimming", "icon": "fa-cut",
     "description": "Remove adapter sequences with Cutadapt"},
    {"value": "alignment", "label": "Alignment", "icon": "fa-align-left",
     "description": "Sequential multi-reference alignment (contaminant → miRNA → ncRNA → genome)"},
    {"value": "post_align_qc", "label": "Post-Alignment QC", "icon": "fa-check-double",
     "description": "BAM quality metrics and RNA type distribution"},
    {"value": "counting", "label": "Read Counting", "icon": "fa-calculator",
     "description": "Generate count matrix (per-entry, coordinate, or cluster-based)"},
    {"value": "de", "label": "Differential Expression", "icon": "fa-not-equal",
     "description": "DESeq2 differential expression analysis"},
    {"value": "enrichment", "label": "Functional Enrichment", "icon": "fa-project-diagram",
     "description": "GO and pathway enrichment analysis"},
    {"value": "targets", "label": "Target Prediction", "icon": "fa-crosshairs",
     "description": "miRNA target prediction (psRNATarget/miRanda)"},
    {"value": "isomirs", "label": "isomiR Detection", "icon": "fa-code-branch",
     "description": "Detect and classify isomiR variants (mirGFF3 output)"},
    {"value": "novel_mirna", "label": "Novel miRNA Discovery", "icon": "fa-star",
     "description": "Predict novel miRNAs (miRDeep2/miRDeep-P2/ShortStack/builtin)"},
    {"value": "report", "label": "HTML Report", "icon": "fa-file-alt",
     "description": "Generate comprehensive analysis report"},
]

PRESETS = {
    "quick_qc": {
        "label": "Quick QC",
        "icon": "fa-bolt",
        "color": "info",
        "description": "Quality check only — fast turnaround",
        "steps": ["qc"],
    },
    "standard": {
        "label": "Standard Analysis",
        "icon": "fa-play",
        "color": "primary",
        "description": "QC → Trim → Align → Count → DE → Report",
        "steps": ["qc", "trimming", "alignment", "post_align_qc", "counting", "de", "report"],
    },
    "full": {
        "label": "Full Analysis",
        "icon": "fa-rocket",
        "color": "success",
        "description": "All steps including enrichment, targets, isomiRs, and novel miRNA",
        "steps": [s["value"] for s in PIPELINE_STEPS],
    },
    "custom": {
        "label": "Custom",
        "icon": "fa-sliders-h",
        "color": "secondary",
        "description": "Choose individual steps",
        "steps": [],
    },
}

ORGANISMS = [
    {"label": "Human (Homo sapiens)", "value": "hsapiens"},
    {"label": "Mouse (Mus musculus)", "value": "mmusculus"},
    {"label": "Rat (Rattus norvegicus)", "value": "rnorvegicus"},
    {"label": "Zebrafish (Danio rerio)", "value": "drerio"},
    {"label": "Drosophila melanogaster", "value": "dmelanogaster"},
    {"label": "C. elegans", "value": "celegans"},
    {"label": "Arabidopsis thaliana", "value": "athaliana"},
    {"label": "Rice (Oryza sativa)", "value": "osativa"},
    {"label": "Maize (Zea mays)", "value": "zmays"},
    {"label": "Soybean (Glycine max)", "value": "glycine"},
]

# ── Layout ──────────────────────────────────────────────────────────────────
layout = dbc.Container(
    [
        # Stores
        dcc.Store(id="submit-sample-rows", data=[{"name": "", "path": ""}]),
        dcc.Store(id="submit-selected-preset", data="standard"),
        dcc.Store(id="submit-selected-profile-data", data=None),

        # Header
        dbc.Row(
            [
                dbc.Col(
                    [
                        html.H2(
                            [html.I(className="fas fa-play-circle me-2 text-primary"), "Submit New Job"],
                            className="mb-1",
                        ),
                        html.P("Configure and launch a small RNA analysis pipeline.", className="text-muted"),
                    ],
                ),
            ],
            className="mb-4",
        ),

        # Step 1: Job Name & Preset
        dbc.Card(
            [
                dbc.CardHeader(
                    [html.I(className="fas fa-info-circle me-2"), html.Strong("1. Job Details & Pipeline Preset")],
                ),
                dbc.CardBody(
                    [
                        dbc.Row(
                            [
                                # Job name
                                dbc.Col(
                                    [
                                        dbc.Label("Job Name", html_for="job-name"),
                                        dbc.Input(
                                            id="job-name",
                                            type="text",
                                            placeholder="e.g., miRNA-analysis-batch1",
                                            required=True,
                                        ),
                                        dbc.FormText("A descriptive name to identify this analysis run."),
                                    ],
                                    md=4,
                                ),
                                # Organism
                                dbc.Col(
                                    [
                                        dbc.Label("Organism", html_for="organism-select"),
                                        dbc.Select(
                                            id="organism-select",
                                            options=[{"label": o["label"], "value": o["value"]} for o in ORGANISMS],
                                            value="hsapiens",
                                        ),
                                    ],
                                    md=3,
                                ),
                            ],
                            className="mb-4",
                        ),

                        # Preset cards
                        dbc.Label("Pipeline Preset", className="fw-bold"),
                        dbc.Row(
                            [
                                dbc.Col(
                                    dbc.Card(
                                        dbc.CardBody(
                                            [
                                                html.I(className=f"fas {p['icon']} fa-lg text-{p['color']} mb-2"),
                                                html.H6(p["label"], className="mb-1"),
                                                html.Small(p["description"], className="text-muted"),
                                            ],
                                            className="text-center py-3",
                                        ),
                                        id={"type": "preset-card", "preset": key},
                                        className="h-100 border-2",
                                        style={"cursor": "pointer"},
                                    ),
                                    md=3,
                                )
                                for key, p in PRESETS.items()
                            ],
                            className="g-2",
                        ),
                    ],
                ),
            ],
            className="shadow-sm mb-3",
        ),

        # Step 2: Pipeline Steps (visible when Custom preset or always expandable)
        dbc.Card(
            [
                dbc.CardHeader(
                    [html.I(className="fas fa-list-check me-2"), html.Strong("2. Pipeline Steps")],
                ),
                dbc.CardBody(
                    [
                        html.P("Select which analysis steps to include:", className="text-muted mb-3"),
                        dbc.Row(
                            [
                                dbc.Col(
                                    dbc.Card(
                                        dbc.CardBody(
                                            dbc.Checkbox(
                                                id={"type": "step-check", "step": s["value"]},
                                                label=html.Span(
                                                    [
                                                        html.I(className=f"fas {s['icon']} me-2 text-primary"),
                                                        html.Strong(s["label"]),
                                                        html.Br(),
                                                        html.Small(s["description"], className="text-muted"),
                                                    ],
                                                ),
                                                value=False,
                                                className="m-0",
                                            ),
                                            className="py-2 px-3",
                                        ),
                                        className="h-100",
                                    ),
                                    md=4,
                                    className="mb-2",
                                )
                                for s in PIPELINE_STEPS
                            ],
                        ),
                    ],
                ),
            ],
            className="shadow-sm mb-3",
        ),

        # Step 3: Samples
        dbc.Card(
            [
                dbc.CardHeader(
                    [html.I(className="fas fa-vials me-2"), html.Strong("3. Input Samples")],
                ),
                dbc.CardBody(
                    [
                        # Tab: Browse or Upload
                        dbc.Tabs(
                            [
                                dbc.Tab(
                                    dbc.Container(
                                        [
                                            html.P(
                                                "Select FASTQ files from the data directory mounted in Docker.",
                                                className="text-muted mt-3 mb-3",
                                            ),
                                            # Sample table
                                            html.Div(id="sample-table-container"),
                                            dbc.Button(
                                                [html.I(className="fas fa-plus me-1"), "Add Sample"],
                                                id="add-sample-row-btn",
                                                color="outline-primary",
                                                size="sm",
                                                className="mt-2",
                                            ),
                                        ],
                                        fluid=True,
                                        className="px-0",
                                    ),
                                    label="Browse Server Files",
                                    tab_id="tab-browse",
                                ),
                                dbc.Tab(
                                    dbc.Container(
                                        [
                                            html.P(
                                                "Upload FASTQ files from your computer (files will be staged for analysis).",
                                                className="text-muted mt-3 mb-3",
                                            ),
                                            make_upload_zone("sample", accepted_types="fastq", multiple=True),
                                        ],
                                        fluid=True,
                                        className="px-0",
                                    ),
                                    label="Upload Files",
                                    tab_id="tab-upload",
                                ),
                            ],
                            active_tab="tab-browse",
                            className="mb-2",
                        ),
                    ],
                ),
            ],
            className="shadow-sm mb-3",
        ),

        # Step 4: Reference (now with profile selection)
        dbc.Card(
            [
                dbc.CardHeader(
                    [html.I(className="fas fa-dna me-2"), html.Strong("4. Reference Configuration")],
                ),
                dbc.CardBody(
                    [
                        # Profile-based selection (recommended)
                        dbc.Row(
                            [
                                dbc.Col(
                                    [
                                        dbc.Label(
                                            [
                                                "Organism Reference Profile ",
                                                dbc.Badge("Recommended", color="success", className="ms-1"),
                                            ],
                                        ),
                                        dbc.Select(
                                            id="profile-select",
                                            options=[],
                                            placeholder="Select a profile for multi-reference alignment...",
                                        ),
                                        dbc.FormText(
                                            "Profiles define the full alignment pipeline: "
                                            "contaminant filtering → miRNA → ncRNA → genome. "
                                            "Manage profiles on the References page."
                                        ),
                                    ],
                                    md=6,
                                ),
                                dbc.Col(
                                    html.Div(id="profile-summary", className="mt-2"),
                                    md=6,
                                ),
                            ],
                            className="mb-3",
                        ),

                        html.Hr(),
                        html.P(
                            [
                                html.I(className="fas fa-info-circle me-1 text-muted"),
                                html.Small(
                                    "Or use legacy single-reference mode (for backward compatibility):",
                                    className="text-muted",
                                ),
                            ],
                            className="mb-3",
                        ),

                        dbc.Accordion(
                            [
                                dbc.AccordionItem(
                                    [
                                        dbc.Row(
                                            [
                                                dbc.Col(
                                                    [
                                                        dbc.Label("Use Existing Reference"),
                                                        dbc.Select(
                                                            id="ref-select-existing",
                                                            options=[],
                                                            placeholder="Select a reference...",
                                                        ),
                                                    ],
                                                    md=6,
                                                ),
                                            ],
                                            className="mb-3",
                                        ),
                                        html.P("Or specify reference files manually:", className="text-muted mb-3"),
                                        dbc.Row(
                                            [
                                                dbc.Col(
                                                    [
                                                        dbc.Label("Genome FASTA"),
                                                        make_file_browser("ref-genome", title="Select Reference Genome", filter_type="fasta"),
                                                    ],
                                                    md=6,
                                                ),
                                                dbc.Col(
                                                    [
                                                        dbc.Label("Annotation File (optional)"),
                                                        make_file_browser("ref-annotation", title="Select Annotation File", filter_type="annotation"),
                                                    ],
                                                    md=6,
                                                ),
                                            ],
                                        ),
                                    ],
                                    title="Legacy Single-Reference Mode",
                                ),
                            ],
                            start_collapsed=True,
                        ),
                    ],
                ),
            ],
            className="shadow-sm mb-3",
        ),

        # Step 5: Advanced Settings
        dbc.Card(
            [
                dbc.CardHeader(
                    dbc.Row(
                        [
                            dbc.Col(
                                [html.I(className="fas fa-cogs me-2"), html.Strong("5. Advanced Settings")],
                            ),
                            dbc.Col(
                                html.Small("Optional — sensible defaults are pre-filled", className="text-muted"),
                                width="auto",
                            ),
                        ],
                        align="center",
                        justify="between",
                    ),
                ),
                dbc.CardBody(
                    dbc.Accordion(
                        [
                            dbc.AccordionItem(
                                dbc.Row(
                                    [
                                        dbc.Col([
                                            dbc.Label("Threads"),
                                            dbc.Input(id="setting-threads", type="number", value=8, min=1, max=64),
                                            dbc.FormText("Parallel threads for alignment"),
                                        ], md=3),
                                        dbc.Col([
                                            dbc.Label("Max Mismatches"),
                                            dbc.Input(id="setting-mismatches", type="number", value=1, min=0, max=5),
                                            dbc.FormText("Allowed mismatches in alignment"),
                                        ], md=3),
                                        dbc.Col([
                                            dbc.Label("Seed Length"),
                                            dbc.Input(id="setting-seed-length", type="number", value=18, min=10, max=30),
                                            dbc.FormText("Bowtie seed length"),
                                        ], md=3),
                                        dbc.Col([
                                            dbc.Label("Adapter Sequence"),
                                            dbc.Input(id="setting-adapter", type="text", value="AGATCGGAAGAGCACACGTCT"),
                                            dbc.FormText("Illumina universal adapter"),
                                        ], md=3),
                                    ],
                                ),
                                title="Alignment & Trimming",
                            ),
                            dbc.AccordionItem(
                                dbc.Row(
                                    [
                                        dbc.Col([
                                            dbc.Label("Adjusted p-value Cutoff"),
                                            dbc.Input(id="setting-padj", type="number", value=0.05, min=0, max=1, step=0.01),
                                            dbc.FormText("Significance threshold"),
                                        ], md=4),
                                        dbc.Col([
                                            dbc.Label("Log2 Fold-Change Cutoff"),
                                            dbc.Input(id="setting-lfc", type="number", value=0.585, min=0, step=0.1),
                                            dbc.FormText("Minimum effect size (0.585 ≈ 1.5×)"),
                                        ], md=4),
                                        dbc.Col([
                                            dbc.Label("Min Counts / Sample"),
                                            dbc.Input(id="setting-min-counts", type="number", value=1, min=0),
                                            dbc.FormText("Filter low-count genes"),
                                        ], md=4),
                                    ],
                                ),
                                title="Differential Expression",
                            ),
                            dbc.AccordionItem(
                                dbc.Row(
                                    [
                                        dbc.Col([
                                            dbc.Label("Novel miRNA Backend"),
                                            dbc.Select(
                                                id="setting-novel-backend",
                                                options=[
                                                    {"label": "Auto-detect (recommended)", "value": ""},
                                                    {"label": "miRDeep2 (animals)", "value": "mirdeep2"},
                                                    {"label": "miRDeep-P2 (plants)", "value": "mirdeep_p2"},
                                                    {"label": "ShortStack (universal)", "value": "shortstack"},
                                                    {"label": "Built-in heuristic (fallback)", "value": "builtin"},
                                                ],
                                                value="",
                                            ),
                                            dbc.FormText("Discovery tool for novel miRNA prediction"),
                                        ], md=4),
                                        dbc.Col(
                                            html.Div(id="novel-backend-status", className="mt-4"),
                                            md=8,
                                        ),
                                    ],
                                ),
                                title="Novel miRNA Discovery",
                            ),
                            dbc.AccordionItem(
                                dbc.Row(
                                    [
                                        dbc.Col([
                                            dbc.Label("CPU Cores"),
                                            dbc.Input(id="setting-cores", type="number", value=8, min=1, max=64),
                                            dbc.FormText("Snakemake parallelism"),
                                        ], md=4),
                                        dbc.Col(
                                            dbc.Checklist(
                                                id="setting-flags",
                                                options=[
                                                    {"label": " Use conda environments", "value": "use_conda"},
                                                    {"label": " Stop on first error", "value": "stop_on_error"},
                                                ],
                                                value=["stop_on_error"],
                                                className="mt-4",
                                            ),
                                            md=8,
                                        ),
                                    ],
                                ),
                                title="Execution",
                            ),
                        ],
                        start_collapsed=True,
                    ),
                ),
            ],
            className="shadow-sm mb-4",
        ),

        # Validation summary + Submit
        dbc.Card(
            dbc.CardBody(
                [
                    html.Div(id="submit-validation-summary", className="mb-3"),
                    dbc.Row(
                        [
                            dbc.Col(
                                dbc.Button(
                                    [html.I(className="fas fa-rocket me-2"), "Submit Job"],
                                    id="submit-job-btn",
                                    color="primary",
                                    size="lg",
                                    className="w-100",
                                ),
                                md=4,
                            ),
                        ],
                        justify="center",
                    ),
                    html.Div(id="submit-result", className="mt-3"),
                ],
            ),
            className="shadow-sm mb-4",
        ),
    ],
    fluid=True,
)


# ── Register file browser callbacks ─────────────────────────────────────────
register_file_browser_callbacks("ref-genome")
register_file_browser_callbacks("ref-annotation")


# ── Callbacks ───────────────────────────────────────────────────────────────

@callback(
    [Output({"type": "preset-card", "preset": key}, "className") for key in PRESETS],
    Input("submit-selected-preset", "data"),
)
def highlight_preset(selected):
    """Highlight the selected preset card."""
    classes = []
    for key in PRESETS:
        base = "h-100"
        if key == selected:
            classes.append(f"{base} border-primary border-2 shadow")
        else:
            classes.append(f"{base} border-2")
    return classes


@callback(
    Output("submit-selected-preset", "data"),
    Input({"type": "preset-card", "preset": ALL}, "n_clicks"),
    prevent_initial_call=True,
)
def select_preset(clicks):
    """Handle preset card click."""
    triggered = ctx.triggered_id
    if triggered and hasattr(triggered, "get"):
        return triggered.get("preset", "standard")
    return no_update


@callback(
    [Output({"type": "step-check", "step": s["value"]}, "value") for s in PIPELINE_STEPS],
    Input("submit-selected-preset", "data"),
)
def apply_preset_steps(preset_key):
    """Check/uncheck pipeline step boxes based on selected preset."""
    preset = PRESETS.get(preset_key, {})
    steps = preset.get("steps", [])
    return [s["value"] in steps for s in PIPELINE_STEPS]


@callback(
    Output("sample-table-container", "children"),
    Input("submit-sample-rows", "data"),
)
def render_sample_table(rows):
    """Render the editable sample table."""
    if not rows:
        rows = [{"name": "", "path": ""}]

    table_rows = []
    for i, row in enumerate(rows):
        table_rows.append(
            html.Tr(
                [
                    html.Td(
                        dbc.Input(
                            id={"type": "sample-name-input", "index": i},
                            type="text",
                            placeholder="e.g., control_rep1",
                            value=row.get("name", ""),
                            size="sm",
                        ),
                        style={"width": "30%"},
                    ),
                    html.Td(
                        dbc.InputGroup(
                            [
                                dbc.Input(
                                    id={"type": "sample-path-input", "index": i},
                                    type="text",
                                    placeholder="Path to FASTQ file",
                                    value=row.get("path", ""),
                                    size="sm",
                                ),
                                dbc.Button(
                                    html.I(className="fas fa-folder-open"),
                                    id={"type": "sample-browse-btn", "index": i},
                                    color="outline-primary",
                                    size="sm",
                                ),
                            ],
                            size="sm",
                        ),
                    ),
                    html.Td(
                        dbc.Button(
                            html.I(className="fas fa-times"),
                            id={"type": "remove-sample-btn", "index": i},
                            color="outline-danger",
                            size="sm",
                            disabled=(len(rows) == 1),
                        ),
                        style={"width": "40px"},
                    ),
                ],
            )
        )

    return dbc.Table(
        [
            html.Thead(
                html.Tr([
                    html.Th("Sample Name"),
                    html.Th("FASTQ File Path"),
                    html.Th("", style={"width": "40px"}),
                ])
            ),
            html.Tbody(table_rows),
        ],
        striped=True,
        hover=True,
        responsive=True,
        size="sm",
        className="mb-0",
    )


@callback(
    Output("submit-sample-rows", "data"),
    [
        Input("add-sample-row-btn", "n_clicks"),
        Input({"type": "remove-sample-btn", "index": ALL}, "n_clicks"),
    ],
    State("submit-sample-rows", "data"),
    State({"type": "sample-name-input", "index": ALL}, "value"),
    State({"type": "sample-path-input", "index": ALL}, "value"),
    prevent_initial_call=True,
)
def manage_sample_rows(add_clicks, remove_clicks, current_rows, names, paths):
    """Add or remove sample rows."""
    # Sync current input values into rows
    if names and paths and current_rows:
        for i in range(min(len(current_rows), len(names), len(paths))):
            current_rows[i]["name"] = names[i] or ""
            current_rows[i]["path"] = paths[i] or ""

    triggered = ctx.triggered_id
    if triggered == "add-sample-row-btn":
        current_rows.append({"name": "", "path": ""})
    elif hasattr(triggered, "get") and triggered.get("type") == "remove-sample-btn":
        idx = triggered.get("index", -1)
        if 0 <= idx < len(current_rows) and len(current_rows) > 1:
            current_rows.pop(idx)

    return current_rows


@callback(
    Output("profile-select", "options"),
    Input("organism-select", "value"),
)
def load_profiles(organism):
    """Populate the profile dropdown based on selected organism."""
    from dashboard.api_client import list_profiles

    profiles = list_profiles(organism=organism)
    options = [{"label": "— None (use legacy mode below) —", "value": ""}]
    for p in profiles:
        n_steps = len(p.get("alignment_steps", []))
        label = f"{p['name']} ({n_steps} alignment steps)"
        if p.get("is_builtin"):
            label += " [built-in]"
        options.append({"label": label, "value": p["id"]})
    return options


@callback(
    [Output("profile-summary", "children"), Output("submit-selected-profile-data", "data")],
    Input("profile-select", "value"),
)
def show_profile_summary(profile_id):
    """Show a summary of the selected profile's alignment steps."""
    if not profile_id:
        return html.Div(), None

    from dashboard.api_client import get_profile

    profile = get_profile(profile_id)
    if not profile:
        return dbc.Alert("Failed to load profile.", color="warning", className="py-1 px-2 mb-0"), None

    steps = profile.get("alignment_steps", [])
    if not steps:
        return dbc.Alert("Profile has no alignment steps configured.", color="info", className="py-1 px-2 mb-0"), profile

    step_items = []
    for i, step in enumerate(steps):
        mode_badge = {
            "align_and_count": "success",
            "subtract_only": "warning",
            "count_only": "info",
            "subtract_and_count": "primary",
        }.get(step.get("mode", ""), "secondary")

        step_items.append(
            html.Div(
                [
                    dbc.Badge(f"Step {step.get('order', i + 1)}", color="dark", className="me-1"),
                    html.Strong(step.get("step_id", "?"), className="me-2"),
                    dbc.Badge(step.get("mode", "?"), color=mode_badge, className="me-1"),
                    dbc.Badge(step.get("counting_strategy", "per_entry"), color="outline-dark", className="me-1"),
                ],
                className="mb-1",
            )
        )

    return (
        dbc.Card(
            dbc.CardBody(
                [
                    html.Small([
                        html.Strong(profile.get("name", "")),
                        f" — {len(steps)} alignment steps:",
                    ], className="d-block mb-2"),
                    html.Div(step_items),
                ],
                className="py-2 px-3",
            ),
            className="border-success",
        ),
        profile,
    )


@callback(
    Output("ref-select-existing", "options"),
    Input("ref-select-existing", "id"),  # fires on load
)
def load_references(_):
    """Populate the reference dropdown."""
    from dashboard.api_client import list_references

    refs = list_references()
    options = [{"label": "— None (specify below) —", "value": ""}]
    options += [
        {
            "label": f"{r['name']} ({r.get('organism', '—')})"
                     + (" ✓ indexed" if r.get("index_prefix") else ""),
            "value": r["id"],
        }
        for r in refs
    ]
    return options


@callback(
    Output("novel-backend-status", "children"),
    Input("organism-select", "value"),
)
def show_backend_status(organism):
    """Show which novel miRNA backends are available."""
    from dashboard.api_client import list_novel_mirna_backends

    info = list_novel_mirna_backends(organism=organism)
    backends = info.get("backends", {})
    auto_selected = info.get("auto_selected", "")
    org_type = info.get("organism_type", "unknown")

    if not backends:
        return html.Small("Backend status unavailable", className="text-muted")

    badges = []
    for key, binfo in backends.items():
        is_auto = (binfo.get("name") == auto_selected)
        color = "success" if binfo.get("available") else "secondary"
        text = binfo.get("name", key)
        if is_auto:
            text += " (auto)"
        badges.append(
            dbc.Badge(
                [
                    html.I(className=f"fas fa-{'check' if binfo.get('available') else 'times'} me-1"),
                    text,
                ],
                color=color,
                className="me-1 mb-1",
            )
        )

    return html.Div([
        html.Small(f"Organism type: {org_type}. Available backends:", className="text-muted d-block mb-1"),
        html.Div(badges),
    ])


@callback(
    Output("submit-validation-summary", "children"),
    [
        Input("job-name", "value"),
        Input({"type": "step-check", "step": ALL}, "value"),
        Input("submit-sample-rows", "data"),
        Input("profile-select", "value"),
        Input("ref-select-existing", "value"),
        Input("ref-genome-fb-selected-store", "data"),
    ],
)
def validate_form(name, step_checks, sample_rows, profile_id, ref_existing, ref_genome_files):
    """Show validation feedback before submission."""
    issues = []

    if not name or not name.strip():
        issues.append("Job name is required")

    selected_steps = [
        s["value"] for s, checked in zip(PIPELINE_STEPS, step_checks) if checked
    ]
    if not selected_steps:
        issues.append("Select at least one pipeline step")

    valid_samples = [r for r in (sample_rows or []) if r.get("name") and r.get("path")]
    if not valid_samples:
        issues.append("Add at least one sample with name and file path")

    needs_ref = any(s in selected_steps for s in ["alignment", "counting", "de"])
    has_ref = bool(profile_id) or bool(ref_existing) or bool(ref_genome_files)
    if needs_ref and not has_ref:
        issues.append("Alignment/counting/DE steps require a reference profile or genome")

    if issues:
        return dbc.Alert(
            [
                html.I(className="fas fa-exclamation-triangle me-2"),
                html.Strong("Please fix before submitting: "),
                html.Ul([html.Li(i) for i in issues], className="mb-0 mt-1"),
            ],
            color="warning",
            className="mb-0",
        )

    ref_mode = "profile" if profile_id else ("existing reference" if ref_existing else "manual")
    return dbc.Alert(
        [
            html.I(className="fas fa-check-circle me-2"),
            f"Ready to submit: {len(valid_samples)} sample(s), {len(selected_steps)} step(s), ref: {ref_mode}",
        ],
        color="success",
        className="mb-0",
    )


@callback(
    Output("submit-result", "children"),
    Input("submit-job-btn", "n_clicks"),
    [
        State("job-name", "value"),
        State("organism-select", "value"),
        State({"type": "step-check", "step": ALL}, "value"),
        State("submit-sample-rows", "data"),
        State({"type": "sample-name-input", "index": ALL}, "value"),
        State({"type": "sample-path-input", "index": ALL}, "value"),
        State("profile-select", "value"),
        State("submit-selected-profile-data", "data"),
        State("ref-select-existing", "value"),
        State("ref-genome-fb-selected-store", "data"),
        State("ref-annotation-fb-selected-store", "data"),
        State("setting-threads", "value"),
        State("setting-mismatches", "value"),
        State("setting-seed-length", "value"),
        State("setting-adapter", "value"),
        State("setting-padj", "value"),
        State("setting-lfc", "value"),
        State("setting-min-counts", "value"),
        State("setting-novel-backend", "value"),
        State("setting-cores", "value"),
        State("setting-flags", "value"),
    ],
    prevent_initial_call=True,
)
def submit_job(
    n_clicks, name, organism, step_checks,
    sample_rows, sample_names, sample_paths,
    profile_id, profile_data,
    ref_existing, ref_genome_files, ref_annotation_files,
    threads, mismatches, seed_length, adapter,
    padj, lfc, min_counts, novel_backend, cores, flags,
):
    """Handle job submission."""
    from dashboard.api_client import create_job

    if not name:
        return dbc.Alert("Please enter a job name.", color="warning")

    # Collect selected steps
    selected_steps = [
        s["value"] for s, checked in zip(PIPELINE_STEPS, step_checks) if checked
    ]
    if not selected_steps:
        return dbc.Alert("Please select at least one pipeline step.", color="warning")

    # Build samples dict from latest input values
    samples = {}
    if sample_names and sample_paths:
        for sname, spath in zip(sample_names, sample_paths):
            if sname and spath:
                samples[sname.strip()] = spath.strip()

    if not samples:
        return dbc.Alert("Please add at least one sample with name and file path.", color="warning")

    # Reference configuration
    ref_genome_path = ""
    ref_annotation_path = ""

    # Build pipeline config
    flags = flags or []
    pipeline_config = {
        "steps": selected_steps,
        "samples": samples,
        "organism": organism,
        "cores": cores or 8,
        "use_conda": "use_conda" in flags,
        "stop_on_error": "stop_on_error" in flags,
        "settings": {
            "alignment": {
                "threads": threads or 8,
                "mismatches": mismatches or 1,
                "seed_length": seed_length or 18,
            },
            "trimming": {
                "adapter_sequence": adapter or "AGATCGGAAGAGCACACGTCT",
            },
            "de": {
                "padj_threshold": padj or 0.05,
                "lfc_threshold": lfc or 0.585,
                "min_counts_per_sample": min_counts or 1,
            },
        },
    }

    # Reference: profile takes priority over legacy single-reference
    if profile_id:
        pipeline_config["profile_id"] = profile_id
        # If profile data is available, extract alignment_steps for the pipeline
        if profile_data and profile_data.get("alignment_steps"):
            pipeline_config["alignment_steps"] = profile_data["alignment_steps"]
    elif ref_existing:
        pipeline_config["reference_id"] = ref_existing
    else:
        if ref_genome_files:
            ref_genome_path = ref_genome_files[0] if isinstance(ref_genome_files, list) else ref_genome_files
        if ref_annotation_files:
            ref_annotation_path = ref_annotation_files[0] if isinstance(ref_annotation_files, list) else ref_annotation_files
        pipeline_config["reference"] = {
            "genome_path": ref_genome_path,
            "annotation_path": ref_annotation_path,
        }

    # Novel miRNA backend preference
    if novel_backend:
        pipeline_config["novel_mirna_backend"] = novel_backend

    result = create_job(name, pipeline_config)

    if result:
        return dbc.Alert(
            [
                html.I(className="fas fa-check-circle me-2"),
                f"Job '{name}' submitted successfully! ",
                html.A("View Job →", href=f"/jobs?id={result['id']}", className="alert-link"),
            ],
            color="success",
        )
    else:
        return dbc.Alert(
            "Failed to submit job. Check that the API server is running.",
            color="danger",
        )
