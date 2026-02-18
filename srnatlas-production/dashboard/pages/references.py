"""
References & Profiles page — manage reference genomes, annotation files,
and organism alignment profiles.

Tabs:
  1. References — register/delete single reference FASTA/annotation files.
  2. Alignment Profiles — create/view/delete organism alignment profiles
     with ordered alignment steps (built from registered references).
  3. Built-in Templates — browse built-in profile templates for common
     model organisms and create profiles from them.
"""

import dash
from dash import html, dcc, callback, Input, Output, State, ALL, MATCH, no_update, ctx
import dash_bootstrap_components as dbc

from dashboard.components.file_browser import make_file_browser, register_file_browser_callbacks
from dashboard.components.confirm_dialog import make_confirm_dialog

dash.register_page(__name__, path="/references", name="References", order=5)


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
    {"label": "Soybean (Glycine max)", "value": "gmax"},
]


# ═══════════════════════════════════════════════════════════════════
# Mode/strategy badge helpers
# ═══════════════════════════════════════════════════════════════════

MODE_COLORS = {
    "subtract": "secondary",
    "subtract_and_count": "primary",
    "count_only": "success",
}

STRATEGY_COLORS = {
    "none": "light",
    "per_entry": "info",
    "coordinate": "warning",
    "cluster": "danger",
}


def _mode_badge(mode: str) -> dbc.Badge:
    """Create a colored badge for an alignment step mode."""
    return dbc.Badge(
        mode.replace("_", " "),
        color=MODE_COLORS.get(mode, "secondary"),
        className="me-1",
        pill=True,
    )


def _strategy_badge(strategy: str) -> dbc.Badge:
    """Create a colored badge for a counting strategy."""
    return dbc.Badge(
        strategy.replace("_", " "),
        color=STRATEGY_COLORS.get(strategy, "secondary"),
        className="me-1",
        pill=True,
    )


# ═══════════════════════════════════════════════════════════════════
# Layout
# ═══════════════════════════════════════════════════════════════════

layout = dbc.Container(
    [
        # Header
        dbc.Row(
            dbc.Col(
                [
                    html.H2(
                        [html.I(className="fas fa-dna me-2 text-primary"), "Reference & Profile Manager"],
                        className="mb-1",
                    ),
                    html.P(
                        "Manage reference files, alignment profiles, and browse built-in templates.",
                        className="text-muted",
                    ),
                ],
            ),
            className="mb-4",
        ),

        # ── Tabs ──────────────────────────────────────────────────────
        dbc.Tabs(
            [
                # ──────────────── Tab 1: References ────────────────
                dbc.Tab(
                    [
                        # Add reference form
                        dbc.Card(
                            [
                                dbc.CardHeader(
                                    [html.I(className="fas fa-plus-circle me-2"), html.Strong("Add Reference")],
                                ),
                                dbc.CardBody(
                                    [
                                        dbc.Row(
                                            [
                                                dbc.Col([
                                                    dbc.Label("Name"),
                                                    dbc.Input(id="ref-name", type="text", placeholder="e.g., hg38-mirbase"),
                                                ], md=3),
                                                dbc.Col([
                                                    dbc.Label("Organism"),
                                                    dbc.Select(
                                                        id="ref-organism",
                                                        options=[{"label": o["label"], "value": o["value"]} for o in ORGANISMS],
                                                        value="hsapiens",
                                                    ),
                                                ], md=3),
                                            ],
                                            className="mb-3",
                                        ),
                                        dbc.Row(
                                            [
                                                dbc.Col([
                                                    dbc.Label("Genome FASTA"),
                                                    make_file_browser("ref-genome-add", title="Select Genome FASTA", filter_type="fasta"),
                                                ], md=5),
                                                dbc.Col([
                                                    dbc.Label("Annotation (optional)"),
                                                    make_file_browser("ref-anno-add", title="Select Annotation File", filter_type="annotation"),
                                                ], md=5),
                                                dbc.Col(
                                                    dbc.Button(
                                                        [html.I(className="fas fa-plus me-1"), "Add"],
                                                        id="add-ref-btn",
                                                        color="primary",
                                                        className="mt-4 w-100",
                                                    ),
                                                    md=2,
                                                ),
                                            ],
                                        ),
                                        html.Div(id="add-ref-result", className="mt-3"),
                                    ],
                                ),
                            ],
                            className="shadow-sm mb-4",
                        ),

                        # References list
                        dbc.Card(
                            [
                                dbc.CardHeader(
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.H5(
                                                    [html.I(className="fas fa-database me-2"), "Registered References"],
                                                    className="mb-0",
                                                ),
                                            ),
                                            dbc.Col(
                                                dbc.Button(
                                                    [html.I(className="fas fa-sync-alt me-1"), "Refresh"],
                                                    id="refresh-refs-btn",
                                                    color="outline-primary",
                                                    size="sm",
                                                ),
                                                width="auto",
                                            ),
                                        ],
                                        align="center",
                                        justify="between",
                                    ),
                                ),
                                dbc.CardBody(
                                    dbc.Spinner(
                                        html.Div(id="refs-table"),
                                        color="primary",
                                        type="border",
                                        size="sm",
                                    ),
                                ),
                            ],
                            className="shadow-sm",
                        ),

                        # Confirmation dialog
                        make_confirm_dialog(
                            "delete-ref",
                            "Delete Reference",
                            "Are you sure you want to delete this reference? Existing jobs using it will not be affected.",
                        ),
                    ],
                    label="References",
                    tab_id="tab-references",
                    className="pt-3",
                ),

                # ──────────────── Tab 2: Alignment Profiles ────────────────
                dbc.Tab(
                    [
                        # Profile listing
                        dbc.Card(
                            [
                                dbc.CardHeader(
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.H5(
                                                    [html.I(className="fas fa-layer-group me-2"), "Alignment Profiles"],
                                                    className="mb-0",
                                                ),
                                            ),
                                            dbc.Col(
                                                [
                                                    dbc.Select(
                                                        id="profile-organism-filter",
                                                        options=[{"label": "All organisms", "value": ""}]
                                                        + [{"label": o["label"], "value": o["value"]} for o in ORGANISMS],
                                                        value="",
                                                        className="d-inline-block",
                                                        style={"width": "200px"},
                                                    ),
                                                    dbc.Button(
                                                        [html.I(className="fas fa-sync-alt me-1"), "Refresh"],
                                                        id="refresh-profiles-btn",
                                                        color="outline-primary",
                                                        size="sm",
                                                        className="ms-2",
                                                    ),
                                                ],
                                                width="auto",
                                                className="d-flex align-items-center",
                                            ),
                                        ],
                                        align="center",
                                        justify="between",
                                    ),
                                ),
                                dbc.CardBody(
                                    dbc.Spinner(
                                        html.Div(id="profiles-table"),
                                        color="primary",
                                        type="border",
                                        size="sm",
                                    ),
                                ),
                            ],
                            className="shadow-sm mb-4",
                        ),

                        # Profile detail viewer
                        dbc.Card(
                            [
                                dbc.CardHeader(
                                    [html.I(className="fas fa-search me-2"), html.Strong("Profile Details")],
                                ),
                                dbc.CardBody(
                                    html.Div(
                                        id="profile-detail-view",
                                        children=[
                                            html.P(
                                                "Select a profile above to view its alignment steps.",
                                                className="text-muted text-center py-3",
                                            ),
                                        ],
                                    ),
                                ),
                            ],
                            className="shadow-sm",
                        ),

                        # Store for selected profile ID
                        dcc.Store(id="selected-profile-id"),

                        # Confirmation dialog for profile deletion
                        make_confirm_dialog(
                            "delete-profile",
                            "Delete Profile",
                            "Are you sure you want to delete this alignment profile? Existing jobs using it will not be affected.",
                        ),
                    ],
                    label="Alignment Profiles",
                    tab_id="tab-profiles",
                    className="pt-3",
                ),

                # ──────────────── Tab 3: Built-in Templates ────────────────
                dbc.Tab(
                    [
                        dbc.Card(
                            [
                                dbc.CardHeader(
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.H5(
                                                    [html.I(className="fas fa-book me-2"), "Built-in Templates"],
                                                    className="mb-0",
                                                ),
                                            ),
                                            dbc.Col(
                                                dbc.Select(
                                                    id="template-organism-filter",
                                                    options=[{"label": "All organisms", "value": ""}]
                                                    + [{"label": o["label"], "value": o["value"]} for o in ORGANISMS],
                                                    value="",
                                                    style={"width": "200px"},
                                                ),
                                                width="auto",
                                            ),
                                        ],
                                        align="center",
                                        justify="between",
                                    ),
                                ),
                                dbc.CardBody(
                                    dbc.Spinner(
                                        html.Div(id="templates-list"),
                                        color="primary",
                                        type="border",
                                        size="sm",
                                    ),
                                ),
                            ],
                            className="shadow-sm mb-4",
                        ),

                        # Template detail / step viewer
                        dbc.Card(
                            [
                                dbc.CardHeader(
                                    [html.I(className="fas fa-list-ol me-2"), html.Strong("Template Steps")],
                                ),
                                dbc.CardBody(
                                    html.Div(
                                        id="template-detail-view",
                                        children=[
                                            html.P(
                                                "Select a template above to view its alignment step definitions.",
                                                className="text-muted text-center py-3",
                                            ),
                                        ],
                                    ),
                                ),
                            ],
                            className="shadow-sm",
                        ),

                        # Store for selected template name
                        dcc.Store(id="selected-template-name"),

                        # Alert area for template actions
                        html.Div(id="template-action-result", className="mt-3"),
                    ],
                    label="Built-in Templates",
                    tab_id="tab-templates",
                    className="pt-3",
                ),
            ],
            id="ref-tabs",
            active_tab="tab-references",
        ),
    ],
    fluid=True,
)

# Register file browser callbacks
register_file_browser_callbacks("ref-genome-add")
register_file_browser_callbacks("ref-anno-add")


# ═══════════════════════════════════════════════════════════════════
# Tab 1: References callbacks
# ═══════════════════════════════════════════════════════════════════


@callback(
    Output("refs-table", "children"),
    [Input("refresh-refs-btn", "n_clicks"), Input("add-ref-result", "children")],
)
def update_refs_table(n, _):
    """Refresh references table."""
    from dashboard.api_client import list_references

    refs = list_references()

    if not refs:
        return html.Div(
            [
                html.I(className="fas fa-dna fa-3x text-muted mb-3"),
                html.P("No references registered yet.", className="text-muted mb-1"),
                html.P("Add a genome FASTA and optional annotation above.", className="text-muted small"),
            ],
            className="text-center py-4",
        )

    rows = [
        html.Tr(
            [
                html.Td(html.Strong(r.get("name", "—"))),
                html.Td(r.get("organism", "—")),
                html.Td(
                    dbc.Badge(
                        r.get("reference_type", "custom").replace("_", " "),
                        color="info",
                        className="px-2 py-1",
                    )
                ),
                html.Td(
                    html.Code(
                        r.get("fasta_path", r.get("genome_path", "—")),
                        className="text-truncate d-inline-block",
                        style={"maxWidth": "250px"},
                    )
                ),
                html.Td(
                    dbc.Badge(
                        [html.I(className="fas fa-check me-1"), "Indexed"] if r.get("index_prefix")
                        else [html.I(className="fas fa-clock me-1"), "Not indexed"],
                        color="success" if r.get("index_prefix") else "warning",
                        className="px-2 py-1",
                    )
                ),
                html.Td(
                    dbc.ButtonGroup(
                        [
                            dbc.Button(
                                [html.I(className="fas fa-hammer me-1"), "Build Index"],
                                id={"type": "build-index", "id": r["id"]},
                                color="outline-primary",
                                size="sm",
                                disabled=bool(r.get("index_prefix")),
                            ),
                            dbc.Button(
                                html.I(className="fas fa-trash"),
                                id={"type": "delete-ref", "id": r["id"]},
                                color="outline-danger",
                                size="sm",
                            ),
                        ],
                        size="sm",
                    )
                ),
            ]
        )
        for r in refs
    ]

    return dbc.Table(
        [
            html.Thead(
                html.Tr([
                    html.Th("Name"),
                    html.Th("Organism"),
                    html.Th("Type"),
                    html.Th("FASTA Path"),
                    html.Th("Status"),
                    html.Th("Actions"),
                ]),
                className="table-light",
            ),
            html.Tbody(rows),
        ],
        striped=True,
        hover=True,
        responsive=True,
    )


@callback(
    Output("add-ref-result", "children"),
    Input("add-ref-btn", "n_clicks"),
    [
        State("ref-name", "value"),
        State("ref-organism", "value"),
        State("ref-genome-add-fb-selected-store", "data"),
        State("ref-anno-add-fb-selected-store", "data"),
    ],
    prevent_initial_call=True,
)
def add_reference(n, name, organism, genome_files, anno_files):
    """Add a new reference."""
    if not name:
        return dbc.Alert("Please provide a reference name.", color="warning", duration=3000)

    genome_path = ""
    if genome_files and isinstance(genome_files, list) and len(genome_files) > 0:
        genome_path = genome_files[0]
    if not genome_path:
        return dbc.Alert("Please select a genome FASTA file.", color="warning", duration=3000)

    annotation_path = ""
    if anno_files and isinstance(anno_files, list) and len(anno_files) > 0:
        annotation_path = anno_files[0]

    from dashboard.api_client import create_reference

    result = create_reference(name, organism, genome_path, annotation_path)
    if result:
        return dbc.Alert(
            [html.I(className="fas fa-check-circle me-2"), f"Reference '{name}' created successfully."],
            color="success",
            duration=3000,
        )
    return dbc.Alert("Failed to create reference.", color="danger", duration=3000)


# ═══════════════════════════════════════════════════════════════════
# Tab 2: Alignment Profiles callbacks
# ═══════════════════════════════════════════════════════════════════


@callback(
    Output("profiles-table", "children"),
    [
        Input("refresh-profiles-btn", "n_clicks"),
        Input("profile-organism-filter", "value"),
    ],
)
def update_profiles_table(n, organism_filter):
    """Refresh alignment profiles table."""
    from dashboard.api_client import list_profiles

    profiles = list_profiles(organism=organism_filter or None)

    if not profiles:
        return html.Div(
            [
                html.I(className="fas fa-layer-group fa-3x text-muted mb-3"),
                html.P("No alignment profiles found.", className="text-muted mb-1"),
                html.P(
                    "Create a profile from the Built-in Templates tab, or build one manually.",
                    className="text-muted small",
                ),
            ],
            className="text-center py-4",
        )

    rows = []
    for p in profiles:
        step_count = len(p.get("steps", []))
        is_builtin = p.get("is_builtin", False)

        rows.append(
            html.Tr(
                [
                    html.Td(
                        [
                            html.Strong(p.get("name", "—")),
                            dbc.Badge("built-in", color="info", className="ms-2", pill=True)
                            if is_builtin else None,
                        ]
                    ),
                    html.Td(p.get("organism", "—")),
                    html.Td(
                        html.Small(p.get("description", "—"), className="text-muted"),
                        style={"maxWidth": "350px"},
                    ),
                    html.Td(
                        dbc.Badge(f"{step_count} steps", color="primary", className="px-2 py-1"),
                    ),
                    html.Td(
                        dbc.ButtonGroup(
                            [
                                dbc.Button(
                                    [html.I(className="fas fa-eye me-1"), "View"],
                                    id={"type": "view-profile", "id": str(p["id"])},
                                    color="outline-primary",
                                    size="sm",
                                ),
                                dbc.Button(
                                    html.I(className="fas fa-trash"),
                                    id={"type": "delete-profile-btn", "id": str(p["id"])},
                                    color="outline-danger",
                                    size="sm",
                                    disabled=is_builtin,
                                ),
                            ],
                            size="sm",
                        )
                    ),
                ]
            )
        )

    return dbc.Table(
        [
            html.Thead(
                html.Tr([
                    html.Th("Name"),
                    html.Th("Organism"),
                    html.Th("Description"),
                    html.Th("Steps"),
                    html.Th("Actions"),
                ]),
                className="table-light",
            ),
            html.Tbody(rows),
        ],
        striped=True,
        hover=True,
        responsive=True,
    )


@callback(
    [Output("profile-detail-view", "children"), Output("selected-profile-id", "data")],
    Input({"type": "view-profile", "id": ALL}, "n_clicks"),
    prevent_initial_call=True,
)
def view_profile_detail(n_clicks_list):
    """Show alignment step details for a selected profile."""
    if not any(n_clicks_list):
        return no_update, no_update

    triggered = ctx.triggered_id
    if not triggered:
        return no_update, no_update

    profile_id = triggered["id"]

    from dashboard.api_client import get_profile

    profile = get_profile(profile_id)
    if not profile:
        return dbc.Alert("Failed to load profile details.", color="danger"), None

    steps = profile.get("steps", [])
    if not steps:
        return html.P("This profile has no alignment steps configured.", className="text-muted"), profile_id

    # Sort steps by priority
    steps_sorted = sorted(steps, key=lambda s: s.get("priority", 0))

    # Build step visualization
    step_items = []
    for i, step in enumerate(steps_sorted):
        step_id = step.get("step_id", "unknown")
        mode = step.get("mode", "subtract_and_count")
        strategy = step.get("counting_strategy", "per_entry")
        mismatches = step.get("mismatches", 0)
        max_alns = step.get("max_alignments", 10)
        ref_id = step.get("reference_id", "")
        pass_label = step.get("pass_label", "")

        # Icon based on step type
        if "contaminant" in step_id:
            icon = "fas fa-filter"
            icon_color = "text-warning"
        elif "mirna" in step_id:
            icon = "fas fa-dna"
            icon_color = "text-success"
        elif "pirna" in step_id:
            icon = "fas fa-dna"
            icon_color = "text-info"
        elif "ncrna" in step_id:
            icon = "fas fa-project-diagram"
            icon_color = "text-primary"
        elif "genome" in step_id:
            icon = "fas fa-globe"
            icon_color = "text-danger"
        else:
            icon = "fas fa-circle"
            icon_color = "text-secondary"

        step_items.append(
            dbc.ListGroupItem(
                [
                    dbc.Row(
                        [
                            dbc.Col(
                                [
                                    html.Span(
                                        f"{i + 1}",
                                        className="badge bg-dark rounded-circle me-2",
                                        style={"width": "24px", "height": "24px", "lineHeight": "18px", "display": "inline-block", "textAlign": "center"},
                                    ),
                                    html.I(className=f"{icon} {icon_color} me-2"),
                                    html.Strong(step_id),
                                    html.Span(f" ({pass_label})", className="text-muted ms-1") if pass_label else None,
                                ],
                                md=4,
                            ),
                            dbc.Col(
                                [
                                    _mode_badge(mode),
                                    _strategy_badge(strategy),
                                ],
                                md=3,
                            ),
                            dbc.Col(
                                html.Small(
                                    f"mm={mismatches}  max_aln={max_alns}",
                                    className="text-muted font-monospace",
                                ),
                                md=3,
                            ),
                            dbc.Col(
                                html.Small(
                                    str(ref_id)[:8] + "..." if ref_id else "—",
                                    className="text-muted",
                                    title=str(ref_id),
                                ),
                                md=2,
                            ),
                        ],
                        align="center",
                    ),
                ],
                className="py-2",
            )
        )

        # Arrow connector between steps (except last)
        if i < len(steps_sorted) - 1:
            step_items.append(
                html.Div(
                    html.I(className="fas fa-arrow-down text-muted"),
                    className="text-center py-1",
                )
            )

    return (
        [
            html.H6(
                [
                    html.I(className="fas fa-layer-group me-2"),
                    profile.get("name", "Profile"),
                    html.Small(f" — {profile.get('organism', '')}", className="text-muted ms-1"),
                ],
                className="mb-3",
            ),
            html.P(profile.get("description", ""), className="text-muted small mb-3"),
            dbc.ListGroup(step_items, flush=True),
        ],
        profile_id,
    )


@callback(
    Output("profiles-table", "children", allow_duplicate=True),
    Input({"type": "delete-profile-btn", "id": ALL}, "n_clicks"),
    prevent_initial_call=True,
)
def delete_profile_action(n_clicks_list):
    """Delete a profile when the trash button is clicked."""
    if not any(n_clicks_list):
        return no_update

    triggered = ctx.triggered_id
    if not triggered:
        return no_update

    profile_id = triggered["id"]

    from dashboard.api_client import delete_profile, list_profiles

    delete_profile(profile_id)

    # Re-render the profiles table
    profiles = list_profiles()

    if not profiles:
        return html.Div(
            [
                html.I(className="fas fa-layer-group fa-3x text-muted mb-3"),
                html.P("No alignment profiles found.", className="text-muted mb-1"),
            ],
            className="text-center py-4",
        )

    # Rebuild rows (same logic as update_profiles_table)
    rows = []
    for p in profiles:
        step_count = len(p.get("steps", []))
        is_builtin = p.get("is_builtin", False)
        rows.append(
            html.Tr(
                [
                    html.Td(
                        [
                            html.Strong(p.get("name", "—")),
                            dbc.Badge("built-in", color="info", className="ms-2", pill=True)
                            if is_builtin else None,
                        ]
                    ),
                    html.Td(p.get("organism", "—")),
                    html.Td(
                        html.Small(p.get("description", "—"), className="text-muted"),
                        style={"maxWidth": "350px"},
                    ),
                    html.Td(
                        dbc.Badge(f"{step_count} steps", color="primary", className="px-2 py-1"),
                    ),
                    html.Td(
                        dbc.ButtonGroup(
                            [
                                dbc.Button(
                                    [html.I(className="fas fa-eye me-1"), "View"],
                                    id={"type": "view-profile", "id": str(p["id"])},
                                    color="outline-primary",
                                    size="sm",
                                ),
                                dbc.Button(
                                    html.I(className="fas fa-trash"),
                                    id={"type": "delete-profile-btn", "id": str(p["id"])},
                                    color="outline-danger",
                                    size="sm",
                                    disabled=is_builtin,
                                ),
                            ],
                            size="sm",
                        )
                    ),
                ]
            )
        )

    return dbc.Table(
        [
            html.Thead(
                html.Tr([
                    html.Th("Name"),
                    html.Th("Organism"),
                    html.Th("Description"),
                    html.Th("Steps"),
                    html.Th("Actions"),
                ]),
                className="table-light",
            ),
            html.Tbody(rows),
        ],
        striped=True,
        hover=True,
        responsive=True,
    )


# ═══════════════════════════════════════════════════════════════════
# Tab 3: Built-in Templates callbacks
# ═══════════════════════════════════════════════════════════════════


@callback(
    Output("templates-list", "children"),
    [Input("template-organism-filter", "value")],
)
def update_templates_list(organism_filter):
    """Render built-in profile templates."""
    from dashboard.api_client import list_profile_templates

    templates = list_profile_templates(organism=organism_filter or None)

    if not templates:
        return html.Div(
            [
                html.I(className="fas fa-book fa-3x text-muted mb-3"),
                html.P("No built-in templates found for this organism.", className="text-muted mb-1"),
            ],
            className="text-center py-4",
        )

    cards = []
    for t in templates:
        name = t.get("name", "unknown")
        organism = t.get("organism", "—")
        description = t.get("description", "")
        step_count = t.get("step_count", 0)
        refs_needed = t.get("references_needed", [])

        # Build references needed list
        ref_badges = []
        for ref in refs_needed:
            source = ref.get("source", "")
            ref_type = ref.get("type", "")
            ref_badges.append(
                dbc.Badge(
                    [html.I(className="fas fa-download me-1"), f"{source} ({ref_type})"],
                    color="outline-secondary",
                    className="me-1 mb-1",
                )
            )

        # Determine organism icon
        organism_label = organism
        for o in ORGANISMS:
            if o["value"] == organism:
                organism_label = o["label"]
                break

        cards.append(
            dbc.Card(
                [
                    dbc.CardBody(
                        [
                            dbc.Row(
                                [
                                    dbc.Col(
                                        [
                                            html.H6(
                                                [
                                                    html.I(className="fas fa-book text-primary me-2"),
                                                    name,
                                                ],
                                                className="mb-1",
                                            ),
                                            dbc.Badge(organism_label, color="secondary", className="mb-2"),
                                        ],
                                        md=3,
                                    ),
                                    dbc.Col(
                                        [
                                            html.P(description, className="text-muted small mb-2"),
                                            html.Div(
                                                [
                                                    html.Small("References needed: ", className="text-muted fw-bold"),
                                                    html.Div(ref_badges, className="d-inline"),
                                                ],
                                                className="mb-1",
                                            ),
                                        ],
                                        md=7,
                                    ),
                                    dbc.Col(
                                        [
                                            dbc.Badge(f"{step_count} steps", color="primary", className="mb-2 d-block"),
                                            dbc.Button(
                                                [html.I(className="fas fa-eye me-1"), "View Steps"],
                                                id={"type": "view-template", "id": name},
                                                color="outline-primary",
                                                size="sm",
                                                className="w-100",
                                            ),
                                        ],
                                        md=2,
                                        className="text-center",
                                    ),
                                ],
                                align="center",
                            ),
                        ],
                    ),
                ],
                className="mb-2 shadow-sm",
            )
        )

    return html.Div(cards)


@callback(
    [Output("template-detail-view", "children"), Output("selected-template-name", "data")],
    Input({"type": "view-template", "id": ALL}, "n_clicks"),
    prevent_initial_call=True,
)
def view_template_detail(n_clicks_list):
    """Show step definitions for a selected template."""
    if not any(n_clicks_list):
        return no_update, no_update

    triggered = ctx.triggered_id
    if not triggered:
        return no_update, no_update

    template_name = triggered["id"]

    from dashboard.api_client import get_profile_template

    template = get_profile_template(template_name)
    if not template:
        return dbc.Alert("Failed to load template details.", color="danger"), None

    steps = template.get("steps", [])
    refs_needed = template.get("references_needed", [])

    # Sort steps by priority
    steps_sorted = sorted(steps, key=lambda s: s.get("priority", 0))

    # Build step visualization
    step_items = []
    for i, step in enumerate(steps_sorted):
        step_id = step.get("step_id", "unknown")
        ref_key = step.get("reference_key", "")
        mode = step.get("mode", "subtract_and_count")
        strategy = step.get("counting_strategy", "per_entry")
        mismatches = step.get("mismatches", 0)
        max_alns = step.get("max_alignments", 10)
        pass_label = step.get("pass_label", "")
        best_mode = step.get("best_mode", False)
        strata = step.get("strata", False)

        # Find reference info
        ref_info = ""
        for ref in refs_needed:
            if ref.get("step_ref") == ref_key:
                ref_info = f"{ref.get('source', '')} — {ref.get('description', '')}"
                break

        # Icon based on step type
        if "contaminant" in step_id:
            icon = "fas fa-filter"
            icon_color = "text-warning"
        elif "mirna" in step_id:
            icon = "fas fa-dna"
            icon_color = "text-success"
        elif "pirna" in step_id:
            icon = "fas fa-dna"
            icon_color = "text-info"
        elif "ncrna" in step_id:
            icon = "fas fa-project-diagram"
            icon_color = "text-primary"
        elif "genome" in step_id:
            icon = "fas fa-globe"
            icon_color = "text-danger"
        else:
            icon = "fas fa-circle"
            icon_color = "text-secondary"

        step_items.append(
            dbc.ListGroupItem(
                [
                    dbc.Row(
                        [
                            dbc.Col(
                                [
                                    html.Span(
                                        f"{i + 1}",
                                        className="badge bg-dark rounded-circle me-2",
                                        style={
                                            "width": "24px", "height": "24px",
                                            "lineHeight": "18px", "display": "inline-block",
                                            "textAlign": "center",
                                        },
                                    ),
                                    html.I(className=f"{icon} {icon_color} me-2"),
                                    html.Strong(step_id),
                                    html.Span(f" ({pass_label})", className="text-muted ms-1") if pass_label else None,
                                ],
                                md=3,
                            ),
                            dbc.Col(
                                [
                                    _mode_badge(mode),
                                    _strategy_badge(strategy),
                                    dbc.Badge("best", color="dark", className="me-1", pill=True) if best_mode else None,
                                    dbc.Badge("strata", color="dark", className="me-1", pill=True) if strata else None,
                                ],
                                md=3,
                            ),
                            dbc.Col(
                                html.Small(
                                    f"mm={mismatches}  max_aln={max_alns}",
                                    className="text-muted font-monospace",
                                ),
                                md=2,
                            ),
                            dbc.Col(
                                html.Small(ref_info, className="text-muted") if ref_info else html.Small("—", className="text-muted"),
                                md=4,
                            ),
                        ],
                        align="center",
                    ),
                ],
                className="py-2",
            )
        )

        # Arrow connector between steps (except last)
        if i < len(steps_sorted) - 1:
            step_items.append(
                html.Div(
                    html.I(className="fas fa-arrow-down text-muted"),
                    className="text-center py-1",
                )
            )

    return (
        [
            html.H6(
                [
                    html.I(className="fas fa-book text-primary me-2"),
                    template.get("name", "Template"),
                    html.Small(f" — {template.get('organism', '')}", className="text-muted ms-1"),
                ],
                className="mb-2",
            ),
            html.P(template.get("description", ""), className="text-muted small mb-3"),
            dbc.ListGroup(step_items, flush=True),
            html.Hr(className="my-3"),
            html.Small(
                [
                    html.I(className="fas fa-info-circle me-1"),
                    "To use this template, first download the required references in the References tab, ",
                    "then create a profile via the API with the template's step definitions.",
                ],
                className="text-muted",
            ),
        ],
        template_name,
    )
