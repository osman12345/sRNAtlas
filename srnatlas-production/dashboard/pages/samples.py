"""
Sample Manager page — upload, browse, and manage sample FASTQ files.

Improved UX: file browser integration, drag-and-drop upload, card-based listing,
confirmation dialog for deletion, and better empty states.
"""

import dash
from dash import html, dcc, callback, Input, Output, State
import dash_bootstrap_components as dbc

from dashboard.components.file_browser import make_file_browser, register_file_browser_callbacks
from dashboard.components.file_upload import make_upload_zone
from dashboard.components.confirm_dialog import make_confirm_dialog

dash.register_page(__name__, path="/samples", name="Samples", order=4)


layout = dbc.Container(
    [
        # Header
        dbc.Row(
            [
                dbc.Col(
                    [
                        html.H2(
                            [html.I(className="fas fa-vials me-2 text-primary"), "Sample Manager"],
                            className="mb-1",
                        ),
                        html.P("Upload and manage FASTQ sample files for analysis.", className="text-muted"),
                    ],
                ),
            ],
            className="mb-4",
        ),

        # Add sample section
        dbc.Card(
            [
                dbc.CardHeader(
                    [html.I(className="fas fa-plus-circle me-2"), html.Strong("Add Sample")],
                ),
                dbc.CardBody(
                    [
                        dbc.Tabs(
                            [
                                # Tab 1: Browse server files
                                dbc.Tab(
                                    dbc.Container(
                                        [
                                            html.P("Select a FASTQ file from the mounted data directory.", className="text-muted mt-3 mb-3"),
                                            dbc.Row(
                                                [
                                                    dbc.Col(
                                                        [
                                                            dbc.Label("Sample Name"),
                                                            dbc.Input(id="sample-name", type="text", placeholder="e.g., control_rep1"),
                                                        ],
                                                        md=4,
                                                    ),
                                                    dbc.Col(
                                                        [
                                                            dbc.Label("FASTQ File"),
                                                            make_file_browser("sample-fastq", title="Select FASTQ File", filter_type="fastq"),
                                                        ],
                                                        md=5,
                                                    ),
                                                    dbc.Col(
                                                        dbc.Button(
                                                            [html.I(className="fas fa-plus me-1"), "Add Sample"],
                                                            id="add-sample-btn",
                                                            color="primary",
                                                            className="mt-4 w-100",
                                                        ),
                                                        md=3,
                                                    ),
                                                ],
                                            ),
                                        ],
                                        fluid=True,
                                        className="px-0",
                                    ),
                                    label="Browse Server Files",
                                    tab_id="tab-browse-samples",
                                ),
                                # Tab 2: Upload
                                dbc.Tab(
                                    dbc.Container(
                                        [
                                            html.P("Upload FASTQ files from your computer.", className="text-muted mt-3 mb-3"),
                                            make_upload_zone("sample-upload", accepted_types="fastq", multiple=True),
                                        ],
                                        fluid=True,
                                        className="px-0",
                                    ),
                                    label="Upload Files",
                                    tab_id="tab-upload-samples",
                                ),
                            ],
                            active_tab="tab-browse-samples",
                        ),
                        html.Div(id="add-sample-result", className="mt-3"),
                    ],
                ),
            ],
            className="shadow-sm mb-4",
        ),

        # Samples list
        dbc.Card(
            [
                dbc.CardHeader(
                    dbc.Row(
                        [
                            dbc.Col(
                                html.H5(
                                    [html.I(className="fas fa-list me-2"), "Registered Samples"],
                                    className="mb-0",
                                ),
                            ),
                            dbc.Col(
                                dbc.Button(
                                    [html.I(className="fas fa-sync-alt me-1"), "Refresh"],
                                    id="refresh-samples-btn",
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
                        html.Div(id="samples-table"),
                        color="primary",
                        type="border",
                        size="sm",
                    ),
                ),
            ],
            className="shadow-sm",
        ),

        # Confirmation dialog
        make_confirm_dialog("delete-sample", "Delete Sample", "Are you sure you want to delete this sample? This cannot be undone."),
    ],
    fluid=True,
)

# Register file browser callbacks
register_file_browser_callbacks("sample-fastq")


@callback(
    Output("samples-table", "children"),
    [Input("refresh-samples-btn", "n_clicks"), Input("add-sample-result", "children")],
)
def update_samples_table(n, _):
    """Refresh samples list."""
    from dashboard.api_client import list_samples

    samples = list_samples(limit=100)

    if not samples:
        return html.Div(
            [
                html.I(className="fas fa-vials fa-3x text-muted mb-3"),
                html.P("No samples registered yet.", className="text-muted mb-1"),
                html.P("Use the form above to add samples from the server or upload new files.", className="text-muted small"),
            ],
            className="text-center py-4",
        )

    rows = [
        html.Tr(
            [
                html.Td(html.Strong(s.get("name", "—"))),
                html.Td(
                    html.Code(
                        s.get("fastq_path", "—"),
                        className="text-truncate d-inline-block",
                        style={"maxWidth": "400px"},
                    )
                ),
                html.Td(s.get("created_at", "—")[:10] if s.get("created_at") else "—"),
                html.Td(
                    dbc.Button(
                        [html.I(className="fas fa-trash")],
                        color="outline-danger",
                        size="sm",
                        id={"type": "delete-sample", "id": s["id"]},
                    ),
                ),
            ],
        )
        for s in samples
    ]

    return dbc.Table(
        [
            html.Thead(
                html.Tr([html.Th("Name"), html.Th("FASTQ Path"), html.Th("Created"), html.Th("")]),
                className="table-light",
            ),
            html.Tbody(rows),
        ],
        striped=True,
        hover=True,
        responsive=True,
    )


@callback(
    Output("add-sample-result", "children"),
    Input("add-sample-btn", "n_clicks"),
    [
        State("sample-name", "value"),
        State("sample-fastq-fb-selected-store", "data"),
    ],
    prevent_initial_call=True,
)
def add_sample(n, name, selected_files):
    """Add a new sample."""
    if not name:
        return dbc.Alert("Please provide a sample name.", color="warning", duration=3000)

    path = ""
    if selected_files and isinstance(selected_files, list) and len(selected_files) > 0:
        path = selected_files[0]
    if not path:
        return dbc.Alert("Please select a FASTQ file.", color="warning", duration=3000)

    from dashboard.api_client import upload_sample

    result = upload_sample(name, path)
    if result:
        return dbc.Alert(
            [html.I(className="fas fa-check-circle me-2"), f"Sample '{name}' added successfully."],
            color="success",
            duration=3000,
        )
    return dbc.Alert("Failed to add sample.", color="danger", duration=3000)
