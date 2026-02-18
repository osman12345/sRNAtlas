"""
Results Explorer page — browse and download pipeline results.

Improved UX: card-based result display with type icons, better filtering,
loading spinners, and nicer empty states.
"""

import dash
from dash import html, dcc, callback, Input, Output
import dash_bootstrap_components as dbc

dash.register_page(__name__, path="/results", name="Results", order=3)

TYPE_ICONS = {
    "qc": ("fa-chart-line", "info"),
    "alignment": ("fa-align-left", "primary"),
    "counting": ("fa-calculator", "success"),
    "de": ("fa-not-equal", "danger"),
    "enrichment": ("fa-project-diagram", "warning"),
    "targets": ("fa-crosshairs", "info"),
    "isomirs": ("fa-code-branch", "secondary"),
    "novel_mirna": ("fa-star", "warning"),
    "report": ("fa-file-alt", "primary"),
}


layout = dbc.Container(
    [
        # Header
        dbc.Row(
            [
                dbc.Col(
                    [
                        html.H2(
                            [html.I(className="fas fa-chart-bar me-2 text-primary"), "Results Explorer"],
                            className="mb-1",
                        ),
                        html.P("Browse and download results from completed analysis jobs.", className="text-muted"),
                    ],
                ),
            ],
            className="mb-4",
        ),

        # Filter card
        dbc.Card(
            dbc.CardBody(
                dbc.Row(
                    [
                        dbc.Col(
                            [
                                dbc.Label("Job", className="fw-bold"),
                                dbc.Select(id="results-job-filter", options=[], placeholder="All jobs"),
                            ],
                            md=4,
                        ),
                        dbc.Col(
                            [
                                dbc.Label("Result Type", className="fw-bold"),
                                dbc.Select(
                                    id="results-type-filter",
                                    options=[
                                        {"label": "All Types", "value": ""},
                                        {"label": "Quality Control", "value": "qc"},
                                        {"label": "Alignment", "value": "alignment"},
                                        {"label": "Read Counting", "value": "counting"},
                                        {"label": "Differential Expression", "value": "de"},
                                        {"label": "Functional Enrichment", "value": "enrichment"},
                                        {"label": "Target Prediction", "value": "targets"},
                                        {"label": "isomiRs", "value": "isomirs"},
                                        {"label": "Novel miRNA", "value": "novel_mirna"},
                                        {"label": "Report", "value": "report"},
                                    ],
                                    value="",
                                ),
                            ],
                            md=4,
                        ),
                        dbc.Col(
                            dbc.Button(
                                [html.I(className="fas fa-sync-alt me-1"), "Refresh"],
                                id="refresh-results-btn",
                                color="outline-primary",
                                className="mt-4 w-100",
                            ),
                            md=2,
                        ),
                    ],
                ),
            ),
            className="shadow-sm mb-4",
        ),

        # Results table
        dbc.Card(
            [
                dbc.CardHeader(
                    html.H5(
                        [html.I(className="fas fa-table me-2"), "Results"],
                        className="mb-0",
                    ),
                ),
                dbc.CardBody(
                    dbc.Spinner(
                        html.Div(id="results-table"),
                        color="primary",
                        type="border",
                        size="sm",
                    ),
                ),
            ],
            className="shadow-sm",
        ),
    ],
    fluid=True,
)


@callback(
    Output("results-job-filter", "options"),
    Input("refresh-results-btn", "n_clicks"),
)
def update_job_filter(n):
    """Populate job filter dropdown."""
    from dashboard.api_client import list_jobs

    jobs_data = list_jobs(limit=100)
    jobs = jobs_data.get("jobs", [])

    options = [{"label": "All Jobs", "value": ""}]
    options += [
        {"label": f"{j['name']} [{j['status']}]", "value": j["id"]}
        for j in jobs
    ]
    return options


@callback(
    Output("results-table", "children"),
    [
        Input("refresh-results-btn", "n_clicks"),
        Input("results-job-filter", "value"),
        Input("results-type-filter", "value"),
    ],
)
def update_results_table(n, job_filter, type_filter):
    """Refresh results table."""
    from dashboard.api_client import list_jobs, get_job_results, get_result_download_url

    # If specific job selected, get its results
    if job_filter:
        results = get_job_results(job_filter)
    else:
        # Get results across all jobs
        jobs_data = list_jobs(status_filter="completed", limit=50)
        results = []
        for job in jobs_data.get("jobs", []):
            job_results = get_job_results(job["id"])
            for r in job_results:
                r["job_name"] = job["name"]
            results.extend(job_results)

    # Filter by type
    if type_filter:
        results = [r for r in results if r.get("result_type") == type_filter]

    if not results:
        return html.Div(
            [
                html.I(className="fas fa-inbox fa-3x text-muted mb-3"),
                html.P("No results found.", className="text-muted mb-1"),
                html.P(
                    "Results will appear here after completing a pipeline job.",
                    className="text-muted small",
                ),
                html.A("Submit a new job →", href="/submit", className="text-primary text-decoration-none"),
            ],
            className="text-center py-4",
        )

    rows = []
    for r in results:
        rtype = r.get("result_type", "unknown")
        icon, color = TYPE_ICONS.get(rtype, ("fa-file", "secondary"))
        summary = r.get("summary", {})
        file_count = summary.get("file_count", "—")

        rows.append(
            html.Tr(
                [
                    html.Td(
                        html.Div(
                            html.I(className=f"fas {icon} fa-lg text-{color}"),
                            className=f"rounded-circle bg-{color} bg-opacity-10 "
                                      "d-flex align-items-center justify-content-center",
                            style={"width": "36px", "height": "36px"},
                        ),
                    ),
                    html.Td(html.Strong(rtype.replace("_", " ").title())),
                    html.Td(r.get("job_name", "—")),
                    html.Td(f"{file_count} files"),
                    html.Td(r["created_at"][:19].replace("T", " ") if r.get("created_at") else "—"),
                    html.Td(
                        dbc.Button(
                            [html.I(className="fas fa-download me-1"), "Download"],
                            href=get_result_download_url(r["id"]),
                            external_link=True,
                            size="sm",
                            color="outline-primary",
                        )
                    ),
                ]
            )
        )

    return dbc.Table(
        [
            html.Thead(
                html.Tr([
                    html.Th("", style={"width": "50px"}),
                    html.Th("Type"),
                    html.Th("Job"),
                    html.Th("Files"),
                    html.Th("Created"),
                    html.Th(""),
                ]),
                className="table-light",
            ),
            html.Tbody(rows),
        ],
        striped=True,
        hover=True,
        responsive=True,
    )
