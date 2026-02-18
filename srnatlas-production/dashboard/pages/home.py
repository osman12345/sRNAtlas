"""
Home / Dashboard page — system overview with job stats, active jobs, and quick actions.

Improved UX: card-based stats with icons, loading spinners, quick-action buttons,
health badges, and better empty states.
"""

import dash
from dash import html, dcc, callback, Input, Output
import dash_bootstrap_components as dbc

from dashboard.components.status_badge import job_badge, health_badge

dash.register_page(__name__, path="/", name="Home", order=0)


def _stat_card(title: str, stat_id: str, icon: str, color: str = "primary") -> dbc.Card:
    """Create a stat card with loading placeholder."""
    return dbc.Card(
        dbc.CardBody(
            dbc.Row(
                [
                    dbc.Col(
                        html.Div(
                            html.I(className=f"fas {icon} fa-2x"),
                            className=f"rounded-circle bg-{color} bg-opacity-10 text-{color} "
                                      "d-flex align-items-center justify-content-center",
                            style={"width": "56px", "height": "56px"},
                        ),
                        width="auto",
                    ),
                    dbc.Col(
                        [
                            html.H3(
                                dbc.Spinner(size="sm", color="secondary"),
                                id=stat_id,
                                className="mb-0",
                            ),
                            html.Small(title, className="text-muted"),
                        ],
                    ),
                ],
                align="center",
                className="gx-3",
            ),
        ),
        className="shadow-sm h-100",
    )


layout = dbc.Container(
    [
        # Header with quick actions
        dbc.Row(
            [
                dbc.Col(
                    [
                        html.H2(
                            [html.I(className="fas fa-home me-2 text-primary"), "Dashboard"],
                            className="mb-1",
                        ),
                        html.P("Overview of your sRNAtlas analysis platform.", className="text-muted"),
                    ],
                ),
                dbc.Col(
                    dbc.ButtonGroup(
                        [
                            dbc.Button(
                                [html.I(className="fas fa-play me-1"), "New Job"],
                                href="/submit",
                                color="primary",
                                outline=True,
                            ),
                            dbc.Button(
                                [html.I(className="fas fa-chart-bar me-1"), "Results"],
                                href="/results",
                                color="success",
                                outline=True,
                            ),
                        ],
                    ),
                    width="auto",
                    className="d-flex align-items-center",
                ),
            ],
            className="mb-4",
            justify="between",
        ),

        # Stats row
        dbc.Row(
            [
                dbc.Col(_stat_card("Total Jobs", "stat-total-jobs", "fa-briefcase", "primary"), md=3),
                dbc.Col(_stat_card("Running", "stat-running", "fa-spinner", "warning"), md=3),
                dbc.Col(_stat_card("Completed", "stat-completed", "fa-check-circle", "success"), md=3),
                dbc.Col(_stat_card("Failed", "stat-failed", "fa-exclamation-circle", "danger"), md=3),
            ],
            className="mb-4 g-3",
        ),

        # Active jobs + System health
        dbc.Row(
            [
                dbc.Col(
                    dbc.Card(
                        [
                            dbc.CardHeader(
                                dbc.Row(
                                    [
                                        dbc.Col(
                                            html.H5(
                                                [html.I(className="fas fa-play-circle me-2 text-primary"), "Active Jobs"],
                                                className="mb-0",
                                            ),
                                        ),
                                        dbc.Col(
                                            dbc.Badge(id="active-jobs-count", color="primary", pill=True, className="fs-6"),
                                            width="auto",
                                        ),
                                    ],
                                    align="center",
                                    justify="between",
                                ),
                            ),
                            dbc.CardBody(
                                dbc.Spinner(
                                    html.Div(id="active-jobs-list"),
                                    color="primary",
                                    type="border",
                                    size="sm",
                                ),
                            ),
                        ],
                        className="shadow-sm h-100",
                    ),
                    md=8,
                ),
                dbc.Col(
                    dbc.Card(
                        [
                            dbc.CardHeader(
                                html.H5(
                                    [html.I(className="fas fa-heartbeat me-2 text-success"), "System Health"],
                                    className="mb-0",
                                ),
                            ),
                            dbc.CardBody(
                                dbc.Spinner(
                                    html.Div(id="system-health-info"),
                                    color="success",
                                    type="border",
                                    size="sm",
                                ),
                            ),
                        ],
                        className="shadow-sm h-100",
                    ),
                    md=4,
                ),
            ],
            className="mb-4 g-3",
        ),

        # Recent jobs table
        dbc.Card(
            [
                dbc.CardHeader(
                    dbc.Row(
                        [
                            dbc.Col(
                                html.H5(
                                    [html.I(className="fas fa-history me-2 text-secondary"), "Recent Jobs"],
                                    className="mb-0",
                                ),
                            ),
                            dbc.Col(
                                dbc.Button(
                                    [html.I(className="fas fa-list me-1"), "View All"],
                                    href="/jobs",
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
                        html.Div(id="recent-jobs-table"),
                        color="secondary",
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
    [
        Output("stat-total-jobs", "children"),
        Output("stat-running", "children"),
        Output("stat-completed", "children"),
        Output("stat-failed", "children"),
        Output("active-jobs-list", "children"),
        Output("active-jobs-count", "children"),
        Output("system-health-info", "children"),
        Output("recent-jobs-table", "children"),
    ],
    Input("global-refresh-interval", "n_intervals"),
)
def update_dashboard(n):
    """Refresh dashboard data from API."""
    from dashboard.api_client import get_stats, get_active_jobs, list_jobs, get_health

    # Stats
    stats = get_stats()
    by_status = stats.get("by_status", {})
    total = stats.get("total_jobs", 0)
    running = by_status.get("running", 0)
    completed = by_status.get("completed", 0)
    failed = by_status.get("failed", 0)

    # Active jobs
    active = get_active_jobs()
    active_jobs = active.get("active_jobs", [])
    active_count = str(len(active_jobs))

    if active_jobs:
        active_content = dbc.ListGroup(
            [
                dbc.ListGroupItem(
                    [
                        dbc.Row(
                            [
                                dbc.Col(
                                    [
                                        html.Strong(j["name"]),
                                        html.Br(),
                                        html.Small(
                                            f"Step: {j.get('current_rule', '—')}",
                                            className="text-muted",
                                        ),
                                    ],
                                    width=5,
                                ),
                                dbc.Col(
                                    dbc.Progress(
                                        value=j.get("progress_pct", 0),
                                        label=f"{j.get('progress_pct', 0):.0f}%",
                                        color="primary",
                                        className="mt-1",
                                        style={"height": "20px"},
                                    ),
                                    width=5,
                                ),
                                dbc.Col(
                                    html.Small(
                                        f"{j.get('elapsed_minutes', 0):.0f}m",
                                        className="text-muted",
                                    ),
                                    width=2,
                                    className="text-end",
                                ),
                            ],
                            align="center",
                        ),
                    ],
                    action=True,
                    href=f"/jobs?id={j['job_id']}",
                )
                for j in active_jobs
            ],
            flush=True,
        )
    else:
        active_content = html.Div(
            [
                html.I(className="fas fa-inbox fa-2x text-muted mb-2"),
                html.P("No active jobs", className="text-muted mb-1"),
                html.A("Submit a new job →", href="/submit", className="text-primary text-decoration-none"),
            ],
            className="text-center py-3",
        )

    # System health
    health = get_health()
    health_status = health.get("status", "unknown")
    health_content = [
        html.Div(health_badge(health_status), className="mb-3 text-center"),
        html.Hr(),
        html.Div(
            [
                html.Div(
                    [html.Small("Version", className="text-muted d-block"), html.Span(health.get("version", "—"))],
                    className="mb-2",
                ),
                html.Div(
                    [html.Small("Environment", className="text-muted d-block"), html.Span(health.get("environment", "—"))],
                    className="mb-2",
                ),
                html.Div(
                    [html.Small("App", className="text-muted d-block"), html.Span(health.get("app_name", "sRNAtlas"))],
                ),
            ],
        ),
    ]

    # Recent jobs table
    jobs_data = list_jobs(limit=10)
    jobs = jobs_data.get("jobs", [])

    if jobs:
        table_rows = [
            html.Tr(
                [
                    html.Td(html.Strong(j["name"])),
                    html.Td(job_badge(j["status"])),
                    html.Td(j["created_at"][:19].replace("T", " ")),
                    html.Td(
                        dbc.Button(
                            [html.I(className="fas fa-eye me-1"), "View"],
                            href=f"/jobs?id={j['id']}",
                            size="sm",
                            color="outline-primary",
                        ),
                    ),
                ],
            )
            for j in jobs
        ]
        table = dbc.Table(
            [
                html.Thead(
                    html.Tr([html.Th("Name"), html.Th("Status"), html.Th("Created"), html.Th("")]),
                    className="table-light",
                ),
                html.Tbody(table_rows),
            ],
            striped=True,
            hover=True,
            responsive=True,
            size="sm",
        )
    else:
        table = html.Div(
            [
                html.I(className="fas fa-clipboard-list fa-2x text-muted mb-2"),
                html.P("No jobs yet.", className="text-muted mb-1"),
                html.A("Submit your first job →", href="/submit", className="text-primary text-decoration-none"),
            ],
            className="text-center py-4",
        )

    return (
        str(total), str(running), str(completed), str(failed),
        active_content, active_count, health_content, table,
    )
