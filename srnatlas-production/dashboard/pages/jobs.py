"""
Job Status page — real-time job monitoring with progress, logs, and pipeline timeline.

Improved UX: uses shared status badges, formatted JSON config, better log display,
animated progress bar, and confirmation dialogs for destructive actions.
"""

import json

import dash
from dash import html, dcc, callback, Input, Output, State
import dash_bootstrap_components as dbc

from dashboard.components.status_badge import job_badge, checkpoint_badge
from dashboard.components.confirm_dialog import make_confirm_dialog

dash.register_page(__name__, path="/jobs", name="Job Status", order=2)


layout = dbc.Container(
    [
        # URL query parameter for job_id
        dcc.Location(id="jobs-url", refresh=False),

        # Header
        dbc.Row(
            [
                dbc.Col(
                    [
                        html.H2(
                            [html.I(className="fas fa-tasks me-2 text-primary"), "Job Status"],
                            className="mb-1",
                        ),
                        html.P("Monitor your pipeline jobs in real time.", className="text-muted"),
                    ],
                ),
            ],
            className="mb-4",
        ),

        # Job selector row
        dbc.Card(
            dbc.CardBody(
                dbc.Row(
                    [
                        dbc.Col(
                            [
                                dbc.Label("Select Job", className="fw-bold"),
                                dbc.Select(id="job-selector", options=[], placeholder="Select a job..."),
                            ],
                            md=5,
                        ),
                        dbc.Col(
                            [
                                dbc.Label("Filter by Status", className="fw-bold"),
                                dbc.Select(
                                    id="job-status-filter",
                                    options=[
                                        {"label": "All", "value": ""},
                                        {"label": "Running", "value": "running"},
                                        {"label": "Queued", "value": "queued"},
                                        {"label": "Completed", "value": "completed"},
                                        {"label": "Failed", "value": "failed"},
                                        {"label": "Cancelled", "value": "cancelled"},
                                    ],
                                    value="",
                                ),
                            ],
                            md=3,
                        ),
                        dbc.Col(
                            dbc.Button(
                                [html.I(className="fas fa-sync-alt me-1"), "Refresh"],
                                id="refresh-jobs-btn",
                                color="outline-primary",
                                className="mt-4 w-100",
                            ),
                            md=2,
                        ),
                        dbc.Col(
                            dbc.Button(
                                [html.I(className="fas fa-play me-1"), "New Job"],
                                href="/submit",
                                color="primary",
                                outline=True,
                                className="mt-4 w-100",
                            ),
                            md=2,
                        ),
                    ],
                ),
            ),
            className="shadow-sm mb-4",
        ),

        # Auto-refresh for job detail
        dcc.Interval(id="job-detail-interval", interval=5000, n_intervals=0),

        # Job detail panel
        html.Div(id="job-detail-panel"),

        # Confirmation dialog for cancel
        make_confirm_dialog("cancel-job", "Cancel Job", "Are you sure you want to cancel this running job?"),
    ],
    fluid=True,
)


@callback(
    Output("job-selector", "options"),
    [Input("refresh-jobs-btn", "n_clicks"), Input("job-status-filter", "value")],
)
def update_job_list(n_clicks, status_filter):
    """Refresh the job selector dropdown."""
    from dashboard.api_client import list_jobs

    jobs_data = list_jobs(status_filter=status_filter or None, limit=50)
    jobs = jobs_data.get("jobs", [])

    options = [
        {
            "label": f"{j['name']} [{j['status']}] — {j['created_at'][:10]}",
            "value": j["id"],
        }
        for j in jobs
    ]
    return options


@callback(
    Output("job-selector", "value"),
    Input("jobs-url", "search"),
)
def set_job_from_url(search):
    """Pre-select job from URL query parameter."""
    if search and "id=" in search:
        job_id = search.split("id=")[1].split("&")[0]
        return job_id
    return dash.no_update


@callback(
    Output("job-detail-panel", "children"),
    [Input("job-selector", "value"), Input("job-detail-interval", "n_intervals")],
)
def update_job_detail(job_id, n_intervals):
    """Show detailed job information."""
    if not job_id:
        return html.Div(
            [
                html.I(className="fas fa-hand-point-up fa-3x text-muted mb-3"),
                html.P("Select a job above to view details.", className="text-muted"),
            ],
            className="text-center py-5",
        )

    from dashboard.api_client import get_job, get_job_checkpoints, get_job_logs

    job = get_job(job_id)
    if not job:
        return dbc.Alert(
            [html.I(className="fas fa-exclamation-circle me-2"), "Job not found."],
            color="danger",
        )

    checkpoints = get_job_checkpoints(job_id)
    logs = get_job_logs(job_id, limit=50)

    # Progress calculation
    total_cps = len(checkpoints) if checkpoints else 1
    completed_cps = sum(1 for cp in checkpoints if cp.get("status") in ("completed", "skipped"))
    progress_pct = (completed_cps / total_cps * 100) if total_cps > 0 else 0

    # Action buttons based on status
    actions = []
    if job["status"] in ("queued", "running"):
        actions.append(
            dbc.Button(
                [html.I(className="fas fa-stop me-1"), "Cancel"],
                id={"type": "job-action", "action": "cancel"},
                color="danger",
                size="sm",
                outline=True,
                className="me-2",
            )
        )
    if job["status"] in ("failed", "cancelled"):
        actions.append(
            dbc.Button(
                [html.I(className="fas fa-redo me-1"), "Resume"],
                id={"type": "job-action", "action": "resume"},
                color="warning",
                size="sm",
                outline=True,
                className="me-2",
            )
        )
    if job["status"] in ("completed", "failed", "cancelled"):
        actions.append(
            dbc.Button(
                [html.I(className="fas fa-chart-bar me-1"), "View Results"],
                href=f"/results?job={job_id}",
                color="success",
                size="sm",
                outline=True,
                className="me-2",
            )
        )
        actions.append(
            dbc.Button(
                [html.I(className="fas fa-broom me-1"), "Cleanup"],
                id={"type": "job-action", "action": "cleanup"},
                color="outline-secondary",
                size="sm",
            )
        )

    # Checkpoint timeline
    if checkpoints:
        timeline_items = []
        for cp in checkpoints:
            cp_status = cp.get("status", "pending")
            started = cp.get("started_at", "")[:19].replace("T", " ") if cp.get("started_at") else ""

            timeline_items.append(
                dbc.ListGroupItem(
                    dbc.Row(
                        [
                            dbc.Col(checkpoint_badge(cp_status), width="auto"),
                            dbc.Col(
                                [
                                    html.Strong(cp.get("rule_name", "—")),
                                    html.Small(f"  {started}", className="text-muted") if started else None,
                                ],
                            ),
                        ],
                        align="center",
                        className="gx-2",
                    ),
                    className="py-2",
                )
            )
        checkpoint_content = dbc.ListGroup(timeline_items, flush=True)
    else:
        checkpoint_content = html.P("No pipeline steps recorded yet.", className="text-muted mt-2")

    # Logs
    if logs:
        log_lines = []
        for log in reversed(logs):
            level = log.get("level", "INFO")
            log_lines.append(
                f'[{log["timestamp"][:19]}] [{level}] {log["message"]}'
            )
        log_text = "\n".join(log_lines)
    else:
        log_text = "No logs yet."

    # Config as formatted JSON
    config = job.get("pipeline_config", {})
    try:
        config_str = json.dumps(config, indent=2, default=str)
    except (TypeError, ValueError):
        config_str = str(config)

    return dbc.Card(
        [
            dbc.CardHeader(
                dbc.Row(
                    [
                        dbc.Col(
                            [
                                html.H4(job["name"], className="mb-0 d-inline me-3"),
                                job_badge(job["status"]),
                            ],
                        ),
                        dbc.Col(html.Div(actions), width="auto"),
                    ],
                    align="center",
                    justify="between",
                ),
            ),
            dbc.CardBody(
                [
                    # Progress bar
                    html.Div(
                        [
                            html.Small(
                                f"Progress: {completed_cps}/{total_cps} steps",
                                className="text-muted mb-1 d-block",
                            ),
                            dbc.Progress(
                                value=progress_pct,
                                label=f"{progress_pct:.0f}%",
                                color="success" if job["status"] == "completed" else (
                                    "danger" if job["status"] == "failed" else "primary"
                                ),
                                style={"height": "25px"},
                                animated=job["status"] == "running",
                                striped=job["status"] == "running",
                            ),
                        ],
                        className="mb-4",
                    ),

                    # Info row
                    dbc.Row(
                        [
                            dbc.Col([
                                html.Small("Created", className="text-muted d-block"),
                                html.Span(job["created_at"][:19].replace("T", " ")),
                            ], md=3),
                            dbc.Col([
                                html.Small("Started", className="text-muted d-block"),
                                html.Span(
                                    job["started_at"][:19].replace("T", " ") if job.get("started_at") else "—"
                                ),
                            ], md=3),
                            dbc.Col([
                                html.Small("Completed", className="text-muted d-block"),
                                html.Span(
                                    job["completed_at"][:19].replace("T", " ") if job.get("completed_at") else "—"
                                ),
                            ], md=3),
                            dbc.Col([
                                html.Small("Organism", className="text-muted d-block"),
                                html.Span(config.get("organism", "—")),
                            ], md=3),
                        ],
                        className="mb-3",
                    ),

                    # Error message
                    dbc.Alert(
                        [html.I(className="fas fa-exclamation-triangle me-2"), job["error_message"]],
                        color="danger",
                        className="mb-3",
                    ) if job.get("error_message") else None,

                    # Tabs: Pipeline Progress | Logs | Config
                    dbc.Tabs(
                        [
                            dbc.Tab(
                                checkpoint_content,
                                label=f"Pipeline Progress ({completed_cps}/{total_cps})",
                                tab_id="tab-checkpoints",
                            ),
                            dbc.Tab(
                                html.Pre(
                                    log_text,
                                    className="bg-dark text-light p-3 rounded",
                                    style={"maxHeight": "400px", "overflow": "auto", "fontSize": "0.85rem"},
                                ),
                                label=f"Logs ({len(logs)})",
                                tab_id="tab-logs",
                            ),
                            dbc.Tab(
                                html.Pre(
                                    config_str,
                                    className="bg-light p-3 rounded border",
                                    style={"maxHeight": "400px", "overflow": "auto", "fontSize": "0.85rem"},
                                ),
                                label="Configuration",
                                tab_id="tab-config",
                            ),
                        ],
                        active_tab="tab-checkpoints",
                    ),
                ],
            ),
        ],
        className="shadow-sm",
    )
