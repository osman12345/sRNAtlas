"""
Settings page — system configuration, health monitoring, and maintenance.

Improved UX: uses shared health badges, better component health table,
confirmation dialog for cleanup, and visual disk usage.
"""

import dash
from dash import html, dcc, callback, Input, Output
import dash_bootstrap_components as dbc

from dashboard.components.status_badge import health_badge
from dashboard.components.confirm_dialog import make_confirm_dialog

dash.register_page(__name__, path="/settings", name="Settings", order=6)


layout = dbc.Container(
    [
        # Header
        dbc.Row(
            [
                dbc.Col(
                    [
                        html.H2(
                            [html.I(className="fas fa-cog me-2 text-primary"), "Settings"],
                            className="mb-1",
                        ),
                        html.P("System configuration, health monitoring, and maintenance.", className="text-muted"),
                    ],
                ),
            ],
            className="mb-4",
        ),

        # System info
        dbc.Card(
            [
                dbc.CardHeader(
                    html.H5(
                        [html.I(className="fas fa-info-circle me-2"), "System Information"],
                        className="mb-0",
                    ),
                ),
                dbc.CardBody(html.Div(id="system-info")),
            ],
            className="shadow-sm mb-4",
        ),

        # Component health
        dbc.Card(
            [
                dbc.CardHeader(
                    dbc.Row(
                        [
                            dbc.Col(
                                html.H5(
                                    [html.I(className="fas fa-heartbeat me-2"), "Component Health"],
                                    className="mb-0",
                                ),
                            ),
                            dbc.Col(
                                dbc.Button(
                                    [html.I(className="fas fa-sync-alt me-1"), "Check"],
                                    id="check-health-btn",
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
                        html.Div(id="component-health"),
                        color="primary",
                        type="border",
                        size="sm",
                    ),
                ),
            ],
            className="shadow-sm mb-4",
        ),

        # Disk usage
        dbc.Card(
            [
                dbc.CardHeader(
                    html.H5(
                        [html.I(className="fas fa-hdd me-2"), "Storage"],
                        className="mb-0",
                    ),
                ),
                dbc.CardBody(html.Div(id="disk-usage-info")),
            ],
            className="shadow-sm mb-4",
        ),

        # Maintenance
        dbc.Card(
            [
                dbc.CardHeader(
                    html.H5(
                        [html.I(className="fas fa-tools me-2"), "Maintenance"],
                        className="mb-0",
                    ),
                ),
                dbc.CardBody(
                    [
                        dbc.Row(
                            [
                                dbc.Col(
                                    [
                                        html.P(
                                            "Clean up intermediate files from old jobs (>30 days). "
                                            "Final results are preserved.",
                                            className="text-muted mb-2",
                                        ),
                                        dbc.Button(
                                            [html.I(className="fas fa-broom me-1"), "Clean Old Jobs"],
                                            id="cleanup-old-btn",
                                            color="outline-warning",
                                        ),
                                    ],
                                    md=6,
                                ),
                            ],
                        ),
                        html.Div(id="maintenance-result", className="mt-3"),
                    ],
                ),
            ],
            className="shadow-sm",
        ),

        # Confirmation dialog
        make_confirm_dialog("cleanup-confirm", "Clean Old Jobs", "This will remove intermediate files from jobs older than 30 days. Results will be preserved. Continue?"),
    ],
    fluid=True,
)


@callback(
    [Output("system-info", "children"), Output("component-health", "children"), Output("disk-usage-info", "children")],
    Input("check-health-btn", "n_clicks"),
)
def update_settings_info(n):
    """Refresh system information and health checks."""
    from dashboard.api_client import get_health, get_monitoring_health

    # Basic health
    health = get_health()
    system_info = dbc.Row(
        [
            dbc.Col([
                html.Small("Application", className="text-muted d-block"),
                html.Span(health.get("app_name", "sRNAtlas")),
            ], md=3),
            dbc.Col([
                html.Small("Version", className="text-muted d-block"),
                html.Span(health.get("version", "—")),
            ], md=3),
            dbc.Col([
                html.Small("Environment", className="text-muted d-block"),
                html.Span(health.get("environment", "—")),
            ], md=3),
            dbc.Col([
                html.Small("Status", className="text-muted d-block"),
                health_badge(health.get("status", "unknown")),
            ], md=3),
        ],
    )

    # Detailed health
    monitoring = get_monitoring_health()
    components = monitoring.get("components", {})

    health_rows = []
    for name, info in components.items():
        status = info.get("status", "unknown")
        color = {
            "healthy": "success",
            "degraded": "warning",
            "unhealthy": "danger",
            "unavailable": "secondary",
        }.get(status, "secondary")

        details = []
        for k, v in info.items():
            if k not in ("status", "error"):
                details.append(f"{k}: {v}")
        detail_str = ", ".join(details) if details else ""

        health_rows.append(
            html.Tr([
                html.Td(html.Strong(name.title())),
                html.Td(
                    dbc.Badge(
                        status.upper(),
                        color=color,
                        className="px-2 py-1",
                    ),
                ),
                html.Td(html.Small(detail_str, className="text-muted")),
                html.Td(
                    html.Small(info.get("error", ""), className="text-danger")
                    if info.get("error") else ""
                ),
            ])
        )

    component_table = dbc.Table(
        [
            html.Thead(
                html.Tr([html.Th("Component"), html.Th("Status"), html.Th("Details"), html.Th("Error")]),
                className="table-light",
            ),
            html.Tbody(health_rows),
        ],
        striped=True,
        hover=True,
        size="sm",
    ) if health_rows else html.P("Could not retrieve component health. Is the API running?", className="text-muted")

    # Disk usage
    disk = components.get("disk", {})
    if disk.get("total_gb"):
        usage_pct = disk.get("usage_pct", 0)
        disk_color = "success" if usage_pct < 80 else ("warning" if usage_pct < 95 else "danger")
        disk_info = [
            dbc.Progress(
                value=usage_pct,
                label=f"{usage_pct:.1f}%",
                color=disk_color,
                className="mb-2",
                style={"height": "25px"},
            ),
            html.P(
                f"Total: {disk.get('total_gb', 0)} GB  |  "
                f"Free: {disk.get('free_gb', 0)} GB  |  "
                f"Used: {usage_pct:.1f}%",
                className="text-muted",
            ),
        ]
    else:
        disk_info = html.P("Disk information unavailable. Check the monitoring health endpoint.", className="text-muted")

    return system_info, component_table, disk_info
