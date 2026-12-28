"""
Dash application entry point for sRNAtlas dashboard.

Multi-page Dash app with sidebar navigation, providing:
- Home: Job overview and system stats
- Submit Job: Pipeline configuration and submission
- Job Status: Real-time progress monitoring
- Results: Browse and download results
- Samples: Manage sample files
- References: Manage reference genomes
- Settings: System configuration
"""

import logging
import os

import dash
from dash import Dash, html, dcc, Input, Output, State, callback
import dash_bootstrap_components as dbc

logger = logging.getLogger(__name__)

# API base URL
API_URL = os.environ.get("SRNATLAS_API_URL", "http://localhost:8000")

# Create the Dash app with multi-page support
app = Dash(
    __name__,
    use_pages=True,
    external_stylesheets=[dbc.themes.FLATLY, dbc.icons.FONT_AWESOME],
    suppress_callback_exceptions=True,
    title="sRNAtlas",
    update_title="sRNAtlas | Loading...",
)

# Sidebar navigation
sidebar = dbc.Nav(
    [
        dbc.NavLink(
            [html.I(className="fas fa-home me-2"), "Home"],
            href="/",
            active="exact",
        ),
        dbc.NavLink(
            [html.I(className="fas fa-play-circle me-2"), "Submit Job"],
            href="/submit",
            active="exact",
        ),
        dbc.NavLink(
            [html.I(className="fas fa-tasks me-2"), "Job Status"],
            href="/jobs",
            active="exact",
        ),
        dbc.NavLink(
            [html.I(className="fas fa-chart-bar me-2"), "Results"],
            href="/results",
            active="exact",
        ),
        dbc.NavLink(
            [html.I(className="fas fa-vials me-2"), "Samples"],
            href="/samples",
            active="exact",
        ),
        dbc.NavLink(
            [html.I(className="fas fa-dna me-2"), "References"],
            href="/references",
            active="exact",
        ),
        dbc.NavLink(
            [html.I(className="fas fa-cog me-2"), "Settings"],
            href="/settings",
            active="exact",
        ),
    ],
    vertical=True,
    pills=True,
    className="flex-column",
)

# Main layout
app.layout = dbc.Container(
    [
        # Store for API URL
        dcc.Store(id="api-url-store", data=API_URL),

        # Interval for auto-refresh
        dcc.Interval(id="global-refresh-interval", interval=10000, n_intervals=0),

        # Notifications
        html.Div(id="notification-container"),

        # Main structure
        dbc.Row(
            [
                # Sidebar
                dbc.Col(
                    [
                        html.Div(
                            [
                                html.H4("sRNAtlas", className="text-primary mb-1"),
                                html.Small("Small RNA Analysis Platform", className="text-muted"),
                            ],
                            className="p-3 mb-3",
                        ),
                        sidebar,
                        html.Hr(),
                        html.Div(
                            [
                                html.Small("v2.0.0", className="text-muted"),
                            ],
                            className="p-3",
                        ),
                    ],
                    width=2,
                    className="bg-light vh-100 position-fixed",
                    style={"overflowY": "auto"},
                ),

                # Main content area
                dbc.Col(
                    [
                        dash.page_container,
                    ],
                    width=10,
                    className="ms-auto p-4",
                    style={"marginLeft": "16.666667%"},
                ),
            ],
        ),
    ],
    fluid=True,
    className="p-0",
)


server = app.server  # Expose Flask server for Gunicorn


if __name__ == "__main__":
    app.run(debug=True, host="0.0.0.0", port=8050)
