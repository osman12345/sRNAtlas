"""
Centralized status badge rendering for consistent styling across all pages.
"""

import dash_bootstrap_components as dbc

# Status → (color, icon)
JOB_STATUS_MAP = {
    "queued": ("secondary", "fas fa-clock"),
    "running": ("primary", "fas fa-spinner fa-spin"),
    "completed": ("success", "fas fa-check-circle"),
    "failed": ("danger", "fas fa-times-circle"),
    "cancelled": ("warning", "fas fa-ban"),
}

CHECKPOINT_STATUS_MAP = {
    "pending": ("secondary", "fas fa-circle"),
    "running": ("primary", "fas fa-spinner fa-spin"),
    "completed": ("success", "fas fa-check"),
    "failed": ("danger", "fas fa-times"),
    "skipped": ("light", "fas fa-forward"),
}

HEALTH_STATUS_MAP = {
    "healthy": ("success", "fas fa-heart"),
    "degraded": ("warning", "fas fa-exclamation-triangle"),
    "unhealthy": ("danger", "fas fa-heart-broken"),
    "unreachable": ("dark", "fas fa-plug"),
}


def job_badge(status: str) -> dbc.Badge:
    """Render a job status badge."""
    color, icon = JOB_STATUS_MAP.get(status, ("secondary", "fas fa-question"))
    from dash import html
    return dbc.Badge(
        [html.I(className=f"{icon} me-1"), status.capitalize()],
        color=color,
        className="px-2 py-1",
    )


def checkpoint_badge(status: str) -> dbc.Badge:
    """Render a checkpoint status badge."""
    color, icon = CHECKPOINT_STATUS_MAP.get(status, ("secondary", "fas fa-question"))
    from dash import html
    return dbc.Badge(
        [html.I(className=f"{icon} me-1"), status.capitalize()],
        color=color,
        className="px-2 py-1",
        pill=True,
    )


def health_badge(status: str) -> dbc.Badge:
    """Render a health status badge."""
    color, icon = HEALTH_STATUS_MAP.get(status, ("dark", "fas fa-question"))
    from dash import html
    return dbc.Badge(
        [html.I(className=f"{icon} me-1"), status.capitalize()],
        color=color,
        className="px-2 py-1",
    )
