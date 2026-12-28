"""
Reusable confirmation dialog component.

Usage in a page:
    from dashboard.components.confirm_dialog import make_confirm_dialog

    # In layout:
    make_confirm_dialog("delete-sample", "Delete Sample", "Are you sure? This cannot be undone.")

    # In callback:
    @callback(Output("delete-sample-confirm-dialog", "is_open"), ...)
"""

import dash_bootstrap_components as dbc
from dash import html


def make_confirm_dialog(
    id_prefix: str,
    title: str,
    message: str,
    confirm_text: str = "Confirm",
    confirm_color: str = "danger",
) -> dbc.Modal:
    """
    Create a confirmation dialog modal.

    Args:
        id_prefix: Unique prefix for component IDs (e.g., "delete-sample").
        title: Dialog title.
        message: Dialog body text.
        confirm_text: Text for the confirm button.
        confirm_color: Bootstrap color for the confirm button.

    Returns:
        dbc.Modal component. IDs generated:
            - {id_prefix}-confirm-dialog: The modal itself (is_open)
            - {id_prefix}-confirm-btn: The confirm button (n_clicks)
            - {id_prefix}-cancel-btn: The cancel button (n_clicks)
            - {id_prefix}-confirm-body: The body text (children, for dynamic messages)
    """
    return dbc.Modal(
        [
            dbc.ModalHeader(dbc.ModalTitle(title), close_button=True),
            dbc.ModalBody(message, id=f"{id_prefix}-confirm-body"),
            dbc.ModalFooter(
                [
                    dbc.Button(
                        "Cancel",
                        id=f"{id_prefix}-cancel-btn",
                        color="secondary",
                        outline=True,
                        className="me-2",
                    ),
                    dbc.Button(
                        confirm_text,
                        id=f"{id_prefix}-confirm-btn",
                        color=confirm_color,
                    ),
                ]
            ),
        ],
        id=f"{id_prefix}-confirm-dialog",
        is_open=False,
        centered=True,
    )
