"""
Server-side file browser modal component.

Allows users to browse files mounted in Docker volumes and select
FASTQ, FASTA, or annotation files without typing raw paths.

Usage in a page:
    from dashboard.components.file_browser import make_file_browser, register_file_browser_callbacks

    # In layout:
    make_file_browser("sample-fastq", title="Select FASTQ File", filter_type="fastq")

    # Register callbacks (call once per page module):
    register_file_browser_callbacks("sample-fastq")
"""

import dash_bootstrap_components as dbc
from dash import html, callback, Input, Output, State, ctx, no_update, ALL, MATCH


def make_file_browser(
    id_prefix: str,
    title: str = "Browse Files",
    filter_type: str = None,
    root: str = "user",
    multi_select: bool = False,
) -> html.Div:
    """
    Create a file browser modal with an associated trigger button and path display.

    Args:
        id_prefix: Unique prefix for component IDs.
        title: Modal title.
        filter_type: File type filter (fastq, fasta, annotation, or None for all).
        root: Root directory key for the API (user, uploads, jobs).
        multi_select: Allow selecting multiple files.

    Returns:
        html.Div containing: hidden stores, a trigger button, path display, and modal.

    Generated IDs:
        - {id_prefix}-fb-open-btn: Button to open the browser
        - {id_prefix}-fb-modal: The modal
        - {id_prefix}-fb-path-store: dcc.Store holding current browse path
        - {id_prefix}-fb-selected-store: dcc.Store holding selected file(s)
        - {id_prefix}-fb-breadcrumb: Breadcrumb navigation
        - {id_prefix}-fb-file-list: File listing container
        - {id_prefix}-fb-select-btn: Confirm selection button
        - {id_prefix}-fb-display: Display showing selected path(s)
    """
    from dash import dcc

    return html.Div(
        [
            # Stores
            dcc.Store(id=f"{id_prefix}-fb-path-store", data=""),
            dcc.Store(id=f"{id_prefix}-fb-root-store", data=root),
            dcc.Store(id=f"{id_prefix}-fb-filter-store", data=filter_type or ""),
            dcc.Store(id=f"{id_prefix}-fb-selected-store", data=[]),
            dcc.Store(id=f"{id_prefix}-fb-multi-store", data=multi_select),

            # Input group: display + browse button
            dbc.InputGroup(
                [
                    dbc.Input(
                        id=f"{id_prefix}-fb-display",
                        placeholder="No file selected",
                        disabled=True,
                        className="bg-white",
                    ),
                    dbc.Button(
                        [html.I(className="fas fa-folder-open me-1"), "Browse"],
                        id=f"{id_prefix}-fb-open-btn",
                        color="outline-primary",
                    ),
                ],
            ),

            # Modal
            dbc.Modal(
                [
                    dbc.ModalHeader(dbc.ModalTitle(title), close_button=True),
                    dbc.ModalBody(
                        [
                            # Breadcrumb nav
                            html.Nav(
                                html.Ol(id=f"{id_prefix}-fb-breadcrumb", className="breadcrumb mb-2"),
                                **{"aria-label": "breadcrumb"},
                            ),
                            # Loading spinner + file list
                            dbc.Spinner(
                                html.Div(
                                    id=f"{id_prefix}-fb-file-list",
                                    style={"maxHeight": "400px", "overflowY": "auto"},
                                ),
                                color="primary",
                                size="sm",
                            ),
                        ],
                    ),
                    dbc.ModalFooter(
                        [
                            html.Small(
                                id=f"{id_prefix}-fb-selection-info",
                                className="text-muted me-auto",
                            ),
                            dbc.Button(
                                "Cancel",
                                id=f"{id_prefix}-fb-cancel-btn",
                                color="secondary",
                                outline=True,
                                className="me-2",
                            ),
                            dbc.Button(
                                [html.I(className="fas fa-check me-1"), "Select"],
                                id=f"{id_prefix}-fb-select-btn",
                                color="primary",
                            ),
                        ],
                    ),
                ],
                id=f"{id_prefix}-fb-modal",
                is_open=False,
                size="lg",
                centered=True,
            ),
        ],
    )


def register_file_browser_callbacks(id_prefix: str):
    """
    Register Dash callbacks for a file browser instance.

    Must be called once per id_prefix, typically at module level in the page that uses it.

    Args:
        id_prefix: Must match the id_prefix used in make_file_browser().
    """

    @callback(
        Output(f"{id_prefix}-fb-modal", "is_open"),
        [
            Input(f"{id_prefix}-fb-open-btn", "n_clicks"),
            Input(f"{id_prefix}-fb-cancel-btn", "n_clicks"),
            Input(f"{id_prefix}-fb-select-btn", "n_clicks"),
        ],
        State(f"{id_prefix}-fb-modal", "is_open"),
        prevent_initial_call=True,
    )
    def toggle_modal(open_clicks, cancel_clicks, select_clicks, is_open):
        return not is_open

    @callback(
        [
            Output(f"{id_prefix}-fb-file-list", "children"),
            Output(f"{id_prefix}-fb-breadcrumb", "children"),
        ],
        [
            Input(f"{id_prefix}-fb-modal", "is_open"),
            Input(f"{id_prefix}-fb-path-store", "data"),
        ],
        [
            State(f"{id_prefix}-fb-root-store", "data"),
            State(f"{id_prefix}-fb-filter-store", "data"),
        ],
    )
    def load_files(is_open, current_path, root, filter_type):
        if not is_open:
            return no_update, no_update

        from dashboard.api_client import browse_files

        result = browse_files(root=root, path=current_path or "", filter_type=filter_type or None)

        if result.get("error"):
            return (
                dbc.Alert(result["error"], color="warning"),
                [html.Li(html.A(root, className="breadcrumb-item active"))],
            )

        entries = result.get("entries", [])
        breadcrumbs_data = result.get("breadcrumbs", [])

        # Build breadcrumb items
        bc_items = []
        for i, bc in enumerate(breadcrumbs_data):
            if i == len(breadcrumbs_data) - 1:
                bc_items.append(
                    html.Li(bc["name"], className="breadcrumb-item active")
                )
            else:
                bc_items.append(
                    html.Li(
                        html.A(
                            bc["name"],
                            href="#",
                            id={"type": f"{id_prefix}-fb-nav", "path": bc["path"]},
                            className="text-decoration-none",
                        ),
                        className="breadcrumb-item",
                    )
                )

        # Build file list
        if not entries:
            file_list = html.P("Empty directory", className="text-muted text-center my-3")
        else:
            items = []
            for entry in entries:
                is_dir = entry.get("is_dir", False)
                name = entry["name"]
                epath = entry.get("path", "")

                if is_dir:
                    icon = "fas fa-folder text-warning"
                    item = dbc.ListGroupItem(
                        dbc.Row(
                            [
                                dbc.Col(html.I(className=icon), width="auto"),
                                dbc.Col(html.Strong(name)),
                            ],
                            align="center",
                            className="gx-2",
                        ),
                        id={"type": f"{id_prefix}-fb-dir", "path": epath},
                        action=True,
                        className="py-2",
                    )
                else:
                    ftype = entry.get("type", "other")
                    icon_map = {
                        "fastq": "fas fa-dna text-primary",
                        "fasta": "fas fa-dna text-success",
                        "annotation": "fas fa-file-code text-info",
                        "index": "fas fa-database text-secondary",
                        "other": "fas fa-file text-muted",
                    }
                    icon = icon_map.get(ftype, "fas fa-file text-muted")
                    size_str = entry.get("size_human", "")

                    item = dbc.ListGroupItem(
                        dbc.Row(
                            [
                                dbc.Col(
                                    dbc.Checkbox(
                                        id={"type": f"{id_prefix}-fb-file-check", "path": epath},
                                        value=False,
                                    ),
                                    width="auto",
                                ),
                                dbc.Col(html.I(className=icon), width="auto"),
                                dbc.Col([
                                    html.Span(name),
                                    html.Small(f"  ({size_str})", className="text-muted") if size_str else None,
                                ]),
                                dbc.Col(
                                    dbc.Badge(ftype, color="light", text_color="dark"),
                                    width="auto",
                                ),
                            ],
                            align="center",
                            className="gx-2",
                        ),
                        className="py-2",
                    )

                items.append(item)

            file_list = dbc.ListGroup(items, flush=True)

        return file_list, bc_items

    @callback(
        Output(f"{id_prefix}-fb-path-store", "data"),
        [
            Input({"type": f"{id_prefix}-fb-dir", "path": ALL}, "n_clicks"),
            Input({"type": f"{id_prefix}-fb-nav", "path": ALL}, "n_clicks"),
        ],
        prevent_initial_call=True,
    )
    def navigate_directory(dir_clicks, nav_clicks):
        triggered = ctx.triggered_id
        if triggered and hasattr(triggered, "get"):
            return triggered.get("path", "")
        return no_update

    @callback(
        [
            Output(f"{id_prefix}-fb-display", "value"),
            Output(f"{id_prefix}-fb-selected-store", "data"),
        ],
        Input(f"{id_prefix}-fb-select-btn", "n_clicks"),
        State({"type": f"{id_prefix}-fb-file-check", "path": ALL}, "value"),
        State({"type": f"{id_prefix}-fb-file-check", "path": ALL}, "id"),
        State(f"{id_prefix}-fb-multi-store", "data"),
        prevent_initial_call=True,
    )
    def confirm_selection(n_clicks, check_values, check_ids, multi_select):
        if not check_values or not check_ids:
            return no_update, no_update

        selected = [
            cid["path"]
            for cid, val in zip(check_ids, check_values)
            if val
        ]

        if not selected:
            return "No file selected", []

        if multi_select:
            display = f"{len(selected)} file(s) selected"
        else:
            display = selected[0] if selected else ""
            selected = selected[:1]

        return display, selected
