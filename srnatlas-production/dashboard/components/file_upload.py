"""
Drag-and-drop file upload component.

Wraps dcc.Upload with a styled drop zone and file validation for
bioinformatics file types (FASTQ, FASTA, GFF, etc.).

Usage in a page:
    from dashboard.components.file_upload import make_upload_zone

    # In layout:
    make_upload_zone("sample-upload", accepted_types="fastq", multiple=True)

    # In callback, read the contents via:
    Input("sample-upload-upload", "contents")
    State("sample-upload-upload", "filename")
"""

import dash_bootstrap_components as dbc
from dash import html, dcc


# MIME types and extensions for bioinformatics files
ACCEPTED_EXTENSIONS = {
    "fastq": ".fastq,.fq,.fastq.gz,.fq.gz",
    "fasta": ".fa,.fasta,.fna,.fa.gz,.fasta.gz",
    "annotation": ".gff,.gff3,.gtf,.bed,.gff.gz,.gtf.gz",
    "any": "",
}


def make_upload_zone(
    id_prefix: str,
    accepted_types: str = "any",
    multiple: bool = False,
    max_size_mb: int = 500,
    label: str = None,
) -> html.Div:
    """
    Create a styled drag-and-drop upload zone.

    Args:
        id_prefix: Unique prefix for component IDs.
        accepted_types: File type category: "fastq", "fasta", "annotation", or "any".
        multiple: Allow multiple file uploads.
        max_size_mb: Maximum file size in MB.
        label: Custom label for the drop zone.

    Returns:
        html.Div containing the upload zone and file info display.

    Generated IDs:
        - {id_prefix}-upload: The dcc.Upload component
        - {id_prefix}-upload-info: Div showing upload status/filenames
        - {id_prefix}-upload-store: dcc.Store with uploaded file data
    """
    accept = ACCEPTED_EXTENSIONS.get(accepted_types, "")

    if label is None:
        type_label = accepted_types.upper() if accepted_types != "any" else ""
        label = f"Drag & drop {type_label} file(s) here, or click to browse".strip()

    return html.Div(
        [
            dcc.Store(id=f"{id_prefix}-upload-store", data=[]),

            dcc.Upload(
                id=f"{id_prefix}-upload",
                children=html.Div(
                    [
                        html.Div(
                            [
                                html.I(className="fas fa-cloud-upload-alt fa-3x text-muted mb-2"),
                                html.Br(),
                                html.Span(label, className="text-muted"),
                                html.Br(),
                                html.Small(
                                    f"Max {max_size_mb} MB per file"
                                    + (f" • Accepts: {accept}" if accept else ""),
                                    className="text-muted",
                                ),
                            ],
                            className="text-center py-4",
                        ),
                    ],
                ),
                style={
                    "borderWidth": "2px",
                    "borderStyle": "dashed",
                    "borderColor": "#ced4da",
                    "borderRadius": "8px",
                    "backgroundColor": "#f8f9fa",
                    "cursor": "pointer",
                    "transition": "border-color 0.2s",
                },
                multiple=multiple,
                max_size=max_size_mb * 1024 * 1024,
                accept=accept or None,
            ),

            # File info / status
            html.Div(id=f"{id_prefix}-upload-info", className="mt-2"),
        ],
    )


def make_uploaded_file_list(filenames: list, filesizes: list = None) -> html.Div:
    """
    Render a list of uploaded files with icons and sizes.

    Args:
        filenames: List of file names.
        filesizes: Optional list of file sizes in bytes.

    Returns:
        html.Div with the file list.
    """
    if not filenames:
        return html.Div()

    items = []
    for i, fname in enumerate(filenames):
        size_str = ""
        if filesizes and i < len(filesizes):
            size_bytes = filesizes[i]
            if size_bytes < 1024:
                size_str = f"{size_bytes} B"
            elif size_bytes < 1024 * 1024:
                size_str = f"{size_bytes / 1024:.1f} KB"
            else:
                size_str = f"{size_bytes / (1024 * 1024):.1f} MB"

        lower = fname.lower()
        if any(lower.endswith(ext) for ext in (".fastq", ".fq", ".fastq.gz", ".fq.gz")):
            icon = "fas fa-dna text-primary"
        elif any(lower.endswith(ext) for ext in (".fa", ".fasta", ".fna")):
            icon = "fas fa-dna text-success"
        elif any(lower.endswith(ext) for ext in (".gff", ".gff3", ".gtf", ".bed")):
            icon = "fas fa-file-code text-info"
        else:
            icon = "fas fa-file text-muted"

        items.append(
            dbc.ListGroupItem(
                dbc.Row(
                    [
                        dbc.Col(html.I(className=icon), width="auto"),
                        dbc.Col(html.Span(fname)),
                        dbc.Col(
                            html.Small(size_str, className="text-muted"),
                            width="auto",
                        ) if size_str else None,
                        dbc.Col(
                            html.I(className="fas fa-check-circle text-success"),
                            width="auto",
                        ),
                    ],
                    align="center",
                    className="gx-2",
                ),
                className="py-1",
            )
        )

    return dbc.ListGroup(items, flush=True)
