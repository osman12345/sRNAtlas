# Dashboard UX Overhaul Plan

## Overview

Redesign all 7 dashboard pages for a polished, user-friendly experience. Single-page layout with clear sections, drag-and-drop file upload, server-side file browser, inline validation, confirmation dialogs, and loading states.

## Architecture Changes

### 1. New API endpoints needed

- `GET /api/files/browse?path=<dir>` — List files/dirs in a mounted host directory (for server-side file browser)
- `POST /api/samples/upload` — Already exists, needs streaming support for large files
- `GET /api/files/validate?path=<file>` — Check if a file exists and return size/type info

### 2. Docker volume mount

Add a configurable host data directory mount to `docker-compose.yml`:

```yaml
api:
  volumes:
    - job_data:/app/data/jobs
    - ${DATA_DIR:-./data/user}:/app/data/user:ro   # <-- new: host data mount (read-only)
worker:
  volumes:
    - job_data:/app/data/jobs
    - ${DATA_DIR:-./data/user}:/app/data/user:ro   # <-- same mount for workers
```

Users set `DATA_DIR=/path/to/my/fastq/files` in `.env` to expose their data directory.

### 3. Shared dashboard components

Create `dashboard/components/` reusable components:
- `file_browser.py` — Modal dialog that browses mounted directories, select files
- `file_upload.py` — Dash `dcc.Upload` wrapper with drag-and-drop zone, progress, validation
- `confirm_dialog.py` — Reusable confirmation modal (for delete/cancel/cleanup actions)
- `loading.py` — Spinner/skeleton components for loading states
- `status_badge.py` — Centralized status badge rendering (consistent colors across pages)

---

## Page-by-Page Changes

### Submit Job (complete rewrite)

**Layout: Single page with 4 clear card sections**

1. **Job Info card** — Name input + organism dropdown (same row). Inline validation: name required, green checkmark when valid.

2. **Samples card** — Two ways to add samples:
   - **File Browser tab**: Click "Browse Server Files" button → modal shows mounted directory tree → select multiple `.fastq.gz` files → auto-populate sample table. Sample names auto-derived from filenames (strip `.fastq.gz`).
   - **Upload tab**: Dash `dcc.Upload` drag-and-drop zone → uploads files to server → adds to sample table.
   - **Sample table** below both tabs: editable DataTable with columns [Name, File, Size, Status, Remove]. Users can edit sample names inline. Remove button per row. Shows validation status (green check if file exists, red X if not).

3. **Reference card** — Dropdown to select from existing references in database (from `/api/references/`) OR "Browse for files" to pick genome FASTA + annotation from mounted directory. Shows selected reference summary (organism, indexed status).

4. **Pipeline & Settings card** — Pipeline steps as toggle switches (not checkboxes) with icons and descriptions. Three collapsible sub-sections for advanced settings (same as now but with sliders instead of raw number inputs where appropriate). Preset buttons: "Full Analysis", "QC Only", "Quick DE" that auto-select step combinations.

5. **Sticky submit bar** — Fixed bar at bottom with: left side shows validation summary (3 samples, reference loaded, 6 steps selected), right side has the Submit button. Disabled until all required fields valid.

### Home / Dashboard

- Add loading skeletons while API calls are in-flight
- Stat cards: add sparkline trend (last 7 days jobs) using Plotly mini charts
- Active jobs: add real progress bars with step labels (not just percentage)
- Recent jobs table: add status filter chips, clickable rows (entire row links to job detail)
- System health: auto-refresh every 30s, color-coded component indicators

### Job Status (significant improvements)

- Job selector: replace dropdown with a card-based job list panel on the left (like an email inbox), main detail on the right
- Checkpoint timeline: visual horizontal timeline with step icons, colored by status
- Logs: virtual scrolling for large logs, syntax highlighting, auto-scroll to bottom with "pin to bottom" toggle
- Configuration: formatted JSON viewer with syntax highlighting
- Action buttons: confirmation modals before Cancel/Cleanup
- Live WebSocket progress updates (use existing WebSocket infrastructure)

### Results Explorer

- Card grid layout instead of table (each result type as a card with preview thumbnail)
- Bulk download: select multiple results → download as zip
- Result preview: click a result to see inline preview (QC plots, DE volcano plot, etc. as images)
- Filter bar: chips for result types, searchable

### Samples Manager

- Merge with Submit page's sample adding UX: file browser + drag-and-drop upload
- Sample table: DataTable with sorting, search, bulk delete
- Validation column: green/red indicator if FASTQ file exists and is readable
- Delete confirmation modal

### References Manager

- Similar file browser for genome FASTA + annotation
- Index build progress indicator (polling until complete)
- Organism field: combo box (select existing or type custom)
- Delete confirmation modal

### Settings

- Auto-refresh health on page load
- Configuration editor: show current `.env` values (read-only) with descriptions
- Disk usage: breakdown by job (bar chart)
- Maintenance: scheduled cleanup configuration
- About section: version, build info, links to docs

---

## Implementation Order

### Step 1: Backend additions (API + Docker)
- Add `GET /api/files/browse` endpoint with directory listing
- Add `GET /api/files/validate` endpoint
- Add `DATA_DIR` volume mount to docker-compose
- Update `.env.example` with `DATA_DIR`

### Step 2: Shared components
- Create `dashboard/components/file_browser.py`
- Create `dashboard/components/file_upload.py`
- Create `dashboard/components/confirm_dialog.py`
- Create `dashboard/components/status_badge.py`

### Step 3: Submit Job page (rewrite)
- New layout with 4 card sections
- File browser integration for samples + reference
- Drag-and-drop upload zone
- Interactive sample table
- Pipeline step toggles with presets
- Sticky submit bar with validation summary

### Step 4: Home + Job Status pages
- Loading states and skeletons
- Improved job list with card-based selector
- Visual checkpoint timeline
- Formatted log viewer
- Confirmation dialogs for actions

### Step 5: Results + Samples + References pages
- Card grid for results
- File browser on Samples and References pages
- DataTable with sorting/search
- Delete confirmation dialogs
- Index build progress

### Step 6: Settings + Global polish
- Settings improvements
- Updated stylesheet with transitions, hover states
- Consistent error handling across all pages
- Tests for new components and pages

---

## Files to create/modify

**New files:**
- `api/routes/files.py` — File browser API endpoint
- `dashboard/components/__init__.py`
- `dashboard/components/file_browser.py`
- `dashboard/components/file_upload.py`
- `dashboard/components/confirm_dialog.py`
- `dashboard/components/status_badge.py`
- `tests/unit/dashboard/test_dashboard_ux.py`

**Modified files:**
- `docker-compose.yml` — Add DATA_DIR volume mount
- `.env.example` — Add DATA_DIR variable
- `api/main.py` — Include files router
- `dashboard/pages/submit.py` — Full rewrite
- `dashboard/pages/home.py` — Loading states, sparklines, improved layout
- `dashboard/pages/jobs.py` — Card selector, timeline, log viewer, confirmation dialogs
- `dashboard/pages/results.py` — Card grid, bulk download, preview
- `dashboard/pages/samples.py` — File browser, upload, DataTable
- `dashboard/pages/references.py` — File browser, progress, confirmation
- `dashboard/pages/settings.py` — Auto-refresh, config viewer, about section
- `dashboard/assets/style.css` — Comprehensive styling update
- `dashboard/api_client.py` — Add browse_files(), validate_file() functions
