# sRNAtlas REST API Documentation

## Overview

The sRNAtlas REST API provides endpoints for managing small RNA analysis jobs, sample data, reference genomes, and result retrieval. The API is built with FastAPI and supports full CORS for integration with web-based dashboards.

## Quick Start

### Running the API

```bash
# Install dependencies
pip install -r requirements.txt

# Run the development server
python -m api.main

# Or with custom settings
SRNATLAS_ENVIRONMENT=production SRNATLAS_DEBUG=false python -m api.main
```

The API will start on `http://localhost:8000`

### Documentation URLs

- **Swagger UI**: http://localhost:8000/docs
- **ReDoc**: http://localhost:8000/redoc
- **OpenAPI Schema**: http://localhost:8000/openapi.json

## Architecture

### Module Structure

```
api/
├── __init__.py           # Package initialization
├── main.py               # FastAPI application factory
├── deps.py               # Dependency injection (database, settings, MinIO)
├── models/
│   ├── __init__.py
│   └── database.py       # SQLAlchemy ORM models (Job, Sample, Result, etc.)
├── schemas/
│   ├── __init__.py
│   └── jobs.py           # Pydantic request/response schemas
├── routes/
│   ├── __init__.py
│   ├── jobs.py           # Job management endpoints
│   ├── samples.py        # Sample upload and management endpoints
│   ├── references.py     # Reference genome management endpoints
│   └── results.py        # Result download and summary endpoints
├── services/             # Business logic services
└── websocket/            # WebSocket connections for real-time updates
```

### Key Components

#### api/main.py
- **create_app()**: Factory function to create FastAPI application
- **lifespan()**: Async context manager for startup/shutdown events
- Initializes database, session factory, and MinIO bucket
- Registers all route routers
- Adds CORS middleware

#### api/deps.py
- **get_db()**: Yields SQLAlchemy sessions for database operations
- **get_settings_dep()**: Returns cached application settings
- **get_minio_client()**: Creates MinIO client for object storage
- **init_session_factory()**: Initializes global session factory at startup

## API Endpoints

### Health & Root Endpoints

#### GET /health
Health check endpoint.

**Response:**
```json
{
  "status": "healthy",
  "app_name": "sRNAtlas",
  "version": "2.0.0",
  "environment": "production"
}
```

#### GET /
Root endpoint with API information.

**Response:**
```json
{
  "name": "sRNAtlas API",
  "version": "2.0.0",
  "description": "REST API for sRNAtlas small RNA analysis platform"
}
```

---

## Jobs Endpoints

### POST /api/jobs
Create a new analysis job.

**Request Body:**
```json
{
  "name": "Sample Analysis 001",
  "pipeline_config": {
    "qc": true,
    "alignment": true,
    "counting": true,
    "analysis": true
  },
  "sample_ids": ["uuid1", "uuid2"]
}
```

**Response (201):**
```json
{
  "id": "550e8400-e29b-41d4-a716-446655440000",
  "name": "Sample Analysis 001",
  "status": "queued",
  "pipeline_config": {...},
  "created_at": "2024-02-16T10:30:00Z",
  "started_at": null,
  "completed_at": null,
  "error_message": null,
  "progress": {}
}
```

### GET /api/jobs
List all jobs with optional filtering.

**Query Parameters:**
- `status` (optional): Filter by job status (queued, running, completed, failed, cancelled)
- `skip` (default: 0): Pagination offset
- `limit` (default: 20, max: 100): Number of results to return

**Response:**
```json
{
  "jobs": [...],
  "total": 42
}
```

### GET /api/jobs/{job_id}
Get detailed information about a specific job, including progress metrics.

**Response:**
```json
{
  "id": "550e8400-e29b-41d4-a716-446655440000",
  "name": "Sample Analysis 001",
  "status": "running",
  "pipeline_config": {...},
  "created_at": "2024-02-16T10:30:00Z",
  "started_at": "2024-02-16T10:32:00Z",
  "completed_at": null,
  "error_message": null,
  "progress": {
    "qc": {
      "status": "completed",
      "started_at": "2024-02-16T10:32:00Z",
      "completed_at": "2024-02-16T10:35:00Z"
    },
    "alignment": {
      "status": "running",
      "started_at": "2024-02-16T10:35:01Z",
      "completed_at": null
    }
  }
}
```

### DELETE /api/jobs/{job_id}
Cancel a job and revoke associated Celery tasks.

**Response (204):** No content

### GET /api/jobs/{job_id}/logs
Get execution logs for a job.

**Query Parameters:**
- `level` (optional): Filter by log level (DEBUG, INFO, WARNING, ERROR, CRITICAL)
- `skip` (default: 0): Pagination offset
- `limit` (default: 100, max: 1000): Number of results

**Response:**
```json
[
  {
    "id": "uuid",
    "level": "INFO",
    "message": "QC step completed successfully",
    "timestamp": "2024-02-16T10:35:00Z"
  }
]
```

### GET /api/jobs/{job_id}/results
Get all results for a job.

**Query Parameters:**
- `result_type` (optional): Filter by type (qc, alignment, counting, etc.)

**Response:**
```json
[
  {
    "id": "uuid",
    "result_type": "qc",
    "file_path": "/results/job1/qc_report.json",
    "summary": {"total_reads": 1000000, "passed_qc": 950000},
    "created_at": "2024-02-16T10:35:00Z"
  }
]
```

### GET /api/jobs/{job_id}/checkpoints
Get execution checkpoints showing pipeline rule progress.

**Response:**
```json
[
  {
    "id": "uuid",
    "rule_name": "quality_control",
    "status": "completed",
    "started_at": "2024-02-16T10:32:00Z",
    "completed_at": "2024-02-16T10:35:00Z",
    "log_text": "QC checkpoint log..."
  }
]
```

---

## Samples Endpoints

### POST /api/samples/upload
Upload a FASTQ sample file.

**Request (multipart/form-data):**
- `file`: FASTQ file to upload
- `name`: Sample name (query parameter)

**Response (201):**
```json
{
  "id": "550e8400-e29b-41d4-a716-446655440001",
  "name": "Sample 001",
  "fastq_path": "data/uploads/sample001.fastq",
  "metadata": {
    "original_filename": "sample001.fastq",
    "size_bytes": 1500000
  },
  "created_at": "2024-02-16T10:30:00Z"
}
```

### GET /api/samples
List all uploaded samples.

**Query Parameters:**
- `skip` (default: 0): Pagination offset
- `limit` (default: 20, max: 100): Number of results

**Response:**
```json
[
  {
    "id": "uuid",
    "name": "Sample 001",
    "fastq_path": "data/uploads/sample001.fastq",
    "metadata": {...},
    "created_at": "2024-02-16T10:30:00Z"
  }
]
```

### GET /api/samples/{sample_id}
Get sample details.

**Response:**
```json
{
  "id": "550e8400-e29b-41d4-a716-446655440001",
  "name": "Sample 001",
  "fastq_path": "data/uploads/sample001.fastq",
  "metadata": {...},
  "created_at": "2024-02-16T10:30:00Z"
}
```

### DELETE /api/samples/{sample_id}
Delete a sample and remove its file.

**Response (204):** No content

---

## References Endpoints

### POST /api/references
Create a new reference genome record.

**Request Body:**
```json
{
  "name": "Human hg38",
  "organism": "Homo sapiens",
  "genome_path": "data/references/hg38.fa",
  "annotation_path": "data/references/hg38.gff"
}
```

**Response (201):**
```json
{
  "id": "550e8400-e29b-41d4-a716-446655440002",
  "name": "Human hg38",
  "organism": "Homo sapiens",
  "genome_path": "data/references/hg38.fa",
  "annotation_path": "data/references/hg38.gff",
  "index_prefix": null,
  "created_at": "2024-02-16T10:30:00Z"
}
```

### POST /api/references/upload
Upload a reference FASTA file.

**Request (multipart/form-data):**
- `file`: FASTA file to upload

**Response (201):**
```json
{
  "message": "File uploaded successfully",
  "filename": "hg38.fa",
  "path": "data/references/hg38.fa",
  "size_bytes": 3200000000
}
```

### POST /api/references/{ref_id}/build-index
Trigger bowtie2 index building for a reference.

**Response:**
```json
{
  "status": "building",
  "ref_id": "550e8400-e29b-41d4-a716-446655440002",
  "message": "Index building task dispatched"
}
```

### GET /api/references
List all references.

**Query Parameters:**
- `skip` (default: 0): Pagination offset
- `limit` (default: 20, max: 100): Number of results

**Response:**
```json
[
  {
    "id": "uuid",
    "name": "Human hg38",
    "organism": "Homo sapiens",
    "genome_path": "data/references/hg38.fa",
    "annotation_path": "data/references/hg38.gff",
    "index_prefix": "data/references/hg38",
    "created_at": "2024-02-16T10:30:00Z"
  }
]
```

### GET /api/references/{ref_id}
Get reference details.

### DELETE /api/references/{ref_id}
Delete a reference and remove associated files.

**Response (204):** No content

---

## Results Endpoints

### GET /api/results/{result_id}/download
Download a result file.

**Response:** File as attachment

### GET /api/results/job/{job_id}/summary
Get aggregated summary of all results for a job.

**Response:**
```json
{
  "job_id": "550e8400-e29b-41d4-a716-446655440000",
  "job_name": "Sample Analysis 001",
  "job_status": "completed",
  "job_created_at": "2024-02-16T10:30:00Z",
  "job_started_at": "2024-02-16T10:32:00Z",
  "job_completed_at": "2024-02-16T11:45:00Z",
  "total_results": 5,
  "results_by_type": {
    "qc": [...],
    "alignment": [...],
    "counting": [...]
  },
  "result_type_counts": {
    "qc": 1,
    "alignment": 2,
    "counting": 2
  },
  "pipeline_config": {...},
  "error_message": null
}
```

### GET /api/results
List all results with optional filtering.

**Query Parameters:**
- `result_type` (optional): Filter by type
- `job_id` (optional): Filter by job
- `skip` (default: 0): Pagination offset
- `limit` (default: 20, max: 100): Number of results

### GET /api/results/{result_id}
Get result details.

---

## Error Handling

All endpoints return standard HTTP status codes and error responses:

```json
{
  "detail": "Error description message"
}
```

### Status Codes

- **200**: Success
- **201**: Created
- **204**: No Content
- **400**: Bad Request (validation error)
- **404**: Not Found
- **409**: Conflict (e.g., duplicate reference name)
- **413**: Payload Too Large (file exceeds max size)
- **500**: Internal Server Error

---

## Configuration

Configuration is managed via environment variables with `SRNATLAS_` prefix. See `config.py` for all available settings.

### Key Settings

```bash
# Database
SRNATLAS_DATABASE_URL=postgresql://user:pass@localhost:5432/srnatlas

# MinIO Object Storage
SRNATLAS_MINIO_ENDPOINT=localhost:9000
SRNATLAS_MINIO_ACCESS_KEY=minioadmin
SRNATLAS_MINIO_SECRET_KEY=minioadmin
SRNATLAS_MINIO_BUCKET_NAME=srnatlas

# Redis (for Celery)
SRNATLAS_REDIS_URL=redis://localhost:6379

# Pipeline
SRNATLAS_PIPELINE_MAX_UPLOAD_SIZE_MB=5000
SRNATLAS_PIPELINE_MAX_CONCURRENT_JOBS=3
SRNATLAS_PIPELINE_JOB_TIMEOUT_HOURS=24
```

---

## Dependencies

### Database
- SQLAlchemy 2.0 with PostgreSQL
- Alembic for migrations

### Task Queue
- Celery with Redis broker
- Dispatches pipeline tasks asynchronously

### Storage
- MinIO for object storage (downloads, logs, results)

### Web Framework
- FastAPI with Uvicorn
- Pydantic for data validation

---

## Development

### Running Tests

```bash
pytest tests/ -v
```

### Code Style

```bash
black api/
flake8 api/
mypy api/
```

### Adding New Endpoints

1. Create route handler in appropriate file under `api/routes/`
2. Add request/response schemas in `api/schemas/jobs.py`
3. Use `Depends(get_db)` for database access
4. Include proper logging and error handling
5. Add route to `app.include_router()` in `api/main.py`

---

## Security Considerations

- All endpoints validate input with Pydantic schemas
- Database queries use parameterized statements (SQLAlchemy)
- File uploads are size-limited
- CORS is configured for development (modify for production)
- Consider adding authentication/authorization for production

---

## Production Deployment

For production deployment:

1. Set `SRNATLAS_ENVIRONMENT=production`
2. Set `SRNATLAS_DEBUG=false`
3. Use HTTPS with proper SSL certificates
4. Configure allowed CORS origins
5. Use a production WSGI server (Gunicorn)
6. Set up proper logging and monitoring
7. Configure database connection pooling
8. Use strong MinIO credentials
9. Implement rate limiting

Example production startup:

```bash
gunicorn api.main:app \
  --workers 4 \
  --worker-class uvicorn.workers.UvicornWorker \
  --bind 0.0.0.0:8000 \
  --access-logfile - \
  --error-logfile -
```
