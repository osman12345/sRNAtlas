# sRNAtlas API Quick Start Guide

## Installation & Setup

### 1. Install Dependencies
```bash
cd /sessions/serene-beautiful-davinci/mnt/sRNAtlas/srnatlas-production
pip install -r requirements.txt
```

### 2. Configure Environment

Create a `.env` file or export variables:
```bash
# Database (PostgreSQL)
export SRNATLAS_DATABASE_URL="postgresql://user:password@localhost:5432/srnatlas"
export SRNATLAS_DATABASE_ECHO=false

# MinIO Object Storage
export SRNATLAS_MINIO_ENDPOINT="localhost:9000"
export SRNATLAS_MINIO_ACCESS_KEY="minioadmin"
export SRNATLAS_MINIO_SECRET_KEY="minioadmin"
export SRNATLAS_MINIO_BUCKET_NAME="srnatlas"

# Redis (for Celery task queue)
export SRNATLAS_REDIS_URL="redis://localhost:6379"

# Application Settings
export SRNATLAS_ENVIRONMENT="development"
export SRNATLAS_DEBUG=true
export SRNATLAS_APP_VERSION="2.0.0"

# Pipeline Configuration
export SRNATLAS_PIPELINE_MAX_UPLOAD_SIZE_MB=5000
export SRNATLAS_PIPELINE_MAX_CONCURRENT_JOBS=3
```

### 3. Start the API Server

```bash
# Development (auto-reload)
python -m api.main

# Production with Gunicorn
gunicorn api.main:app --workers 4 --worker-class uvicorn.workers.UvicornWorker --bind 0.0.0.0:8000
```

The API will start on http://localhost:8000

## Using the API

### Interactive Documentation
- **Swagger UI** (recommended): http://localhost:8000/docs
- **ReDoc** (alternative): http://localhost:8000/redoc
- **OpenAPI JSON**: http://localhost:8000/openapi.json

### Health Check
```bash
curl http://localhost:8000/health
```

### Example: Create and Manage a Job

**1. Upload Sample Files**
```bash
curl -X POST http://localhost:8000/api/samples/upload \
  -F "file=@sample.fastq" \
  -F "name=Sample001"
```

**2. Create a Job**
```bash
curl -X POST http://localhost:8000/api/jobs \
  -H "Content-Type: application/json" \
  -d '{
    "name": "Analysis Job 001",
    "pipeline_config": {
      "qc": true,
      "alignment": true,
      "counting": true,
      "analysis": true
    },
    "sample_ids": []
  }'
```

**3. Check Job Status**
```bash
curl http://localhost:8000/api/jobs/{job_id}
```

**4. Get Job Results Summary**
```bash
curl http://localhost:8000/api/results/job/{job_id}/summary
```

**5. Download Result File**
```bash
curl http://localhost:8000/api/results/{result_id}/download -o result.json
```

## File Structure

```
api/
├── __init__.py                # Package exports
├── main.py                    # FastAPI application factory
├── deps.py                    # Dependency injection (database, settings, MinIO)
├── models/
│   └── database.py           # SQLAlchemy ORM models (from config)
├── schemas/
│   └── jobs.py               # Pydantic request/response schemas (from config)
├── routes/
│   ├── __init__.py
│   ├── jobs.py               # Job CRUD endpoints
│   ├── samples.py            # Sample upload/management
│   ├── references.py         # Reference genome management
│   └── results.py            # Result download & summaries
├── services/                 # Business logic (optional, exists but not required)
└── websocket/                # WebSocket support (optional)
```

## Core Files Created

1. **`api/deps.py`** - Dependency injection
   - `get_db()` - Database sessions
   - `get_settings_dep()` - Application settings
   - `get_minio_client()` - MinIO client
   - `init_session_factory()` - Session factory initialization

2. **`api/main.py`** - FastAPI application
   - `create_app()` - Factory function
   - Startup/shutdown hooks
   - Route registration
   - Middleware setup

3. **`api/routes/jobs.py`** - Job management (7 endpoints)
   - Create, list, get, cancel jobs
   - Access logs, results, checkpoints

4. **`api/routes/samples.py`** - Sample management (4 endpoints)
   - Upload FASTQ files
   - List, get, delete samples

5. **`api/routes/references.py`** - Reference genomes (6 endpoints)
   - Create references
   - Upload FASTA files
   - Build bowtie2 indices
   - Manage reference records

6. **`api/routes/results.py`** - Results (4 endpoints)
   - Download result files
   - Get aggregated job summaries
   - List and retrieve results

## Common Tasks

### Start Fresh Database
```bash
python -c "from api.models.database import init_db; from config import get_settings; \
s = get_settings(); init_db(s.database.postgres_url); print('Database initialized')"
```

### Create a Sample Reference
```bash
curl -X POST http://localhost:8000/api/references \
  -H "Content-Type: application/json" \
  -d '{
    "name": "Human hg38",
    "organism": "Homo sapiens",
    "genome_path": "data/references/hg38.fa",
    "annotation_path": "data/references/hg38.gff"
  }'
```

### List All Jobs
```bash
curl http://localhost:8000/api/jobs?skip=0&limit=20
```

### Filter Jobs by Status
```bash
curl "http://localhost:8000/api/jobs?status=running&limit=50"
```

### Get Job Logs
```bash
curl http://localhost:8000/api/jobs/{job_id}/logs?level=ERROR
```

## Troubleshooting

### Database Connection Error
- Verify PostgreSQL is running
- Check `SRNATLAS_DATABASE_URL` environment variable
- Ensure database exists: `createdb srnatlas`

### MinIO Connection Error
- Verify MinIO is running (default: localhost:9000)
- Check credentials in environment variables
- Ensure minio Python package is installed

### Port Already in Use
```bash
# Use a different port
python -m api.main --port 8001

# Or kill the process using port 8000
lsof -i :8000 | grep LISTEN | awk '{print $2}' | xargs kill -9
```

### Import Errors
```bash
# Ensure you're in the correct directory
cd /sessions/serene-beautiful-davinci/mnt/sRNAtlas/srnatlas-production

# Verify Python path
python -c "import sys; sys.path.insert(0, '.'); from api.main import app; print('OK')"
```

## Testing

### Run All Tests
```bash
pytest tests/ -v
```

### Test Specific Endpoint
```bash
pytest tests/test_jobs.py::test_create_job -v
```

### Test with Coverage
```bash
pytest tests/ --cov=api --cov-report=html
```

## Documentation

- **Full API Reference**: See `API_DOCUMENTATION.md`
- **Build Summary**: See `API_BUILD_SUMMARY.md`
- **Configuration**: See `config.py`
- **Database Models**: See `api/models/database.py`
- **Data Schemas**: See `api/schemas/jobs.py`

## Key Features

✅ 23 REST API endpoints  
✅ Full CRUD operations for jobs, samples, references, and results  
✅ File upload/download with size validation  
✅ Job progress tracking via execution checkpoints  
✅ Comprehensive error handling  
✅ Pagination and filtering support  
✅ Logging throughout all operations  
✅ Type hints and docstrings  
✅ Dependency injection for testing  
✅ MinIO integration for object storage  
✅ PostgreSQL persistence  
✅ Celery task queue integration hooks  

## Next Steps

1. **Start the server**: `python -m api.main`
2. **Open Swagger UI**: http://localhost:8000/docs
3. **Try the endpoints**: Create jobs, upload samples, manage references
4. **Integrate workers**: Implement Celery tasks in `workers/tasks/`
5. **Add authentication**: Use FastAPI security dependencies
6. **Deploy**: Configure for production environment

For detailed information, see the comprehensive `API_DOCUMENTATION.md` file.
