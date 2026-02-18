"""
Celery application configuration for sRNAtlas pipeline worker.

Initializes the Celery app with Redis broker and result backend,
configures task serialization, timeouts, periodic beats, and auto-discovers tasks.
"""

from celery import Celery
from celery.schedules import crontab
from config import get_settings

# Get configuration settings
settings = get_settings()

# Create Celery app instance
app = Celery("srnatlas")

# Compute task time limits from settings
soft_limit = settings.pipeline.job_timeout_hours * 3600
hard_limit = soft_limit + 3600  # 1 hour grace after soft limit

# Configure broker and result backend from settings
app.conf.update(
    # Broker and backend
    broker_url=settings.redis.url,
    result_backend=settings.redis.url,

    # Serialization
    task_serializer="json",
    result_serializer="json",
    accept_content=["json"],

    # Timezone
    timezone="UTC",

    # Task tracking
    task_track_started=True,

    # Worker concurrency
    worker_concurrency=2,

    # Task time limits (from config)
    task_soft_time_limit=soft_limit,
    task_time_limit=hard_limit,

    # Periodic tasks (Celery Beat)
    beat_schedule={
        "check-stale-jobs": {
            "task": "workers.tasks.cleanup.check_stale_jobs",
            "schedule": crontab(minute="*/15"),  # Every 15 minutes
        },
        "cleanup-old-jobs": {
            "task": "workers.tasks.cleanup.cleanup_old_jobs",
            "schedule": crontab(hour=3, minute=0),  # Daily at 3 AM
            "kwargs": {"max_age_days": 30, "keep_results": True},
        },
    },

    # Worker prefetch (1 pipeline task at a time per worker)
    worker_prefetch_multiplier=1,

    # Late acknowledgment — re-deliver task if worker crashes
    task_acks_late=True,
    task_reject_on_worker_lost=True,
)

# Auto-discover tasks from workers.tasks module
app.autodiscover_tasks(["workers.tasks"])


@app.task(bind=True)
def debug_task(self):
    """Debug task for Celery testing."""
    print(f"Request: {self.request!r}")
