"""
File service for managing data in MinIO or local filesystem.

Provides abstract interface for file operations with MinIO as primary storage
and local filesystem as fallback.
"""

import logging
from abc import ABC, abstractmethod
from datetime import timedelta
from io import BytesIO
from pathlib import Path
from typing import List, Optional

import minio
from minio.error import S3Error

from config import MinIOSettings

logger = logging.getLogger(__name__)


class FileServiceBase(ABC):
    """Abstract base class for file services."""

    @abstractmethod
    async def ensure_bucket(self) -> bool:
        """
        Ensure bucket exists (create if necessary).

        Returns:
            True if bucket exists or was created, False on error.
        """
        pass

    @abstractmethod
    async def upload_file(self, file_path: Path, object_name: str) -> str:
        """
        Upload a local file to storage.

        Args:
            file_path: Path to local file to upload.
            object_name: Name/path for the object in storage.

        Returns:
            URL or path to the uploaded object.

        Raises:
            FileNotFoundError: If local file doesn't exist.
            IOError: If upload fails.
        """
        pass

    @abstractmethod
    async def upload_stream(
        self,
        file_obj,
        object_name: str,
        size: int,
        content_type: str = "application/octet-stream"
    ) -> str:
        """
        Upload a file from a stream/BytesIO object.

        Args:
            file_obj: File-like object to read from.
            object_name: Name/path for the object in storage.
            size: Size in bytes of the content.
            content_type: MIME type of the content.

        Returns:
            URL or path to the uploaded object.

        Raises:
            IOError: If upload fails.
        """
        pass

    @abstractmethod
    async def download_file(self, object_name: str, local_path: Path) -> Path:
        """
        Download a file from storage to local filesystem.

        Args:
            object_name: Name/path of the object in storage.
            local_path: Path where to save the file locally.

        Returns:
            Path to the downloaded file.

        Raises:
            FileNotFoundError: If object doesn't exist.
            IOError: If download fails.
        """
        pass

    @abstractmethod
    async def get_presigned_url(self, object_name: str, expires_hours: int = 24) -> str:
        """
        Get a presigned URL for downloading a file.

        Args:
            object_name: Name/path of the object in storage.
            expires_hours: How many hours the URL should be valid.

        Returns:
            Presigned download URL.

        Raises:
            FileNotFoundError: If object doesn't exist.
        """
        pass

    @abstractmethod
    async def delete_file(self, object_name: str) -> bool:
        """
        Delete a file from storage.

        Args:
            object_name: Name/path of the object to delete.

        Returns:
            True if deleted successfully, False otherwise.
        """
        pass

    @abstractmethod
    async def list_files(self, prefix: str = "") -> List[dict]:
        """
        List files in storage with optional prefix filter.

        Args:
            prefix: Filter to objects starting with this prefix.

        Returns:
            List of file objects with metadata (name, size, modified, etc).
        """
        pass


class MinIOFileService(FileServiceBase):
    """File service using MinIO/S3 as storage backend."""

    def __init__(self, settings: MinIOSettings):
        """
        Initialize MinIO file service.

        Args:
            settings: MinIO configuration settings.
        """
        self.settings = settings
        self.client = minio.Minio(
            endpoint=settings.endpoint,
            access_key=settings.access_key,
            secret_key=settings.secret_key,
            secure=False,  # Set to True for HTTPS in production
        )
        self.bucket_name = settings.bucket_name
        logger.info(f"Initialized MinIO client for bucket '{self.bucket_name}'")

    async def ensure_bucket(self) -> bool:
        """
        Ensure MinIO bucket exists (create if necessary).

        Returns:
            True if bucket exists or was created.
        """
        try:
            if not self.client.bucket_exists(self.bucket_name):
                self.client.make_bucket(self.bucket_name)
                logger.info(f"Created MinIO bucket: {self.bucket_name}")
            return True
        except S3Error as e:
            logger.error(f"Failed to ensure MinIO bucket: {e}")
            return False

    async def upload_file(self, file_path: Path, object_name: str) -> str:
        """
        Upload a local file to MinIO.

        Args:
            file_path: Path to local file.
            object_name: Object name in MinIO.

        Returns:
            MinIO object URL.

        Raises:
            FileNotFoundError: If file doesn't exist.
            IOError: If upload fails.
        """
        file_path = Path(file_path)

        if not file_path.exists():
            raise FileNotFoundError(f"File not found: {file_path}")

        try:
            file_size = file_path.stat().st_size
            with open(file_path, "rb") as f:
                self.client.fput_object(
                    self.bucket_name,
                    object_name,
                    file_path,
                    length=file_size,
                )
            logger.info(f"Uploaded file to MinIO: {object_name}")
            return f"minio://{self.bucket_name}/{object_name}"
        except S3Error as e:
            logger.error(f"Failed to upload file to MinIO: {e}")
            raise IOError(f"MinIO upload failed: {e}")

    async def upload_stream(
        self,
        file_obj,
        object_name: str,
        size: int,
        content_type: str = "application/octet-stream"
    ) -> str:
        """
        Upload from stream to MinIO.

        Args:
            file_obj: File-like object.
            object_name: Object name in MinIO.
            size: Size in bytes.
            content_type: MIME type.

        Returns:
            MinIO object URL.

        Raises:
            IOError: If upload fails.
        """
        try:
            self.client.put_object(
                self.bucket_name,
                object_name,
                file_obj,
                length=size,
                content_type=content_type,
            )
            logger.info(f"Uploaded stream to MinIO: {object_name}")
            return f"minio://{self.bucket_name}/{object_name}"
        except S3Error as e:
            logger.error(f"Failed to upload stream to MinIO: {e}")
            raise IOError(f"MinIO upload failed: {e}")

    async def download_file(self, object_name: str, local_path: Path) -> Path:
        """
        Download file from MinIO.

        Args:
            object_name: Object name in MinIO.
            local_path: Local path to save to.

        Returns:
            Path to downloaded file.

        Raises:
            FileNotFoundError: If object doesn't exist.
            IOError: If download fails.
        """
        local_path = Path(local_path)
        local_path.parent.mkdir(parents=True, exist_ok=True)

        try:
            self.client.fget_object(self.bucket_name, object_name, local_path)
            logger.info(f"Downloaded file from MinIO: {object_name}")
            return local_path
        except S3Error as e:
            if "does not exist" in str(e):
                raise FileNotFoundError(f"Object not found in MinIO: {object_name}")
            logger.error(f"Failed to download from MinIO: {e}")
            raise IOError(f"MinIO download failed: {e}")

    async def get_presigned_url(self, object_name: str, expires_hours: int = 24) -> str:
        """
        Get presigned download URL from MinIO.

        Args:
            object_name: Object name in MinIO.
            expires_hours: URL validity in hours.

        Returns:
            Presigned URL.

        Raises:
            FileNotFoundError: If object doesn't exist.
        """
        try:
            url = self.client.get_presigned_download_url(
                self.bucket_name,
                object_name,
                expires=timedelta(hours=expires_hours),
            )
            logger.debug(f"Generated presigned URL for: {object_name}")
            return url
        except S3Error as e:
            if "does not exist" in str(e):
                raise FileNotFoundError(f"Object not found in MinIO: {object_name}")
            logger.error(f"Failed to generate presigned URL: {e}")
            raise IOError(f"Presigned URL generation failed: {e}")

    async def delete_file(self, object_name: str) -> bool:
        """
        Delete file from MinIO.

        Args:
            object_name: Object name in MinIO.

        Returns:
            True if deleted, False otherwise.
        """
        try:
            self.client.remove_object(self.bucket_name, object_name)
            logger.info(f"Deleted file from MinIO: {object_name}")
            return True
        except S3Error as e:
            logger.error(f"Failed to delete from MinIO: {e}")
            return False

    async def list_files(self, prefix: str = "") -> List[dict]:
        """
        List files in MinIO bucket.

        Args:
            prefix: Filter by prefix.

        Returns:
            List of file metadata dicts.
        """
        try:
            objects = self.client.list_objects(self.bucket_name, prefix=prefix)
            files = []
            for obj in objects:
                files.append({
                    "name": obj.object_name,
                    "size": obj.size,
                    "last_modified": obj.last_modified.isoformat() if obj.last_modified else None,
                    "is_dir": obj.is_dir,
                })
            logger.debug(f"Listed {len(files)} files with prefix '{prefix}'")
            return files
        except S3Error as e:
            logger.error(f"Failed to list files in MinIO: {e}")
            return []


class LocalFileService(FileServiceBase):
    """File service using local filesystem as storage backend."""

    def __init__(self, storage_root: Path = None):
        """
        Initialize local file service.

        Args:
            storage_root: Root directory for file storage. Defaults to data/storage.
        """
        if storage_root is None:
            storage_root = Path("data/storage")

        self.storage_root = Path(storage_root)
        self.storage_root.mkdir(parents=True, exist_ok=True)
        logger.info(f"Initialized local file service with root: {self.storage_root}")

    async def ensure_bucket(self) -> bool:
        """
        Ensure storage directory exists.

        Returns:
            Always True.
        """
        self.storage_root.mkdir(parents=True, exist_ok=True)
        return True

    async def upload_file(self, file_path: Path, object_name: str) -> str:
        """
        Copy a file to local storage.

        Args:
            file_path: Path to source file.
            object_name: Relative path in storage.

        Returns:
            file:// URL to the file.

        Raises:
            FileNotFoundError: If source doesn't exist.
        """
        file_path = Path(file_path)

        if not file_path.exists():
            raise FileNotFoundError(f"File not found: {file_path}")

        target_path = self.storage_root / object_name
        target_path.parent.mkdir(parents=True, exist_ok=True)

        try:
            # Copy file
            import shutil
            shutil.copy2(file_path, target_path)
            logger.info(f"Uploaded file to local storage: {object_name}")
            return f"file://{target_path.absolute()}"
        except Exception as e:
            logger.error(f"Failed to upload to local storage: {e}")
            raise IOError(f"Local upload failed: {e}")

    async def upload_stream(
        self,
        file_obj,
        object_name: str,
        size: int,
        content_type: str = "application/octet-stream"
    ) -> str:
        """
        Write stream to local storage.

        Args:
            file_obj: File-like object.
            object_name: Relative path in storage.
            size: Size (ignored for local).
            content_type: MIME type (ignored for local).

        Returns:
            file:// URL to the file.

        Raises:
            IOError: If write fails.
        """
        target_path = self.storage_root / object_name
        target_path.parent.mkdir(parents=True, exist_ok=True)

        try:
            with open(target_path, "wb") as f:
                if hasattr(file_obj, "read"):
                    f.write(file_obj.read())
                else:
                    f.write(file_obj)
            logger.info(f"Uploaded stream to local storage: {object_name}")
            return f"file://{target_path.absolute()}"
        except Exception as e:
            logger.error(f"Failed to upload stream to local storage: {e}")
            raise IOError(f"Local upload failed: {e}")

    async def download_file(self, object_name: str, local_path: Path) -> Path:
        """
        Copy file from local storage.

        Args:
            object_name: Relative path in storage.
            local_path: Destination path.

        Returns:
            Path to the file.

        Raises:
            FileNotFoundError: If source doesn't exist.
        """
        source_path = self.storage_root / object_name

        if not source_path.exists():
            raise FileNotFoundError(f"Object not found in local storage: {object_name}")

        local_path = Path(local_path)
        local_path.parent.mkdir(parents=True, exist_ok=True)

        try:
            import shutil
            shutil.copy2(source_path, local_path)
            logger.info(f"Downloaded file from local storage: {object_name}")
            return local_path
        except Exception as e:
            logger.error(f"Failed to download from local storage: {e}")
            raise IOError(f"Local download failed: {e}")

    async def get_presigned_url(self, object_name: str, expires_hours: int = 24) -> str:
        """
        Get file:// URL for local file.

        Args:
            object_name: Relative path in storage.
            expires_hours: Ignored for local.

        Returns:
            file:// URL.

        Raises:
            FileNotFoundError: If file doesn't exist.
        """
        file_path = self.storage_root / object_name

        if not file_path.exists():
            raise FileNotFoundError(f"Object not found in local storage: {object_name}")

        return f"file://{file_path.absolute()}"

    async def delete_file(self, object_name: str) -> bool:
        """
        Delete file from local storage.

        Args:
            object_name: Relative path in storage.

        Returns:
            True if deleted, False otherwise.
        """
        file_path = self.storage_root / object_name

        try:
            if file_path.exists():
                file_path.unlink()
                logger.info(f"Deleted file from local storage: {object_name}")
            return True
        except Exception as e:
            logger.error(f"Failed to delete from local storage: {e}")
            return False

    async def list_files(self, prefix: str = "") -> List[dict]:
        """
        List files in local storage.

        Args:
            prefix: Filter by prefix.

        Returns:
            List of file metadata dicts.
        """
        try:
            search_path = self.storage_root / prefix if prefix else self.storage_root
            files = []

            if search_path.exists():
                for file_path in search_path.rglob("*"):
                    if file_path.is_file():
                        rel_path = file_path.relative_to(self.storage_root)
                        stat_info = file_path.stat()
                        files.append({
                            "name": str(rel_path),
                            "size": stat_info.st_size,
                            "last_modified": file_path.stat().st_mtime,
                            "is_dir": False,
                        })

            logger.debug(f"Listed {len(files)} files with prefix '{prefix}'")
            return files
        except Exception as e:
            logger.error(f"Failed to list files in local storage: {e}")
            return []


def get_file_service(settings) -> FileServiceBase:
    """
    Factory function to get appropriate file service.

    Attempts to use MinIO first, falls back to local filesystem if connection fails.

    Args:
        settings: Application settings with MinIO configuration.

    Returns:
        FileServiceBase instance (MinIOFileService or LocalFileService).
    """
    try:
        # Try to initialize MinIO
        minio_service = MinIOFileService(settings.minio)

        # Test connection
        if minio_service.client.bucket_exists(settings.minio.bucket_name):
            logger.info("Using MinIO file service")
            return minio_service

    except Exception as e:
        logger.warning(f"MinIO connection failed: {e}")

    # Fall back to local file service
    logger.warning("Falling back to local file service")
    return LocalFileService(Path("data/storage"))
