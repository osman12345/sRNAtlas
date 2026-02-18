"""
WebSocket connection manager for sRNAtlas job monitoring.

Handles WebSocket connections for real-time job status updates.
"""

import logging
from typing import Dict, List

from fastapi import WebSocket

logger = logging.getLogger(__name__)


class ConnectionManager:
    """
    Manages WebSocket connections for real-time job updates.

    Maintains a dictionary of active connections grouped by job_id,
    allowing broadcast of updates to all clients monitoring a specific job.
    """

    def __init__(self):
        """Initialize the connection manager with empty connections dict."""
        self.active_connections: Dict[str, List[WebSocket]] = {}

    async def connect(self, websocket: WebSocket, job_id: str) -> None:
        """
        Accept a WebSocket connection and store it.

        Args:
            websocket: The WebSocket connection to accept and store.
            job_id: The job ID this connection is monitoring.
        """
        await websocket.accept()

        if job_id not in self.active_connections:
            self.active_connections[job_id] = []

        self.active_connections[job_id].append(websocket)
        logger.info(f"WebSocket connected for job {job_id}. Total connections: {len(self.active_connections[job_id])}")

    async def disconnect(self, websocket: WebSocket, job_id: str) -> None:
        """
        Remove a WebSocket connection.

        Args:
            websocket: The WebSocket connection to remove.
            job_id: The job ID the connection was monitoring.
        """
        if job_id in self.active_connections:
            self.active_connections[job_id].remove(websocket)

            # Clean up empty job connection lists
            if len(self.active_connections[job_id]) == 0:
                del self.active_connections[job_id]

            logger.info(f"WebSocket disconnected for job {job_id}")

    async def send_job_update(self, job_id: str, data: dict) -> None:
        """
        Send a JSON update to all connections for a specific job.

        Args:
            job_id: The job ID to send the update for.
            data: The update data to send as JSON.
        """
        if job_id not in self.active_connections:
            return

        disconnected_clients = []

        for connection in self.active_connections[job_id]:
            try:
                await connection.send_json(data)
            except Exception as e:
                logger.warning(f"Failed to send update to connection: {e}")
                disconnected_clients.append(connection)

        # Remove disconnected clients
        for client in disconnected_clients:
            await self.disconnect(client, job_id)

    async def broadcast(self, data: dict) -> None:
        """
        Send a message to all active connections across all jobs.

        Args:
            data: The data to broadcast as JSON.
        """
        all_disconnected = []

        for job_id, connections in self.active_connections.items():
            disconnected_clients = []

            for connection in connections:
                try:
                    await connection.send_json(data)
                except Exception as e:
                    logger.warning(f"Failed to broadcast to connection: {e}")
                    disconnected_clients.append(connection)

            # Track disconnected clients for cleanup
            for client in disconnected_clients:
                all_disconnected.append((client, job_id))

        # Remove all disconnected clients
        for client, job_id in all_disconnected:
            await self.disconnect(client, job_id)

    def get_connection_count(self, job_id: str = None) -> int:
        """
        Get the number of active connections.

        Args:
            job_id: Optional job ID to get count for. If None, returns total across all jobs.

        Returns:
            The number of active connections.
        """
        if job_id is not None:
            return len(self.active_connections.get(job_id, []))

        total = sum(len(connections) for connections in self.active_connections.values())
        return total


# Global singleton instance
manager = ConnectionManager()
