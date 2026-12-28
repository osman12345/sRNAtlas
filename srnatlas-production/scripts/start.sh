#!/usr/bin/env bash
# =============================================================================
# sRNAtlas — Startup Script
# =============================================================================
# Usage:
#   ./scripts/start.sh              # Start all services
#   ./scripts/start.sh --build      # Rebuild and start
#   ./scripts/start.sh --stop       # Stop all services
#   ./scripts/start.sh --restart    # Restart all services
#   ./scripts/start.sh --status     # Show service status
#   ./scripts/start.sh --logs       # Follow logs
#   ./scripts/start.sh --clean      # Stop and remove volumes
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
COMPOSE_FILE="$PROJECT_DIR/docker-compose.yml"

# Auto-detect docker compose command (v2 plugin vs v1 standalone)
if docker compose version &>/dev/null; then
    DOCKER_COMPOSE="docker compose"
elif docker-compose version &>/dev/null; then
    DOCKER_COMPOSE="docker-compose"
else
    echo "ERROR: Neither 'docker compose' (v2) nor 'docker-compose' (v1) found."
    echo "Please install Docker Compose: https://docs.docker.com/compose/install/"
    exit 1
fi

# Colors
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

log_info()  { echo -e "${GREEN}[INFO]${NC}  $*"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC}  $*"; }
log_error() { echo -e "${RED}[ERROR]${NC} $*"; }

# Ensure .env file exists
ensure_env() {
    if [ ! -f "$PROJECT_DIR/.env" ]; then
        log_warn ".env file not found. Copying from .env.example..."
        if [ -f "$PROJECT_DIR/.env.example" ]; then
            cp "$PROJECT_DIR/.env.example" "$PROJECT_DIR/.env"
            log_info "Created .env from .env.example. Please review and update values."
        else
            log_error "No .env.example found. Please create .env manually."
            exit 1
        fi
    fi
}

# Wait for a service to become healthy
wait_for_service() {
    local service=$1
    local max_wait=${2:-60}
    local waited=0

    echo -n "  Waiting for $service..."
    while [ $waited -lt $max_wait ]; do
        if $DOCKER_COMPOSE -f "$COMPOSE_FILE" ps "$service" 2>/dev/null | grep -q "healthy"; then
            echo -e " ${GREEN}ready${NC}"
            return 0
        fi
        sleep 2
        waited=$((waited + 2))
        echo -n "."
    done
    echo -e " ${RED}timeout${NC}"
    return 1
}

# Start services
cmd_start() {
    local build_flag=""
    if [ "${1:-}" = "--build" ]; then
        build_flag="--build"
    fi

    log_info "Starting sRNAtlas services..."
    ensure_env

    cd "$PROJECT_DIR"

    # Start infrastructure first
    log_info "Starting infrastructure (postgres, redis, minio)..."
    $DOCKER_COMPOSE -f "$COMPOSE_FILE" up -d $build_flag postgres redis minio

    # Wait for infrastructure
    wait_for_service postgres 30
    wait_for_service redis 15
    wait_for_service minio 15

    # Run migrations
    log_info "Running database migrations..."
    $DOCKER_COMPOSE -f "$COMPOSE_FILE" up migrate

    # Start application services
    log_info "Starting application services..."
    $DOCKER_COMPOSE -f "$COMPOSE_FILE" up -d $build_flag api worker beat dashboard flower

    echo ""
    log_info "sRNAtlas is starting up!"
    echo ""
    echo -e "  ${BLUE}API:${NC}        http://localhost:${API_PORT:-8000}"
    echo -e "  ${BLUE}Dashboard:${NC}  http://localhost:${DASHBOARD_PORT:-8050}"
    echo -e "  ${BLUE}Flower:${NC}     http://localhost:${FLOWER_PORT:-5555}"
    echo -e "  ${BLUE}MinIO:${NC}      http://localhost:${MINIO_CONSOLE_PORT:-9001}"
    echo -e "  ${BLUE}API Docs:${NC}   http://localhost:${API_PORT:-8000}/docs"
    echo ""
}

# Stop services
cmd_stop() {
    log_info "Stopping sRNAtlas services..."
    cd "$PROJECT_DIR"
    $DOCKER_COMPOSE -f "$COMPOSE_FILE" down
    log_info "All services stopped."
}

# Restart services
cmd_restart() {
    cmd_stop
    cmd_start "${1:-}"
}

# Show status
cmd_status() {
    cd "$PROJECT_DIR"
    echo -e "${BLUE}=== sRNAtlas Service Status ===${NC}"
    echo ""
    $DOCKER_COMPOSE -f "$COMPOSE_FILE" ps
    echo ""

    # Check health endpoints
    echo -e "${BLUE}=== Health Checks ===${NC}"
    echo ""

    local api_url="http://localhost:${API_PORT:-8000}/health"
    if curl -sf "$api_url" > /dev/null 2>&1; then
        echo -e "  API:       ${GREEN}healthy${NC}"
    else
        echo -e "  API:       ${RED}unreachable${NC}"
    fi

    local dash_url="http://localhost:${DASHBOARD_PORT:-8050}"
    if curl -sf "$dash_url" > /dev/null 2>&1; then
        echo -e "  Dashboard: ${GREEN}healthy${NC}"
    else
        echo -e "  Dashboard: ${RED}unreachable${NC}"
    fi

    if $DOCKER_COMPOSE -f "$COMPOSE_FILE" exec -T redis redis-cli ping > /dev/null 2>&1; then
        echo -e "  Redis:     ${GREEN}healthy${NC}"
    else
        echo -e "  Redis:     ${RED}unreachable${NC}"
    fi

    echo ""
}

# Follow logs
cmd_logs() {
    local service="${1:-}"
    cd "$PROJECT_DIR"
    if [ -n "$service" ]; then
        $DOCKER_COMPOSE -f "$COMPOSE_FILE" logs -f "$service"
    else
        $DOCKER_COMPOSE -f "$COMPOSE_FILE" logs -f
    fi
}

# Full clean (remove volumes)
cmd_clean() {
    log_warn "This will stop all services AND delete all data (postgres, redis, minio)!"
    read -p "Are you sure? (y/N) " -n 1 -r
    echo
    if [[ $REPLY =~ ^[Yy]$ ]]; then
        cd "$PROJECT_DIR"
        $DOCKER_COMPOSE -f "$COMPOSE_FILE" down -v --remove-orphans
        log_info "All services stopped and volumes removed."
    else
        log_info "Cancelled."
    fi
}

# Main
case "${1:-}" in
    --build)
        cmd_start --build
        ;;
    --stop)
        cmd_stop
        ;;
    --restart)
        cmd_restart "${2:-}"
        ;;
    --status)
        cmd_status
        ;;
    --logs)
        cmd_logs "${2:-}"
        ;;
    --clean)
        cmd_clean
        ;;
    --help|-h)
        echo "Usage: $0 [OPTION]"
        echo ""
        echo "Options:"
        echo "  (none)      Start all services"
        echo "  --build     Rebuild images and start"
        echo "  --stop      Stop all services"
        echo "  --restart   Restart all services"
        echo "  --status    Show service status and health"
        echo "  --logs      Follow service logs (optionally specify service name)"
        echo "  --clean     Stop services and remove all data volumes"
        echo "  --help      Show this help message"
        ;;
    *)
        cmd_start
        ;;
esac
