#!/usr/bin/env bash
# run_pipeline.sh - Simple entry point for scRNA-seq pipeline

set -euo pipefail

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Function to print colored output
log_info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

log_warn() {
    echo -e "${YELLOW}[WARN]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Function to check if command exists
command_exists() {
    command -v "$1" >/dev/null 2>&1
}

# Banner
echo "============================================="
echo "  Single-Cell RNA-seq Analysis Pipeline"
echo "  Lgr5Cre SETDB1 Knockout Study"
echo "============================================="
echo ""

# Check dependencies
log_info "Checking dependencies..."

if ! command_exists Rscript; then
    log_error "R is not installed or not in PATH"
    exit 1
fi

if ! command_exists python3; then
    log_error "Python 3 is not installed or not in PATH"
    exit 1
fi

if ! command_exists make; then
    log_warn "Make is not installed. Using direct execution."
    USE_MAKE=false
else
    USE_MAKE=true
fi

log_info "Dependencies found!"

# Check if config exists
if [ ! -f "config.yaml" ]; then
    log_error "config.yaml not found in current directory"
    exit 1
fi

# Parse arguments
MODE="full"
CONFIG="config.yaml"

while [[ $# -gt 0 ]]; do
    case $1 in
        --quick)
            MODE="quick"
            shift
            ;;
        --test)
            MODE="test"
            shift
            ;;
        --config)
            CONFIG="$2"
            shift 2
            ;;
        --install)
            log_info "Installing dependencies..."
            if [ "$USE_MAKE" = true ]; then
                make install
            else
                log_error "Make is required for installation"
                exit 1
            fi
            exit 0
            ;;
        --check)
            log_info "Checking system..."
            if [ "$USE_MAKE" = true ]; then
                make check
            else
                Rscript -e 'required <- c("yaml", "logger", "Seurat", "DoubletFinder", "SCP"); missing <- required[!sapply(required, requireNamespace, quietly=TRUE)]; if(length(missing) > 0) { cat("Missing packages:", missing, "\n"); quit(status=1) } else { cat("All R packages present\n") }'
            fi
            exit 0
            ;;
        --clean)
            log_info "Cleaning output files..."
            rm -rf results/plots/* results/tables/* temp/*
            log_info "Clean complete!"
            exit 0
            ;;
        --help|-h)
            echo "Usage: $0 [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  --quick       Run pipeline without trajectory analysis (faster)"
            echo "  --test        Run test mode (skip doublets and trajectory)"
            echo "  --config FILE Use custom config file (default: config.yaml)"
            echo "  --install     Install required R and Python packages"
            echo "  --check       Check if all dependencies are installed"
            echo "  --clean       Remove output files (keeps objects)"
            echo "  --help, -h    Show this help message"
            echo ""
            echo "Examples:"
            echo "  $0                    # Run full pipeline"
            echo "  $0 --quick            # Run without trajectory"
            echo "  $0 --test             # Quick test run"
            echo "  $0 --config my.yaml   # Use custom config"
            exit 0
            ;;
        *)
            log_error "Unknown option: $1"
            echo "Use --help for usage information"
            exit 1
            ;;
    esac
done

# Create output directories
log_info "Creating output directories..."
mkdir -p results/{plots,tables,objects} temp results/cv_analysis

# Run pipeline based on mode
case $MODE in
    full)
        log_info "Starting FULL pipeline execution..."
        log_info "This will take approximately 45-90 minutes"
        if [ "$USE_MAKE" = true ]; then
            make run-full
        else
            Rscript main.R "$CONFIG"
        fi
        ;;
    quick)
        log_info "Starting QUICK pipeline execution (no trajectory)..."
        log_info "This will take approximately 20-30 minutes"
        if [ "$USE_MAKE" = true ]; then
            make run-quick
        else
            Rscript main.R "$CONFIG" --skip-trajectory
        fi
        ;;
    test)
        log_info "Starting TEST pipeline execution..."
        log_info "This will take approximately 5-10 minutes"
        if [ "$USE_MAKE" = true ]; then
            make test
        else
            Rscript main.R "$CONFIG" --skip-doublets --skip-trajectory
        fi
        ;;
esac

# Check if pipeline completed successfully
if [ $? -eq 0 ]; then
    echo ""
    log_info "============================================="
    log_info "  PIPELINE COMPLETED SUCCESSFULLY!"
    log_info "============================================="
    echo ""
    log_info "Results location:"
    log_info "  - Plots:   results/plots/"
    log_info "  - Tables:  results/tables/"
    log_info "  - Objects: results/objects/"
    log_info "  - CV:      results/cv_analysis/"
    echo ""
    log_info "Log file: pipeline.log"
    echo ""
    
    # Show summary
    if command_exists tree; then
        log_info "Output structure:"
        tree -L 2 results/
    else
        log_info "Output summary:"
        find results/ -type f | head -20
        FILE_COUNT=$(find results/ -type f | wc -l)
        log_info "Total files generated: $FILE_COUNT"
    fi
else
    echo ""
    log_error "============================================="
    log_error "  PIPELINE FAILED!"
    log_error "============================================="
    echo ""
    log_error "Check pipeline.log for details:"
    log_error "  tail -n 50 pipeline.log"
    echo ""
    exit 1
fi
