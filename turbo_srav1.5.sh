#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# TurboSRA v1.5 (Legacy Bash Utility — patched for safety & HTTPS)
# TIP: For multi-database downloads, MD5 verification, Phred auditing, resume,
# and nf-core samplesheets, use the new v2.0 CLI: `turbosra fetch <ID>`
# ==============================================================================

# --- Colors ---
GREEN='\033[0;32m'
BLUE='\033[0;34m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

# --- OS Detection for CPU Threads ---
if [[ "${OSTYPE:-}" == "darwin"* ]]; then
    THREADS=$(sysctl -n hw.logicalcpu)
else
    THREADS=$(nproc)
fi

# --- Defaults ---
INPUT_FILE=""
OUTPUT_DIR="."
KEEP_SRA=false
COMPRESS=false
MODE="FULL"
CONNECTIONS=8

# --- Helper Functions ---
print_info()    { echo -e "${BLUE}[INFO]${NC} $1"; }
print_success() { echo -e "${GREEN}[SUCCESS]${NC} $1"; }
print_error()   { echo -e "${RED}[ERROR]${NC} $1" >&2; }
print_warn()    { echo -e "${YELLOW}[WARN]${NC} $1" >&2; }

usage() {
    cat <<EOF
Usage: $0 -i list.txt [-o dir] [-t threads] [-x connections] [-c] [-k] [-l]

Options:
  -i FILE   (Required) Text file containing one SRA/ENA accession per line
  -o DIR    Output directory (default: .)
  -t NUM    CPU threads for fasterq-dump and pigz (default: auto-detected: ${THREADS})
  -x NUM    Max aria2c connections per file (default: ${CONNECTIONS})
  -c        Compress output FASTQ files (.fastq.gz) using pigz/gzip
  -k        Keep intermediate .sra archive files after conversion
  -l        Allow LITE mode (.sralite simplified quality scores)
  -h        Show this help message and exit
EOF
}

fetch_ena_url() {
    local acc="$1"
    local url
    url=$(curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${acc}&result=read_run&fields=run_accession,sra_ftp" \
        | tail -n +2 \
        | awk -F'\t' '{print $2}' \
        | tr -d '\r' \
        | head -n 1 || true)
    if [[ -n "$url" ]]; then
        url="${url#http://}"
        url="${url#https://}"
        url="${url#ftp://}"
        echo "https://${url}"
    fi
}

# --- Parse Arguments ---
while getopts "i:o:t:x:kclh" opt; do
    case "$opt" in
        i) INPUT_FILE="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        x) CONNECTIONS="$OPTARG" ;;
        k) KEEP_SRA=true ;;
        c) COMPRESS=true ;;
        l) MODE="LITE" ;;
        h) usage; exit 0 ;;
        *) usage; exit 1 ;;
    esac
done

if [[ -z "$INPUT_FILE" ]]; then
    print_error "Missing required -i INPUT_FILE argument."
    usage
    exit 1
fi

if [[ ! -f "$INPUT_FILE" ]]; then
    print_error "Input file not found: $INPUT_FILE"
    exit 1
fi

# --- Dependencies Check ---
command -v aria2c >/dev/null 2>&1 || { print_error "aria2c not found."; exit 1; }
command -v fasterq-dump >/dev/null 2>&1 || { print_error "fasterq-dump not found."; exit 1; }
command -v curl >/dev/null 2>&1 || { print_error "curl not found."; exit 1; }
if [[ "$MODE" == "LITE" ]]; then
    command -v srapath >/dev/null 2>&1 || { print_error "srapath not found (required for -l)."; exit 1; }
fi

USE_PIGZ=false
if [[ "$COMPRESS" == true ]]; then
    if command -v pigz >/dev/null 2>&1; then
        USE_PIGZ=true
        print_info "Compression: pigz (multi-threaded on ${THREADS} cores)"
    else
        print_warn "pigz not found; falling back to single-threaded gzip."
    fi
fi

mkdir -p "$OUTPUT_DIR"

# --- Main Loop ---
while IFS= read -r raw_line || [[ -n "$raw_line" ]]; do
    accession=$(echo "$raw_line" | tr -d '\r' | awk '{print $1}')
    [[ -z "$accession" || "$accession" == \#* ]] && continue

    print_info "Processing ${accession} in [${MODE}] mode..."
    URL=""

    # --- PHASE 1: SMART ROUTING ---
    if [[ "$MODE" == "FULL" ]]; then
        print_info "Querying ENA (HTTPS) for ${accession}..."
        URL=$(fetch_ena_url "$accession")

        if [[ -n "$URL" ]]; then
            print_success "Resolved via ENA."
        elif command -v srapath >/dev/null 2>&1; then
            print_warn "Not found in ENA. Falling back to NCBI srapath..."
            URL=$(srapath "$accession" 2>/dev/null | head -n 1 || true)
            if [[ "$URL" == *"sra-download-internal"* ]]; then
                URL=""
            elif [[ "$URL" == *".sralite"* ]]; then
                print_error "NCBI returned .sralite for ${accession}; refusing under FULL mode (pass -l to allow)."
                URL=""
            fi
        fi
    else
        print_info "Querying NCBI for fastest available format (Lite allowed)..."
        URL=$(srapath "$accession" 2>/dev/null | head -n 1 || true)
        if [[ -z "$URL" || "$URL" == *"sra-download-internal"* ]]; then
            URL=$(fetch_ena_url "$accession")
        fi
    fi

    if [[ -z "$URL" ]]; then
        print_error "Could not resolve a valid URL for ${accession}. Skipping."
        continue
    fi

    # --- PHASE 2: DOWNLOAD ---
    SRA_FILE="${OUTPUT_DIR}/${accession}.sra"
    print_info "Downloading (${CONNECTIONS} connections, resume enabled)..."
    if ! aria2c -c -x "$CONNECTIONS" -s "$CONNECTIONS" --min-split-size=1M \
        --retry-wait=2 --max-tries=5 \
        -d "$OUTPUT_DIR" -o "${accession}.sra" "$URL"; then
        print_error "Download failed for ${accession}."
        continue
    fi

    # --- PHASE 3: CONVERT ---
    if [[ ! -s "$SRA_FILE" ]]; then
        print_error "Downloaded file is missing or empty: ${SRA_FILE}"
        continue
    fi

    print_info "Converting ${accession}..."
    if ! fasterq-dump "$SRA_FILE" -O "$OUTPUT_DIR" --split-files --threads "$THREADS" --progress; then
        print_error "fasterq-dump failed for ${accession}; keeping ${SRA_FILE} so nothing is lost."
        continue
    fi

    # --- PHASE 4: COMPRESS (sequential per file to avoid N^2 thread oversubscription) ---
    if [[ "$COMPRESS" == true ]]; then
        print_info "Compressing FASTQ files..."
        comp_ok=true
        shopt -s nullglob
        fq_files=("${OUTPUT_DIR}/${accession}"*.fastq)
        shopt -u nullglob
        if [[ ${#fq_files[@]} -eq 0 ]]; then
            print_error "No FASTQ files produced for ${accession}; keeping ${SRA_FILE}."
            continue
        fi
        for fq in "${fq_files[@]}"; do
            if [[ "$USE_PIGZ" == true ]]; then
                pigz -f -p "$THREADS" "$fq" || comp_ok=false
            else
                gzip -f "$fq" || comp_ok=false
            fi
        done
        if [[ "$comp_ok" != true ]]; then
            print_error "Compression failed for ${accession}; keeping ${SRA_FILE}."
            continue
        fi
    fi

    # --- PHASE 5: CLEANUP ---
    if [[ "$KEEP_SRA" == false ]]; then
        rm -f "$SRA_FILE"
        print_info "Removed intermediate .sra file."
    fi
    print_success "${accession} Complete."

done < "$INPUT_FILE"
