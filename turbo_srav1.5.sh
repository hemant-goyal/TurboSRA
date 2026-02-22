#!/bin/bash

# ==============================================================================
# TurboSRA v1.4: Smart ENA/NCBI Routing (Mac/Linux Compatible)
# ==============================================================================

# --- Colors ---
GREEN='\033[0;32m'
BLUE='\033[0;34m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

# --- OS Detection for CPU Threads ---
if [[ "$OSTYPE" == "darwin"* ]]; then
    THREADS=$(sysctl -n hw.logicalcpu)
else
    THREADS=$(nproc)
fi

# --- Variables ---
OUTPUT_DIR="."
KEEP_SRA=false
COMPRESS=false
MODE="FULL" 

# --- Helper Functions ---
print_info() { echo -e "${BLUE}[INFO]${NC} $1"; }
print_success() { echo -e "${GREEN}[SUCCESS]${NC} $1"; }
print_error() { echo -e "${RED}[ERROR]${NC} $1"; }
print_warn() { echo -e "${YELLOW}[WARN]${NC} $1"; }

fetch_ena_url() {
    local acc=$1
    # Changed $1 to $2 to grab the actual URL column, and explicitly requested run_accession,sra_ftp
    local url=$(curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${acc}&result=read_run&fields=run_accession,sra_ftp" | tail -n +2 | awk -F'\t' '{print $2}' | tr -d '\r')
    if [[ ! -z "$url" ]]; then echo "http://$url"; fi
}

# --- Parse Arguments ---
while getopts "i:o:t:kclh" opt; do
    case $opt in
        i) INPUT_FILE="$OPTARG" ;;
        o) OUTPUT_DIR="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        k) KEEP_SRA=true ;;
        c) COMPRESS=true ;;
        l) MODE="LITE" ;; 
        h) echo "Usage: $0 -i list.txt [-o dir] [-t threads] [-c compress] [-l (allow lite)]"; exit 0 ;;
        *) exit 1 ;;
    esac
done

# --- Dependencies Check ---
command -v srapath >/dev/null 2>&1 || { print_error "srapath not found."; exit 1; }
command -v aria2c >/dev/null 2>&1 || { print_error "aria2c not found."; exit 1; }
command -v fasterq-dump >/dev/null 2>&1 || { print_error "fasterq-dump not found."; exit 1; }
command -v curl >/dev/null 2>&1 || { print_error "curl not found."; exit 1; }

if [ "$COMPRESS" = true ]; then
    if command -v pigz >/dev/null 2>&1; then
        ZIPPER="pigz -p $THREADS"
        print_info "Compression: pigz (Multi-threaded on $THREADS cores)"
    else
        ZIPPER="gzip"
        print_info "Compression: gzip (Single-threaded)"
    fi
fi

mkdir -p "$OUTPUT_DIR"

# --- Main Loop ---
while read -r accession; do
    accession=$(echo "$accession" | tr -d '\r')
    [ -z "$accession" ] && continue

    print_info "Processing $accession in [$MODE] mode..."
    URL=""

    # --- PHASE 1: SMART ROUTING ---
    if [[ "$MODE" == "FULL" ]]; then
        print_info "Querying ENA (Europe) to guarantee original quality scores..."
        URL=$(fetch_ena_url "$accession")
        
        if [[ ! -z "$URL" ]]; then
            print_success "Resolved via ENA."
        else
            print_warn "Not found in ENA. Falling back to NCBI..."
            URL=$(srapath "$accession" 2>/dev/null)
            # Filter out internal AWS cluster links
            if [[ "$URL" == *"sra-download-internal"* ]]; then URL=""; fi
        fi
    else
        print_info "Querying NCBI for fastest available format (Lite allowed)..."
        URL=$(srapath "$accession" 2>/dev/null)
        if [[ "$URL" == *"sra-download-internal"* ]]; then 
            URL=$(fetch_ena_url "$accession") 
        fi
    fi

    if [ -z "$URL" ]; then
        print_error "Could not resolve a valid URL for $accession. Skipping."
        continue
    fi

    # --- PHASE 2: DOWNLOAD ---
    print_info "Downloading..."
    aria2c -x 16 -s 16 --min-split-size=1M -d "$OUTPUT_DIR" -o "$accession.sra" "$URL"

    if [ $? -ne 0 ]; then
        print_error "Download failed."
        continue
    fi

    # --- PHASE 3: CONVERT ---
    SRA_FILE="$OUTPUT_DIR/$accession.sra"
    if [ -f "$SRA_FILE" ]; then
        print_info "Converting $accession..."
        fasterq-dump "$SRA_FILE" -O "$OUTPUT_DIR" --split-files --threads "$THREADS" --progress
        
        # --- PHASE 4: COMPRESS ---
        if [ "$COMPRESS" = true ]; then
            print_info "Compressing..."
            find "$OUTPUT_DIR" -name "${accession}*.fastq" -print0 | xargs -0 -P "$THREADS" -I {} $ZIPPER {}
        fi

        # --- PHASE 5: CLEANUP ---
        if [ "$KEEP_SRA" = false ]; then
            rm "$SRA_FILE"
            print_info "Removed intermediate .sra file."
        fi
        print_success "$accession Complete."
    fi

done < "$INPUT_FILE"
