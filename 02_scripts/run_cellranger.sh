#!/usr/bin/env bash
set -euo pipefail

# Parameterized upstream 10x Genomics Cell Ranger count runner
# Usage: bash 02_scripts/run_cellranger.sh [SAMPLE] [FASTQS_DIR] [REF_DIR] [CORES] [MEM_GB]

SAMPLE="${1:-pbmc_1k_v3}"
FASTQS_DIR="${2:-00_rawdata/pbmc_1k_v3_fastqs}"
REF_DIR="${3:-${CELLRANGER_REF:-/path/to/refdata-gex-GRCh38-2024-A}}"
CORES="${4:-32}"
MEM_GB="${5:-128}"
RUN_ID="${SAMPLE}_out"

[[ "${FASTQS_DIR}" = /* ]] || FASTQS_DIR="$(pwd)/${FASTQS_DIR}"
[[ "${REF_DIR}" = /* ]] || REF_DIR="$(pwd)/${REF_DIR}"

if [ ! -d "${FASTQS_DIR}" ]; then
  echo "ERROR: FASTQ directory not found: ${FASTQS_DIR}" >&2
  exit 1
fi
if [ ! -d "${REF_DIR}" ]; then
  echo "ERROR: Transcriptome reference not found: ${REF_DIR}" >&2
  exit 1
fi

mkdir -p 01_results logs
cd 01_results

cellranger count \
  --id="${RUN_ID}" \
  --transcriptome="${REF_DIR}" \
  --fastqs="${FASTQS_DIR}" \
  --sample="${SAMPLE}" \
  --create-bam=false \
  --localcores="${CORES}" \
  --localmem="${MEM_GB}"
