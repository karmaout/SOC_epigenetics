#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: bash remote_count_bla_pc_consensus_primary.sh REMOTE_WORKDIR" >&2
  exit 2
fi

WORKDIR="$1"
CONSENSUS="${WORKDIR}/inputs/BLA_PC_consensus_peaks.bed"
SUBSET_DIR="${WORKDIR}/vglut1_fragments_by_sample"
COUNT_DIR="${WORKDIR}/consensus_counts_primary"
QC_DIR="${WORKDIR}/qc"
THREADS="${LSB_DJOB_NUMPROC:-4}"

if [[ ! -s "$CONSENSUS" ]]; then
  echo "Missing consensus BED: $CONSENSUS" >&2
  exit 1
fi
if [[ ! -d "$SUBSET_DIR" ]]; then
  echo "Missing VGLUT1 fragment subsets: $SUBSET_DIR" >&2
  exit 1
fi

mkdir -p "$COUNT_DIR" "$QC_DIR"
if compgen -G "${COUNT_DIR}/*.counts.tsv" >/dev/null; then
  echo "Primary-contig count outputs already exist; refusing to overwrite." >&2
  exit 1
fi

export LC_ALL=C

count_one_sample() {
  local bed="$1"
  local sample
  local output
  local expected_rows
  local observed_rows

  sample=$(basename "$bed" .bed)
  output="${COUNT_DIR}/${sample}.counts.tsv"

  awk '
    BEGIN { FS = OFS = "\t" }
    FNR == NR {
      keep_chromosome[$1] = 1
      next
    }
    ($1 in keep_chromosome) {
      print $1, $2, $3
    }
  ' "$CONSENSUS" "$bed" |
    bedtools intersect \
      -sorted \
      -a "$CONSENSUS" \
      -b - \
      -c > "$output"

  expected_rows=$(wc -l < "$CONSENSUS")
  observed_rows=$(wc -l < "$output")
  if [[ "$observed_rows" -ne "$expected_rows" ]]; then
    echo "${sample}: expected ${expected_rows} rows, found ${observed_rows}" >&2
    exit 1
  fi
}

mapfile -d '' sample_beds < <(
  find "$SUBSET_DIR" -maxdepth 1 -type f -name '*.bed' -print0 |
    sort -z
)
if [[ "${#sample_beds[@]}" -ne 24 ]]; then
  echo "Expected 24 sample BED files, found ${#sample_beds[@]}" >&2
  exit 1
fi

echo "[$(date -Is)] Counting ${#sample_beds[@]} samples on consensus chromosomes"
batch_size="$THREADS"
for ((i = 0; i < ${#sample_beds[@]}; i += batch_size)); do
  pids=()
  for ((j = i; j < i + batch_size && j < ${#sample_beds[@]}; j++)); do
    count_one_sample "${sample_beds[$j]}" &
    pids+=("$!")
  done
  for pid in "${pids[@]}"; do
    wait "$pid"
  done
done

count_files=$(find "$COUNT_DIR" -maxdepth 1 -type f -name '*.counts.tsv' | wc -l)
if [[ "$count_files" -ne 24 ]]; then
  echo "Expected 24 count files, found ${count_files}" >&2
  exit 1
fi

{
  echo -e "metric\tvalue"
  echo -e "completed_at\t$(date -Is)"
  echo -e "consensus_peaks\t$(wc -l < "$CONSENSUS")"
  echo -e "samples\t${count_files}"
  echo -e "non_consensus_contigs_filtered\ttrue"
} > "${QC_DIR}/primary_recount_manifest.tsv"

echo "[$(date -Is)] Primary-contig consensus recount complete"
