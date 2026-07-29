#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: bash remote_recount_bla_pc_consensus.sh REMOTE_WORKDIR" >&2
  exit 2
fi

WORKDIR="$1"
INPUT_DIR="${WORKDIR}/inputs"
SUBSET_DIR="${WORKDIR}/vglut1_fragments_by_sample"
COUNT_DIR="${WORKDIR}/consensus_counts"
QC_DIR="${WORKDIR}/qc"
THREADS="${LSB_DJOB_NUMPROC:-4}"

BLA_FRAG="/gpfs/home/tqin/organized/projects/Aggregated_BLA/outs/atac_fragments.tsv.gz"
PC_FRAG="/gpfs/home/tqin/organized/projects/Aggregated_PC/outs/atac_fragments.tsv.gz"
CONSENSUS="${INPUT_DIR}/BLA_PC_consensus_peaks.bed"
BLA_MAP="${INPUT_DIR}/BLA_barcode_to_sample.tsv"
PC_MAP="${INPUT_DIR}/PC_barcode_to_sample.tsv"

for path in \
  "$BLA_FRAG" "${BLA_FRAG}.tbi" \
  "$PC_FRAG" "${PC_FRAG}.tbi" \
  "$CONSENSUS" "$BLA_MAP" "$PC_MAP"
do
  if [[ ! -s "$path" ]]; then
    echo "Missing or empty input: $path" >&2
    exit 1
  fi
done

mkdir -p "$SUBSET_DIR" "$COUNT_DIR" "$QC_DIR"
if compgen -G "${SUBSET_DIR}/*.bed" >/dev/null ||
   compgen -G "${COUNT_DIR}/*.counts.tsv" >/dev/null; then
  echo "Derived outputs already exist; refusing to append or overwrite." >&2
  exit 1
fi

export LC_ALL=C

split_fragments() {
  local region="$1"
  local fragment_file="$2"
  local barcode_map="$3"

  echo "[$(date -Is)] Splitting ${region} aggregate fragments"
  pigz -dc -p "$THREADS" "$fragment_file" |
    awk -v outdir="$SUBSET_DIR" '
      BEGIN { FS = OFS = "\t" }
      FNR == NR {
        sample_for_barcode[$1] = $2
        next
      }
      ($4 in sample_for_barcode) {
        outfile = outdir "/" sample_for_barcode[$4] ".bed"
        print $1, $2, $3 > outfile
      }
    ' "$barcode_map" -
  echo "[$(date -Is)] Finished splitting ${region}"
}

split_fragments "BLA" "$BLA_FRAG" "$BLA_MAP"
split_fragments "PC" "$PC_FRAG" "$PC_MAP"

expected_samples=$(
  awk '{print $2}' "$BLA_MAP" "$PC_MAP" |
    sort -u |
    wc -l
)
observed_samples=$(find "$SUBSET_DIR" -maxdepth 1 -type f -name '*.bed' | wc -l)
if [[ "$observed_samples" -ne "$expected_samples" ]]; then
  echo "Expected ${expected_samples} sample BED files, found ${observed_samples}" >&2
  exit 1
fi

find "$SUBSET_DIR" -maxdepth 1 -type f -name '*.bed' -print0 |
  sort -z |
  xargs -0 wc -l > "${QC_DIR}/selected_fragment_rows_by_sample.txt"

count_one_sample() {
  local bed="$1"
  local sample
  local output
  local expected_rows
  local observed_rows

  sample=$(basename "$bed" .bed)
  output="${COUNT_DIR}/${sample}.counts.tsv"
  bedtools intersect \
    -sorted \
    -a "$CONSENSUS" \
    -b "$bed" \
    -c > "$output"

  expected_rows=$(wc -l < "$CONSENSUS")
  observed_rows=$(wc -l < "$output")
  if [[ "$observed_rows" -ne "$expected_rows" ]]; then
    echo "${sample}: expected ${expected_rows} rows, found ${observed_rows}" >&2
    exit 1
  fi
}

export -f count_one_sample
export CONSENSUS COUNT_DIR

mapfile -d '' sample_beds < <(
  find "$SUBSET_DIR" -maxdepth 1 -type f -name '*.bed' -print0 |
    sort -z
)

echo "[$(date -Is)] Counting ${#sample_beds[@]} samples"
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
if [[ "$count_files" -ne "$expected_samples" ]]; then
  echo "Expected ${expected_samples} count files, found ${count_files}" >&2
  exit 1
fi

sha256sum \
  "$CONSENSUS" "$BLA_MAP" "$PC_MAP" \
  > "${QC_DIR}/input_sha256.txt"

{
  echo -e "metric\tvalue"
  echo -e "completed_at\t$(date -Is)"
  echo -e "consensus_peaks\t$(wc -l < "$CONSENSUS")"
  echo -e "samples\t${count_files}"
  echo -e "BLA_fragment_file\t${BLA_FRAG}"
  echo -e "PC_fragment_file\t${PC_FRAG}"
} > "${QC_DIR}/recount_manifest.tsv"

echo "[$(date -Is)] Consensus recount complete"
