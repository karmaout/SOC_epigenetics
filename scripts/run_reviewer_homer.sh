#!/usr/bin/env bash
set -euo pipefail
work=/gpfs/home/tqin/organized/projects/SOC_reviewer_revision_20261108
export PATH=/gpfs/home/tqin/software/homer/bin:$PATH
idx=${LSB_JOBINDEX:?Run as an LSF array}
IFS=$'\t' read -r region set_name background < <(sed -n "${idx}p" "$work/jobs.tsv")
input="$work/inputs/${region}_${set_name}.bed"
output="$work/results/${region}_${set_name}_${background}"
[[ -s "$input" && ! -e "$output/knownResults.txt" ]]
args=("$input" /gpfs/home/tqin/mRatBN7/fasta/genome.fa "$output" -size 200 -nomotif -p 4)
if [[ "$background" == accessible ]]; then args+=(-bg "$work/inputs/${region}_accessible_background.bed"); fi
printf '%q ' findMotifsGenome.pl "${args[@]}"
printf '\n'
findMotifsGenome.pl "${args[@]}"
test -s "$output/knownResults.txt"
sha256sum "$input" "$output/knownResults.txt" > "$output/checksums.txt"
