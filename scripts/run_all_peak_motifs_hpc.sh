#!/usr/bin/env bash
set -euo pipefail
work=/gpfs/home/tqin/organized/projects/SOC_all_peaks_motifs_20261108
export PATH=/gpfs/home/tqin/software/homer/bin:$PATH
idx=${LSB_JOBINDEX:?Run as an LSF job array}
case "$idx" in
  1) region=BLA ;;
  2) region=PC ;;
  *) exit 2 ;;
esac
output="$work/homer/$region"
[[ -s "$work/inputs/${region}_all_peaks.fa" && ! -e "$output/knownResults.txt" ]]
mkdir -p "$output"
hostname
date -u
findMotifs.pl "$work/inputs/${region}_all_peaks.fa" fasta "$output" \
  -fastaBg "$work/inputs/shared_genomic_background.fa" \
  -nomotif -nogo -b -mset all -p 16 -nofacts -keepFiles
python3 "$work/validate_all_peak_motifs.py" "$work" "$region"
date -u
