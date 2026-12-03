#!/usr/bin/env bash
set -eo pipefail

out=${2:-results/homework4}
mkdir -p "$out"
printf 'partition\tlength\tNs\tGC_percent\n' > "$out/sequences.tsv"

bioawk -c fastx '{
    len = length($seq)
    part = (len <= 100000 ? "le100kb" : "gt100kb")
    gc_pct = 100 * gc($seq)
    ns = gsub(/[Nn]/, "", $seq)
    printf "%s\t%d\t%d\t%.6f\n", part, len, ns, gc_pct
}' "$1" >> "$out/sequences.tsv"

awk 'BEGIN {print "partition\tnucleotides\tNs\tsequences"}
NR > 1 {bp[$1] += $2; ns[$1] += $3; n[$1]++}
END {
    printf "le100kb\t%d\t%d\t%d\n", bp["le100kb"], ns["le100kb"], n["le100kb"]
    printf "gt100kb\t%d\t%d\t%d\n", bp["gt100kb"], ns["gt100kb"], n["gt100kb"]
}' "$out/sequences.tsv" > "$out/genome_summary.tsv"
