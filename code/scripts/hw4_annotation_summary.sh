#!/usr/bin/env bash
set -e

out=${3:-results/homework4}
mkdir -p "$out"

compleasm run -a "$1" -o "$out/compleasm_iso1" -t 16 -l diptera --odb odb10
compleasm run -a "$2" -o "$out/compleasm_flybase" -t 16 -l diptera --odb odb10

for assembly in iso1 flybase; do
    printf '\n%s\n' "$assembly"
    cat "$out/compleasm_$assembly/summary.txt"
done
