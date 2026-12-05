#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C
src=${1:-data/source}
mkdir -p data/processed output/tables output/figures output/logs
command -v bedtools >/dev/null
command -v Rscript >/dev/null
# Optional full rerun from the external deepTools matrix.
if [[ $# -ge 2 ]]; then
    python3 code/scripts/summarize_matrix.py "$2" "$src/CANTAC_allStages_kmeans6_regions.bed"
    python3 code/scripts/plot_accessibility_heatmap.py
fi
stages=(7 8 9 10 13)
printf 'Stage\tIDR_peaks\tMerged_intervals\tCovered_bp\n' > output/tables/idr_peak_summary.tsv
for stage in "${stages[@]}"; do
    input="$src/st${stage}_IDR.narrowPeak.gz"
    test -s "$input"
    gzip -cd "$input" |
        awk 'BEGIN{OFS="\t"} NF>=3 && $2>=0 && $3>$2 {print $1,$2,$3}' |
        sort -k1,1 -k2,2n > "data/processed/st${stage}_peaks.bed"
    bedtools merge -i "data/processed/st${stage}_peaks.bed" > "data/processed/st${stage}_merged.bed"
    n=$(awk 'END{print NR}' "data/processed/st${stage}_peaks.bed")
    read -r intervals bases < <(awk '{n++; bp+=$3-$2} END{print n,bp+0}' "data/processed/st${stage}_merged.bed")
    printf 'St%s\t%s\t%s\t%s\n' "$stage" "$n" "$intervals" "$bases" >> output/tables/idr_peak_summary.tsv
done
cat data/processed/st{7,8,9,10,13}_merged.bed |
    sort -k1,1 -k2,2n |
    bedtools merge > data/processed/union_regions.bed
bedtools multiinter -i data/processed/st{7,8,9,10,13}_merged.bed \
    -names St7 St8 St9 St10 St13 > data/processed/shared_segments.tsv
printf 'StageA\tStageB\tIntersection_bp\tUnion_bp\tJaccard\n' > output/tables/stage_jaccard.tsv
for a in "${stages[@]}"; do
    for b in "${stages[@]}"; do
        bedtools jaccard -nonamecheck -a "data/processed/st${a}_merged.bed" -b "data/processed/st${b}_merged.bed" |
            awk -v a="St$a" -v b="St$b" 'BEGIN{OFS="\t"} NR==2{print a,b,$1,$2,$3}' >> output/tables/stage_jaccard.tsv
    done
done
# A 'newly detected' peak has no overlap with ANY previously sampled stage.
printf 'Stage\tNewly_detected\tTotal_IDR_peaks\n' > output/tables/newly_detected.tsv
prior=data/processed/st7_merged.bed
for stage in 8 9 10 13; do
    bedtools intersect -nonamecheck -v -a "data/processed/st${stage}_peaks.bed" -b "$prior" > "data/processed/st${stage}_new.bed"
    n=$(awk 'END{print NR}' "data/processed/st${stage}_new.bed")
    total=$(awk 'END{print NR}' "data/processed/st${stage}_peaks.bed")
    printf 'St%s\t%s\t%s\n' "$stage" "$n" "$total" >> output/tables/newly_detected.tsv
    cat "$prior" "data/processed/st${stage}_merged.bed" |
        sort -k1,1 -k2,2n | bedtools merge > "data/processed/prior_through_st${stage}.bed"
    prior="data/processed/prior_through_st${stage}.bed"
done
{
    bedtools --version
    Rscript --version
    printf 'Union regions: '
    awk 'END{print NR}' data/processed/union_regions.bed
} > output/logs/software_and_regions.txt 2>&1
Rscript code/scripts/final_project.R "$src" 2>&1 | tee output/logs/R_analysis.log
if [[ -s data/replicate_counts/replicate_qc.tsv ]]; then
    Rscript code/scripts/replicate_counts.R data/replicate_counts 2>&1 | tee output/logs/replicate_analysis.log
fi
