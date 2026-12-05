#!/usr/bin/env bash
#SBATCH --account=kwcho_lab
#SBATCH --job-name=ee282_counts
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=ee282_counts_%j.out
#SBATCH --error=ee282_counts_%j.err

set -euo pipefail
export LC_ALL=C
base=${1:-/dfs10/bio/yunqingk/CANTAC}
out=${2:-$HOME/ee282_replicate_counts}
if type module >/dev/null 2>&1; then
    command -v samtools >/dev/null || module load samtools
    command -v bedtools >/dev/null || module load bedtools2
fi
for tool in samtools bedtools sort awk gzip tar; do command -v "$tool" >/dev/null; done
if [[ -e "$out" || -e "${out}.tar.gz" ]]; then
    echo "Output already exists. Supply a NEW output directory as the second argument." >&2
    exit 1
fi
# Check all inputs before starting the expensive stream processing.
for st in 7 8 9 10 13; do
    test -s "$base/st${st}/IDR/XT_st${st}_CANTAC_rep1_vs_rep2.narrow.IDR0.05.narrowPeak.gz"
    for rep in 1 2; do
        test -s "$base/st${st}/alignment/XT_st${st}_CANTAC_rep${rep}.dedup.bam"
        test -s "$base/st${st}/alignment/XT_st${st}_CANTAC_rep${rep}.bam"
    done
done
mkdir -p "$out"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/ee282-counts.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
for st in 7 8 9 10 13; do
    gzip -cd "$base/st${st}/IDR/XT_st${st}_CANTAC_rep1_vs_rep2.narrow.IDR0.05.narrowPeak.gz" |
        awk 'BEGIN{OFS="\t"}{print $1,$2,$3}' |
        sort -k1,1 -k2,2n | bedtools merge > "$tmp/st${st}.bed"
done
cat "$tmp"/st{7,8,9,10,13}.bed | sort -k1,1 -k2,2n | bedtools merge > "$out/union_regions.bed"
printf 'Sample\tStage\tReplicate\tPrimary_mapped_read1_before_dedup\tPrimary_mapped_read1_after_dedup\tRetained_nuclear_fragments\tFragments_in_stage_IDR_peaks\tFRiP\n' > "$out/replicate_qc.tsv"
printf 'Sample\tFragment_length\tCount\n' > "$out/fragment_length_histogram.tsv"
threads=${SLURM_CPUS_PER_TASK:-4}
for st in 7 8 9 10 13; do
    for rep in 1 2; do
        sample="St${st}_rep${rep}"
        raw="$base/st${st}/alignment/XT_st${st}_CANTAC_rep${rep}.bam"
        bam="$base/st${st}/alignment/XT_st${st}_CANTAC_rep${rep}.dedup.bam"
        echo "Processing $sample"
        samtools flagstat -@ "$threads" "$raw" > "$out/${sample}_before.flagstat.txt"
        samtools flagstat -@ "$threads" "$bam" > "$out/${sample}_after.flagstat.txt"
        before=$(samtools view -c -f 64 -F 2308 "$raw")
        after=$(samtools view -c -f 64 -F 2308 "$bam")
        # Primary, properly paired, mapped, nonduplicate, non-QC-failed alignments.
        # BEDPE score is the minimum of the two mates' mapping qualities.
        samtools view -u -f 2 -F 3852 "$bam" |
            samtools sort -n -@ "$threads" -m 768M -T "$tmp/name_sort" -O BAM - |
            bedtools bamtobed -bedpe -i stdin |
            awk 'BEGIN{OFS="\t"} $1==$4 && $8>=30 && tolower($1)!~/^(chr)?(m|mt|mitochondrion|mitochondria)$/ {
                start=($2<$5?$2:$5);end=($3>$6?$3:$6)
                if(start>=0 && end>start) print $1,start,end
            }' > "$tmp/fragments.bed"
        retained=$(awk 'END{print NR+0}' "$tmp/fragments.bed")
        if [[ "$retained" -eq 0 ]]; then echo "No fragments retained for $sample" >&2;exit 1;fi
        awk -v s="$sample" 'BEGIN{OFS="\t"}{n[$3-$2]++} END{for(len in n)print s,len,n[len]}' "$tmp/fragments.bed" |
            sort -k2,2n >> "$out/fragment_length_histogram.tsv"
        sort -S 2G -T "$tmp" -k1,1 -k2,2n "$tmp/fragments.bed" > "$tmp/fragments.sorted.bed"
        bedtools coverage -sorted -nonamecheck -counts -a "$out/union_regions.bed" -b "$tmp/fragments.sorted.bed" > "$out/${sample}_region_counts.tsv"
        inpeaks=$(bedtools intersect -sorted -nonamecheck -u -a "$tmp/fragments.sorted.bed" -b "$tmp/st${st}.bed" | awk 'END{print NR+0}')
        frip=$(awk -v a="$inpeaks" -v b="$retained" 'BEGIN{printf "%.8f",a/b}')
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$st" "$rep" "$before" "$after" "$retained" "$inpeaks" "$frip" >> "$out/replicate_qc.tsv"
        rm -f "$tmp/fragments.bed" "$tmp/fragments.sorted.bed"
    done
done
{
 samtools --version | awk 'NR==1'
 bedtools --version
 printf 'Filters: proper pairs; primary; no QC-fail or duplicate flags; both mates MAPQ >=30; same chromosome; mitochondrial names excluded.\n'
 printf 'FRiP reference: stage-specific merged IDR narrow peaks.\n'
} > "$out/methods.txt"
tar -czf "${out}.tar.gz" -C "$(dirname "$out")" "$(basename "$out")"
echo "Upload this archive: ${out}.tar.gz"
