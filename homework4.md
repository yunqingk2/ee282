# EE282 Homework 4

## Data

I used the *Drosophila melanogaster* Release r6.69 (I think this is the most current version even though we used r6.66 in HW3) and the ISO-1 PacBio HiFi reads provided in the assignment.

| Dataset | Source |
| --- | --- |
| FlyBase r6.69 all-chromosome FASTA | [dmel-all-chromosome-r6.69.fasta.gz](https://s3ftp.flybase.org/genomes/dmel/dmel_r6.69_FB2026_03/fasta/dmel-all-chromosome-r6.69.fasta.gz) |
| ISO-1 PacBio HiFi reads | `/share/fscratch/class-ecoevo282/ISO_HiFi_Shukla2025.fasta.gz` |
| *Drosophila* community reference's contig N50 | [NCBI RefSeq GCF_000001215.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/) |

### Download files

```bash
mkdir -p ~/myrepos/hw4
cd ~/myrepos/hw4
mkdir -p data output code/scripts

data=data
tables=output/tables
figures=output/figures
class=/share/fscratch/class-ecoevo282
ref="$data/dmel-all-chromosome-r6.69.fasta.gz"
base=https://s3ftp.flybase.org/genomes/dmel/dmel_r6.69_FB2026_03/fasta

mkdir -p "$tables" "$figures"
wget -O "$ref" "$base/dmel-all-chromosome-r6.69.fasta.gz"
```

## 1. Partition the FlyBase assembly

### Genome summary

I used `bioawk` to get the length, N count, and GC percentage for each sequence. Lengths include both `N` and `n`, and sequences of exactly 100,000 bp go in the shorter group.

```bash
bash code/scripts/hw4_genome_summary.sh "$ref" "$tables"
```

| Sequence length | Total nucleotides (bp) | Total Ns | Sequences |
| --- | ---: | ---: | ---: |
| ≤ 100 kb | 6,178,042 | 662,593 | 1,863 |
| > 100 kb | 137,547,960 | 490,385 | 7 |

See [hw4_genome_summary.sh](code/scripts/hw4_genome_summary.sh) for the code and [genome_summary.tsv](output/tables/genome_summary.tsv) for the output.

### Plots

The seven sequences over 100 kb make up 95.7% of the reference. I used a log scale for the length histograms and sorted the lengths from largest to smallest for the cumulative plots.

```bash
Rscript - "$tables" "$figures" <<'RS'
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
seqs <- read.delim(file.path(args[1], "sequences.tsv"))

for (part in c("le100kb", "gt100kb")) {
    x <- subset(seqs, partition == part)
    label <- if (part == "le100kb") "100 kb or less" else "Over 100 kb"
    bins <- if (part == "le100kb") 30 else 8

    length_plot <- ggplot(x, aes(length)) +
        geom_histogram(bins = bins, fill = "skyblue", color = "black") +
        scale_x_log10() +
        labs(title = label, x = "Sequence length (bp, log scale)", y = "Sequences")

    gc_plot <- ggplot(x, aes(GC_percent)) +
        geom_histogram(bins = bins, fill = "skyblue", color = "black") +
        labs(title = label, x = "GC (%)", y = "Sequences")

    ggsave(file.path(args[2], paste0(part, "_length.png")), length_plot,
           width = 8, height = 5.5, dpi = 100)
    ggsave(file.path(args[2], paste0(part, "_gc.png")), gc_plot,
           width = 8, height = 5.5, dpi = 100)
}

short_lengths <- sort(seqs$length[seqs$partition == "le100kb"], decreasing = TRUE)
rank <- seq_along(short_lengths)
cumulative <- cumsum(short_lengths)

png(file.path(args[2], "le100kb_cumulative.png"), width = 640, height = 480)
plot(rank, cumulative, type = "l", log = "x", axes = FALSE,
     ylim = c(0, max(cumulative)), xlab = "Sequence rank",
     ylab = "Cumulative length")
ticks <- c(1, 3, 10, 30, 100, 300, 1000, length(rank))
axis(1, at = ticks, labels = ticks)
axis(2, at = seq(0, 6e6, 1e6), labels = formatC(seq(0, 6e6, 1e6), format = "e", digits = 0))
abline(h = 0, v = 1)
box()
dev.off()
RS

awk '$1 == "gt100kb" {print $2}' "$tables/sequences.tsv" \
    | sort -nr > "$tables/gt100kb.sizes.txt"
"$class/bin/plotCDF" "$tables/gt100kb.sizes.txt" "$figures/gt100kb_cumulative.png"
```

### Sequences ≤ 100 kb

![Sequence length histogram for sequences at most 100 kb](output/figures/le100kb_length.png)

![GC percentage histogram for sequences at most 100 kb](output/figures/le100kb_gc.png)

![Cumulative sequence length for sequences at most 100 kb](output/figures/le100kb_cumulative.png)

Lengths around 1 kb were the most common. The GC histogram peaked near 30%. The cumulative curve reaches 6.18 Mb after all 1,863 sequences.

### Sequences > 100 kb

![Sequence length histogram for sequences over 100 kb](output/figures/gt100kb_length.png)

![GC percentage histogram for sequences over 100 kb](output/figures/gt100kb_gc.png)

![Cumulative sequence length for sequences over 100 kb](output/figures/gt100kb_cumulative.png)

Five of the seven sequences fell around 41–43% GC. Together, the seven sequences add up to about 137.5 Mb.

## 2. Assemble the ISO-1 genome

I requested 16 CPUs in Slurm and ran `hifiasm` with 16 threads. I used `-l0` because ISO-1 is inbred, then converted the primary contigs from GFA to FASTA. [hifiasm documentation](https://github.com/chhylp123/hifiasm#started)

```bash
reads="$class/ISO_HiFi_Shukla2025.fasta.gz"
hifiasm -o "$data/iso1" -t 16 -l0 "$reads" 2> "$tables/hifiasm.log"
awk -F '\t' '$1 == "S" && $3 != "*" && $3 != "" {print ">" $2; print $3}' \
    "$data/iso1.bp.p_ctg.gfa" > "$data/iso1.p_ctg.fa"
```

## 3. Assess the assembly

### Contig N50

I sorted the primary contig lengths in descending order and added them until the running total reached at least half the assembly length. The length of that contig is the N50.

```bash
assembly="$data/iso1.p_ctg.fa"
bioawk -c fastx '{print length($seq)}' "$assembly" \
    | sort -nr > "$tables/ISO-1-primary.sizes.txt"

awk '{len[NR] = $1; total += $1}
END {
    if (!total) exit 1
    for (i = 1; i <= NR; i++) {
        cumulative += len[i]
        if (cumulative >= total / 2) {print len[i]; break}
    }
}' "$tables/ISO-1-primary.sizes.txt" > "$tables/iso1_n50.txt"
```

| Assembly | Contig N50 (bp) |
| --- | ---: |
| ISO-1 hifiasm primary contigs | 21,715,751 |
| Community reference ([NCBI GCF_000001215.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/)) | 21,485,538 |

My ISO-1 assembly had a contig N50 **230,213 bp higher** than the community reference, an increase of about 1.1%.

See [iso1_n50.txt](output/tables/iso1_n50.txt) for the calculated N50.

### Contiguity

I split the FlyBase scaffolds at runs of 10 or more Ns to get the reference contigs. I sorted the lengths and plotted all three together.

```bash
scaffolds="$data/FlyBase-scaffolds.fa"
contigs="$data/FlyBase-contigs.fa"
gzip -dc "$ref" > "$scaffolds"
perl "$class/bin/faSplitByN" "$scaffolds" "$contigs" 10
bioawk -c fastx '{print length($seq)}' "$scaffolds" \
    | sort -nr > "$tables/FlyBase-scaffolds.sizes.txt"
bioawk -c fastx '{print length($seq)}' "$contigs" \
    | sort -nr > "$tables/FlyBase-contigs.sizes.txt"

"$class/bin/plotCDF" "$tables/ISO-1-primary.sizes.txt" \
    "$tables/FlyBase-contigs.sizes.txt" "$tables/FlyBase-scaffolds.sizes.txt" \
    "$figures/assembly_contiguity.png"
```

![Cumulative contiguity of ISO-1 primary contigs, FlyBase contigs, and FlyBase scaffolds](output/figures/assembly_contiguity.png)

The solid line is the ISO-1 primary contigs, the dashed line is the FlyBase contigs, and the dotted line is the FlyBase scaffolds. The largest FlyBase scaffolds add up faster at first. Farther along the plot, the ISO-1 assembly passes both FlyBase curves in cumulative length.

### Compleasm

I ran Compleasm 0.2.10 on the ISO-1 primary contigs and the FlyBase scaffolds with the same `diptera_odb10` lineage. The fragmented column combines F and I.

```bash
bash code/scripts/hw4_annotation_summary.sh "$assembly" "$scaffolds" "$tables" \
    | tee "$tables/compleasm_scores.txt"
```

| Assembly | Complete | Single-copy | Duplicated | Fragmented | Missing |
| --- | ---: | ---: | ---: | ---: | ---: |
| ISO-1 hifiasm primary contigs | 100% (3,285) | 99.73% (3,276) | 0.27% (9) | 0% (0) | 0% (0) |
| FlyBase scaffolds | 100% (3,285) | 99.70% (3,275) | 0.30% (10) | 0% (0) | 0% (0) |

Both assemblies recovered all 3,285 orthologs. Nine were duplicated in ISO-1 and ten in FlyBase.

See [hw4_annotation_summary.sh](code/scripts/hw4_annotation_summary.sh) for the code and [compleasm_scores.txt](output/tables/compleasm_scores.txt) for the output.
