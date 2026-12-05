#!/usr/bin/env Rscript
# Run from the repository root after copying HPC3 results to data/replicate_counts.

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else "data/replicate_counts"

# Sample quality and alignment summaries
qc <- read.delim(file.path(input, "replicate_qc.tsv"), check.names = FALSE)
stopifnot(nrow(qc) == 10, !anyDuplicated(qc$Sample))
stopifnot(all(qc$Retained_nuclear_fragments > 0), all(qc$FRiP >= 0 & qc$FRiP <= 1))
qc <- qc[order(match(qc$Stage, c(7, 8, 9, 10, 13)), qc$Replicate), ]
qc$Read1_reduction_during_dedup_pct <- 100 * (
    1 - qc$Primary_mapped_read1_after_dedup / qc$Primary_mapped_read1_before_dedup
)

# Flagstat percentages count alignments; CPM denominators count fragments.
qc$Raw_alignment_mapping_pct <- sapply(qc$Sample, function(s) {
    lines <- readLines(file.path(input, paste0(s, "_before.flagstat.txt")))
    total <- strsplit(grep(" in total", lines, value = TRUE)[1], " ")[[1]]
    mapped <- strsplit(
        grep("^[0-9]+ \\+ [0-9]+ mapped \\(", lines, value = TRUE)[1],
        " "
    )[[1]]
    100 * sum(as.numeric(mapped[c(1, 3)])) / sum(as.numeric(total[c(1, 3)]))
})
write.table(
    qc,
    "output/tables/replicate_qc_final.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Load fragment counts and check that the region order matches across samples
count_list <- lapply(
    qc$Sample,
    function(s) read.delim(
        file.path(input, paste0(s, "_region_counts.tsv")),
        header = FALSE
    )
)
key <- function(d) paste(d[[1]], d[[2]], d[[3]], sep = ":")
reference <- key(count_list[[1]])
stopifnot(
    !anyDuplicated(reference),
    all(vapply(count_list, function(d) identical(key(d), reference), logical(1)))
)
stopifnot(identical(
    reference,
    key(read.delim("data/processed/union_regions.bed", header = FALSE))
))

counts <- do.call(cbind, lapply(count_list, function(d) d[[4]]))
colnames(counts) <- qc$Sample
stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == floor(counts)))

# CPM normalization and sample correlations
cpm <- sweep(counts, 2, qc$Retained_nuclear_fragments, "/") * 1e6
transformed <- log2(cpm + 1)
correlation <- cor(transformed, method = "pearson")

write.table(
    data.frame(Region = reference, counts),
    gzfile("data/processed/replicate_fragment_counts.tsv.gz"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
write.table(
    data.frame(Region = reference, cpm),
    gzfile("data/processed/replicate_CPM.tsv.gz"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
write.table(
    correlation,
    "output/tables/replicate_logCPM_correlations.tsv",
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

within <- data.frame(
    Stage = c(7, 8, 9, 10, 13),
    Pearson_logCPM = sapply(
        c(7, 8, 9, 10, 13),
        function(st) correlation[
            paste0("St", st, "_rep1"),
            paste0("St", st, "_rep2")
        ]
    )
)
write.table(
    within,
    "output/tables/within_stage_replicate_correlations.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Correlation heatmap
d <- as.data.frame(as.table(correlation))
names(d) <- c("Sample1", "Sample2", "Correlation")
d$Sample1 <- factor(d$Sample1, levels = qc$Sample)
d$Sample2 <- factor(d$Sample2, levels = rev(qc$Sample))

p <- ggplot(d, aes(Sample1, Sample2, fill = Correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.6) +
    scale_fill_gradient(low = "#F3F5F6", high = "#31588A", limits = c(0, 1)) +
    labs(
        title = "Agreement between biological replicates",
        subtitle = "Pearson correlation of log2(CPM + 1) over common genomic regions",
        x = NULL,
        y = NULL,
        fill = "r"
    ) +
    theme_minimal(base_size = 11) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold")
    )

for (ext in c("png", "pdf"))
    ggsave(
        paste0("output/figures/figure1B_replicate_correlations.", ext),
        p,
        width = 9,
        height = 8,
        dpi = 220,
        bg = "white"
    )

# Fraction of retained fragments in peaks
qc$Stage_label <- factor(
    paste0("St", qc$Stage),
    levels = paste0("St", c(7, 8, 9, 10, 13))
)
p <- ggplot(qc, aes(Stage_label, FRiP, fill = factor(Replicate))) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    scale_fill_manual(values = c("#8CA7B8", "#CFB9A1")) +
    labs(
        title = "Fraction of retained fragments in stage-specific IDR peaks",
        x = "Developmental stage",
        y = "FRiP",
        fill = "Replicate"
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom")

for (ext in c("png", "pdf"))
    ggsave(
        paste0("output/figures/figureS1_FRiP.", ext),
        p,
        width = 8,
        height = 5,
        dpi = 220,
        bg = "white"
    )

# Fragment-length distributions
h <- read.delim(file.path(input, "fragment_length_histogram.tsv"))
totals <- aggregate(Count ~ Sample, h, sum)
stopifnot(all(
    totals$Count == qc$Retained_nuclear_fragments[match(totals$Sample, qc$Sample)]
))
h$Fraction <- h$Count / qc$Retained_nuclear_fragments[match(h$Sample, qc$Sample)]
h$Stage <- sub("_.*", "", h$Sample)
h$Stage <- factor(h$Stage, levels = paste0("St", c(7, 8, 9, 10, 13)))
h$Replicate <- sub(".*_", "", h$Sample)

p <- ggplot(
    subset(h, Fragment_length <= 1000),
    aes(Fragment_length, Fraction, color = Replicate)
) +
    geom_line(linewidth = 0.4) +
    facet_wrap(~Stage, ncol = 3) +
    scale_color_manual(values = c("#31588A", "#A95350")) +
    labs(
        title = "Retained nuclear fragment-length distributions",
        subtitle = "Lengths above 1,000 bp omitted from view; proportions use all retained fragments",
        x = "Fragment length (bp)",
        y = "Fraction at each length"
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom")

for (ext in c("png", "pdf"))
    ggsave(
        paste0("output/figures/figureS2_fragment_lengths.", ext),
        p,
        width = 10,
        height = 6,
        dpi = 220,
        bg = "white"
    )

print(qc)
print(within)
