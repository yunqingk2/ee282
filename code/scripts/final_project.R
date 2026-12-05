#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "data/source"

suppressPackageStartupMessages(library(ggplot2))

stages <- c("St7", "St8", "St9", "St10", "St13")
base_theme <- theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "bottom"
    )

save_plot <- function(name, p, width = 8, height = 5) {
    for (ext in c("png", "pdf"))
        ggsave(
            file.path("output/figures", paste0(name, ".", ext)),
            p,
            width = width,
            height = height,
            dpi = 220,
            bg = "white"
        )
}

# Peak counts and replicate overlap
qc <- read.delim(
    file.path(src, "CANTAC_QC_summary.tsv"),
    check.names = FALSE
)
verified <- read.delim("output/tables/idr_peak_summary.tsv")
stopifnot(identical(as.integer(qc$Narrow_IDR0.05), as.integer(verified$IDR_peaks)))

qc$Stage <- factor(paste0("St", qc$Stage), levels = stages)
qc$IDR_vs_pooled_pct <- 100 * qc$Narrow_IDR0.05 / qc$Narrow_Pooled
write.table(
    qc,
    "output/tables/peak_qc_summary.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

long <- do.call(
    rbind,
    lapply(
        c("Narrow_Rep1", "Narrow_Rep2", "Narrow_Pooled", "Narrow_IDR0.05"),
        function(n) data.frame(Stage = qc$Stage, Type = n, Peaks = qc[[n]])
    )
)
long$Type <- factor(
    long$Type,
    levels = c("Narrow_Rep1", "Narrow_Rep2", "Narrow_Pooled", "Narrow_IDR0.05"),
    labels = c("Replicate 1", "Replicate 2", "Pooled", "IDR <= 0.05")
)

p <- ggplot(long, aes(Stage, Peaks, fill = Type)) +
    geom_col(position = position_dodge(0.8), width = 0.75) +
    scale_fill_manual(values = c("#8CA7B8", "#CFB9A1", "#D9DEE1", "#31588A")) +
    scale_y_continuous(
        labels = function(x) format(x, big.mark = ",", scientific = FALSE)
    ) +
    labs(
        title = "Peak detection and replicate reproducibility",
        x = "Developmental stage",
        y = "Number of narrow peaks",
        fill = NULL
    ) +
    base_theme

save_plot("figure1_peak_counts", p)

# Pairwise overlap between stages
j <- read.delim("output/tables/stage_jaccard.tsv")
j$StageA <- factor(j$StageA, levels = stages)
j$StageB <- factor(j$StageB, levels = rev(stages))

p <- ggplot(j, aes(StageA, StageB, fill = Jaccard)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.2f", Jaccard)), size = 4) +
    scale_fill_gradient(low = "#F4F6F7", high = "#31588A", limits = c(0, 1)) +
    labs(
        title = "Base-pair overlap of reproducible peak sets",
        x = NULL,
        y = NULL,
        fill = "Jaccard"
    ) +
    base_theme +
    theme(axis.line = element_blank())

save_plot("figure2_stage_overlap", p, 7, 6)

# Newly detected peaks and shared genomic sequence
new <- read.delim("output/tables/newly_detected.tsv")
new$Percent <- 100 * new$Newly_detected / new$Total_IDR_peaks
write.table(
    new,
    "output/tables/newly_detected_summary.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

segments <- read.delim("data/processed/shared_segments.tsv", header = FALSE)
segments$bp <- segments$V3 - segments$V2
shared <- aggregate(bp ~ V4, data = segments, FUN = sum)
names(shared) <- c("Stages_present", "Covered_bp")
write.table(
    shared,
    "output/tables/stage_sharing_bp.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Match genomic regions to their cluster assignments
bed <- read.delim(
    file.path(src, "CANTAC_allStages_kmeans6_regions.bed"),
    header = FALSE,
    comment.char = "#"
)
cl <- data.frame(
    Chr = bed[[1]],
    Start = bed[[2]],
    End = bed[[3]],
    Cluster = bed[[ncol(bed)]]
)
key <- function(x) paste(x$Chr, x$Start, x$End, sep = ":")
stopifnot(!anyDuplicated(key(cl)))

counts <- as.data.frame(table(cl$Cluster))
names(counts) <- c("Cluster", "N_regions")
counts$Percent <- 100 * counts$N_regions / sum(counts$N_regions)
write.table(
    counts,
    "output/tables/cluster_sizes.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Center signal summaries and developmental profiles
center_file <- "data/processed/center_by_region.tsv.gz"
if (file.exists(center_file)) {
    centers <- read.delim(gzfile(center_file), check.names = FALSE)
    stopifnot(all(stages %in% names(centers)))

    ix <- match(key(centers), key(cl))
    stopifnot(!anyNA(ix))
    centers$Cluster <- cl$Cluster[ix]
    write.table(
        centers,
        gzfile("data/processed/center_with_clusters.tsv.gz"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    wide <- aggregate(centers[stages], list(Cluster = centers$Cluster), mean)
    wide <- merge(counts, wide, by = "Cluster", sort = TRUE)
    write.table(
        wide,
        "output/tables/cluster_center_signal.tsv",
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    d <- do.call(
        rbind,
        lapply(
            stages,
            function(st) data.frame(
                Cluster = wide$Cluster,
                Stage = st,
                Mean_RPKM = wide[[st]]
            )
        )
    )
    d$Stage <- factor(d$Stage, levels = stages)

    p <- ggplot(d, aes(Stage, Mean_RPKM, group = Cluster, color = Cluster)) +
        geom_line(linewidth = 0.7) +
        geom_point(size = 2) +
        facet_wrap(~Cluster, ncol = 3, scales = "free_y") +
        labs(
            title = "Accessibility near region centers",
            subtitle = "Mean RPKM within +/-100 bp; panels use separate y-axes",
            x = "Developmental stage",
            y = "Mean center RPKM"
        ) +
        base_theme +
        theme(legend.position = "none")

    save_plot("figure4_cluster_profiles", p, 10, 6)

    corr <- cor(log2(as.matrix(centers[stages]) + 1), method = "spearman")
    write.table(
        corr,
        "output/tables/pooled_stage_spearman.tsv",
        sep = "\t",
        quote = FALSE,
        col.names = NA
    )
    print(wide)
} else message("Full-matrix supplement pending; legacy center means are not used.")

# Proximal and distal peak counts
pd <- read.delim(file.path(src, "proximal_distal_counts.tsv"))
stopifnot(all(pd$Gained == pd$Proximal + pd$Distal))
pd$Proximal_pct <- 100 * pd$Proximal / pd$Gained
write.table(
    pd,
    "output/tables/stage_gained_annotation.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

print(qc[, c(
    "Stage", "Narrow_Rep1", "Narrow_Rep2", "Narrow_Pooled",
    "Narrow_IDR0.05", "IDR_vs_pooled_pct"
)])
print(j)
print(new)
print(counts)
print(pd)
capture.output(sessionInfo(), file = "output/logs/R_sessionInfo.txt")

source("code/scripts/motif_results.R")
