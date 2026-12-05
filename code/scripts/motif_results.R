#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

# Read the HOMER results for each stage and annotation group
files <- sort(list.files(
    "data/source/HOMER",
    pattern = "knownResults.txt",
    recursive = TRUE,
    full.names = TRUE
))
stopifnot(length(files) == 8)

all <- do.call(rbind, lapply(files, function(f) {
    d <- read.delim(f, check.names = FALSE, quote = "", comment.char = "")
    group <- basename(dirname(f))
    stage <- sub("_.*", "", group)
    type <- sub(".*_", "", group)
    extract_n <- function(x) as.integer(sub(".*\\(of ([0-9]+)\\).*", "\\1", x))

    data.frame(
        Stage = stage,
        Annotation = type,
        Motif = d[[1]],
        Label = sub("\\(.*", "", d[[1]]),
        Consensus = d[[2]],
        P_text = d[[3]],
        LogP = d[[4]],
        Q = d[[5]],
        Target_n = d[[6]],
        Target_pct = as.numeric(sub("%", "", d[[7]])),
        Background_n = d[[8]],
        Background_pct = as.numeric(sub("%", "", d[[9]])),
        Target_denominator = extract_n(names(d)[6]),
        Background_denominator = extract_n(names(d)[8]),
        stringsAsFactors = FALSE
    )
}))

all$Enrichment_ratio <- all$Target_pct / all$Background_pct
all$Minus_log10_P <- -all$LogP / log(10)
write.table(
    all,
    "output/tables/motif_all_results.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Retain the ten most significant motifs from each group
top <- do.call(
    rbind,
    lapply(
        split(all, paste(all$Stage, all$Annotation)),
        function(d) head(d[order(d$LogP), ], 10)
    )
)
write.table(
    top,
    "output/tables/motif_top10_per_group.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Plot the union of the top two motifs per group
selected <- unique(unlist(lapply(
    split(all, paste(all$Stage, all$Annotation)),
    function(d) head(d$Label[order(d$LogP)], 2)
)))
d <- subset(all, Label %in% selected & Q <= 0.05 & Target_pct > Background_pct)
d$Stage <- factor(
    toupper(d$Stage),
    levels = c("ST8", "ST9", "ST10", "ST13"),
    labels = c("St8", "St9", "St10", "St13")
)
d$Annotation <- factor(
    d$Annotation,
    levels = c("proximal", "distal"),
    labels = c("Proximal: <=2 kb from TSS", "Distal: >2 kb from TSS")
)
d$Label <- factor(d$Label, levels = rev(selected))

p <- ggplot(d, aes(Stage, Label, size = Target_pct, color = Minus_log10_P)) +
    geom_point() +
    facet_grid(. ~ Annotation) +
    scale_size_area(max_size = 9) +
    scale_color_gradient(low = "#AFC9D7", high = "#942F45") +
    labs(
        title = "Motifs enriched in newly detected peaks",
        subtitle = "Selected motifs: union of top two per stage and annotation group; dots require q <= 0.05",
        x = "Developmental stage",
        y = NULL,
        size = "Target sequences (%)",
        color = "-log10(P)"
    ) +
    theme_bw(base_size = 11) +
    theme(
        panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom",
        plot.title = element_text(face = "bold")
    )

for (ext in c("png", "pdf"))
    ggsave(
        paste0("output/figures/figure5_motif_enrichment.", ext),
        p,
        width = 11,
        height = 7,
        dpi = 220,
        bg = "white"
    )

# Record the sequence denominators separately from interval counts
den <- unique(all[, c(
    "Stage", "Annotation", "Target_denominator", "Background_denominator"
)])
write.table(
    den,
    "output/tables/motif_sequence_denominators.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)
print(head(top[, c(
    "Stage", "Annotation", "Label", "Target_pct", "Background_pct",
    "Enrichment_ratio", "Minus_log10_P"
)], 10))
