# Chromatin Accessibility Dynamics During Early *Xenopus tropicalis* Development

**Karisa Ke | EE282 Final Project Report**

## Introduction

Early embryonic development involves a shift from dependence on maternal molecules to transcription from the embryo's own genome. In *Xenopus tropicalis*, maternal transcription factors help prepare chromatin for developmental gene expression (Gentsch et al. 2019). ATAC-seq provides a way to study this process by measuring which DNA regions are accessible to transposase (Buenrostro et al. 2013). CANTAC-seq adapts this approach for early frog embryos and was used by Cui et al. (2025) to examine accessibility during development.

For this project, I analyzed the wild-type CANTAC-seq time course to practice ATAC-seq analysis for future research in gene regulation. I focused on three questions: whether peak detection agreed between biological replicates, how accessibility patterns differed across stages, and which transcription factor motifs were enriched in regions first detected at later stages. I used Bash for file processing and genomic comparisons, R for summaries and plots, and Python for checking the coverage matrix and testing k-means clustering.

## Methods

### Data and peak processing

The dataset contained two biological replicates at each of stages 7, 8, 9, 10, and 13, covering blastula development through the onset of neurulation (Cui et al. 2025). Samples GSM7311370–GSM7311379 are available in GEO subseries [GSE232068](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232068), within [GSE232071](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232071). I used the *X. tropicalis* v10.0 reference genome and compatible Xenbase gene annotations.

The paired-end reads were aligned with Bowtie2 and processed with SAMtools to sort alignments, add mate information, remove duplicates, and index the BAM files (Langmead and Salzberg 2012; Li et al. 2009). MACS2 narrow peaks were called for each replicate and pooled sample with BED input, a genome size of 1.1 × 10⁹, a q-value cutoff of 0.05, and `--nomodel` (Zhang et al. 2008). MACS2 used individual-alignment BED files, so peak calling differed from the published workflow.

I used IDR to compare replicate peak rankings, with signal values as the ranking measure and pooled peaks as the reference list (Li et al. 2011). The cutoff was global IDR ≤0.05, corresponding to −log10(IDR) ≥1.30103. I verified the filtered narrowPeak counts against the supplied QC summary. Peak-overlap percentages counted how many peaks in each replicate intersected the other replicate; these directional percentages can differ because peak boundaries differ.

### Comparing regions and biological replicates

I combined the five IDR-filtered peak sets into a common set of nonoverlapping regions using Bash loops, `gzip`, `awk`, `sort`, and BEDTools (Quinlan and Hall 2010). Between-stage overlap was measured with base-pair Jaccard similarity: the number of shared bases divided by the number of bases in the union. I also counted peaks with no overlap with any earlier sampled stage and called these “newly detected” peaks. This definition depends on peak detection thresholds and does not establish a significant increase in accessibility.

For sample-level comparisons, I counted paired-end fragments over the common regions. Retained fragments were primary, properly paired, nonduplicate, non-QC-failed, mapped to the same nuclear chromosome, and had MAPQ ≥30 for both mates. A fragment was counted once per overlapping region. CPM was the region count divided by the sample's total retained nuclear fragments, multiplied by one million. Pearson correlations used log2(CPM + 1). FRiP was the fraction of retained fragments overlapping the stage-specific IDR peaks, counted once per fragment. Raw alignment mapping percentages came from SAMtools flagstat; the reduction in mapped primary read-1 records before versus after deduplication summarized duplication. Fragment-length histograms used the retained pairs.

### Coverage patterns and k-means clustering

Pooled BAMs were converted to RPKM-normalized bigWigs using deepTools with 20-bp bins. computeMatrix measured coverage within 5 kb of merged-region centers, treating missing values as zero and excluding all-zero rows (Ramírez et al. 2016). The resulting matrix contained 62,774 regions and 2,500 signal columns: 500 bins for each of five stages. I checked its metadata, coordinates, and exported six-cluster assignments before calculating summaries.

I used the six-cluster assignments exported from the original heatmap to summarize developmental patterns. Mean center signal was calculated over the ten bins spanning −100 to +100 bp. Regions were matched to their cluster assignments by genomic coordinates. R was used to calculate cluster sizes, mean signals, and Spearman correlations between pooled stages. The heatmap's color scale was capped at 45 RPKM for readability, but the calculations used the uncapped values.

To check the grouping, I fitted k-means with four, five, and six clusters to the full, unstandardized matrix using scikit-learn (Pedregosa et al. 2011). Each fit used seed 282, five initializations, and at most 200 iterations. I compared the new assignments with the original six-cluster assignments using adjusted Rand index. I kept the original labels for the main figures and reported the sensitivity check separately.

### Motif analysis

HOMER was used to analyze 200-bp windows centered on newly detected peaks at stages 8, 9, 10, and 13, with sequence-composition-adjusted backgrounds (Heinz et al. 2010). The available analysis split peaks into proximal and distal groups using a distance of ≤2 kb from the nearest gene TSS. This differs from the −1,000/+100-bp promoter window in my proposal. I used stage-new rather than cluster-specific groups, so the motif results address stage-based differences.

For the motif plot, I selected the union of the two most significant known motifs from each stage/annotation group. Only motifs with reported Benjamini-adjusted q ≤0.05 and target frequency above background were plotted. I calculated −log10(P) from HOMER's log-P values because some P-values were too small to represent directly. Sequence denominators differed slightly from the interval summaries, and I recorded those differences in a supporting table. The scripts, smaller input files, and results are included with the report; BAM files and the full coverage matrix are excluded from Git tracking.

## Results

### Peak numbers and reproducibility varied across stages

Peak counts increased sharply between stages 7 and 8. Stage 7 had 24,907 and 44,505 narrow peaks in the two replicates, whereas stage 8 had 97,638 and 89,699. After IDR filtering, the counts were 3,079, 25,170, 38,623, 29,298, and 31,522 for stages 7, 8, 9, 10, and 13, respectively (Table 1; Figure 1A). Stage 9 therefore had the largest reproducible peak set.

Stage 7 showed the largest difference between the two directional overlap percentages. Of replicate 1 peaks, 70.03% overlapped replicate 2, but only 38.03% of replicate 2 peaks overlapped replicate 1. The IDR set contained 5.28% as many peaks as the pooled stage 7 set, compared with 20.84–27.46% at later stages. Together, these results suggest that the small stage 7 peak set needs to be interpreted alongside its weaker reproducibility.

The fragment-count analysis gave a similar picture. Within-stage Pearson correlations were 0.814, 0.966, 0.978, 0.973, and 0.988 across the five stages (Figure 1B; Table 3). Samples retained between 3.24 and 16.14 million fragments. Stage 7 mapping rates were 17.86% and 42.30%, and approximately 59.0% and 66.7% of mapped read-1 records were removed during deduplication. FRiP was only 0.058% and 0.060% at stage 7, compared with about 2.12% at stage 8 and 23.0% at stage 13 (Figure S1). These unusually low early-stage values warrant checking that the peak files and BAMs share the same processing history. Fragment-length distributions are shown in Figure S2.

### Shared regions changed across development

The common set contained 62,774 regions spanning 54.16 Mb. Stages 8 and 9 had the highest between-stage Jaccard similarity, at 0.467, followed by stages 9 and 10 at 0.448. The lowest value was 0.043 for stages 7 and 13 (Figure 2). However, 1.76 Mb of the stage 7 set overlapped stage 8, representing about 92.2% of stage 7 covered bases. The much larger later-stage sets partly explain its low Jaccard similarity.

There were 22,275 newly detected peaks at stage 8, 17,188 at stage 9, 6,199 at stage 10, and 14,717 at stage 13. These accounted for 88.5%, 44.5%, 21.2%, and 46.7% of each stage's IDR set. Some regions persisted across stages, while many others were first detected later.

### Coverage patterns separated early and late signals

The six-cluster heatmap contained several distinct patterns (Figures 3–4; Table 2). Cluster 6 was largest, with 27,065 regions (43.1%), and increased moderately from 11.89 to 24.25 mean center RPKM between stages 7 and 13. Cluster 4 contained 16,967 regions (27.0%) and rose from 20.55 to 30.30 at stage 9 before returning to 19.82 at stage 13.

The strongest late increases occurred in clusters 3 and 5. Their means rose from 10.81 to 188.63 RPKM and from 6.97 to 94.81, respectively, giving stage 13:stage 7 ratios of 17.45 and 13.61. Together they contained 13,294 regions (21.2%). Cluster 1 was much smaller, with 324 regions, and showed a different pattern: its mean peaked at 378.73 at stage 9 before falling to 165.28 at stage 13.

Pooled center signals were most similar between stages 8 and 9 (Spearman ρ=0.871), whereas stages 7 and 13 had a negative correlation (ρ=−0.280). The clustering check was less reassuring. Adjusted Rand indices comparing the refitted groups with the original labels were only 0.226–0.230, and some new groups contained just one to three extreme-signal regions. I therefore used the six groups to describe the heatmap without assuming that their exact memberships represented stable biological classes.

### Motif enrichment differed between proximal and distal groups

Proximal newly detected regions showed repeated enrichment of KLF/SP-like motifs (Figure 5). At stage 9, the KLF17-labeled motif occurred in 12.30% of target sequences versus 4.81% of background sequences, approximately 2.56-fold enrichment. This label identifies a reference motif and does not establish activity of the named protein in frog embryos.

Distal groups showed a different pattern. At stage 10, Sox3-like motifs occurred in 26.23% of targets versus 13.93% of background, while the composite OCT4-SOX2-TCF-NANOG motif occurred in 5.76% versus 0.95%. At stage 13, AP-2gamma and AP-2alpha motifs showed approximately 2.40-fold and 2.58-fold enrichment. The plotted examples passed the reported q-value threshold. Their sequence preferences suggest candidate regulatory families, not direct binding or causal effects on accessibility.

## Discussion

The analysis supports a changing accessibility landscape across early development. Reproducible peak counts were highest at stage 9, whereas some groups showed their strongest center signal at stage 13. Peak number and signal intensity therefore capture different features of the data. A stage can have fewer detected peaks while showing stronger coverage at selected regions. The stronger similarity among stages 8-10 and the distinct stage 13 signal patterns are consistent with changing regulatory requirements across development, although accessibility alone cannot identify the affected genes or developmental functions.

The quality results place an important limit on the early-stage comparison. Stage 7 had weaker replicate agreement, unequal mapping rates, substantial loss during deduplication, and very low FRiP. Some peaks first detected later may have been missed earlier. FRiP also depends on the stage-specific IDR set used as its reference, so it cannot be compared across stages as a measure of absolute accessibility. The high CPM correlations at later stages support repeatability, but they do not by themselves resolve differences in peak enrichment. RPKM and CPM are relative measures, and I did not perform formal differential-accessibility tests.

The k-means check showed another limitation. Extreme coverage values had considerable influence on the unstandardized matrix, and the refitted partitions differed from the original groups. Comparing log-transformed or row-standardized profiles would be a useful next step, along with checking the patterns in individual replicates. The motif analysis suggests candidate factor families, but its stage-based groups cannot explain individual cluster trajectories. Related factors can share similar motifs, and the broader proximal definition and small sequence-denominator differences also need to be considered.

Despite these limits, the project answered the main exploratory questions and demonstrated what we learned in this class. Bash summarized and compared genomic intervals; R calculated statistics and generated figures; matrix validation corrected a real counting error; and clustering checks exposed a limitation that was not obvious from the heatmap. The main conclusion is that detected accessibility patterns involve both regional turnover and different signal trajectories. The quality checks limit what can be concluded about early stages, while motif enrichment provides hypotheses for follow-up.

## Tables

### Table 1. Narrow peak counts and replicate overlap

| Stage | Replicate 1 | Replicate 2 | Pooled | IDR ≤0.05 | Rep. 1 overlapping rep. 2 (%) | Rep. 2 overlapping rep. 1 (%) |
|---|---:|---:|---:|---:|---:|---:|
| 7 | 24,907 | 44,505 | 58,260 | 3,079 | 70.03 | 38.03 |
| 8 | 97,638 | 89,699 | 120,794 | 25,170 | 71.32 | 78.01 |
| 9 | 123,648 | 112,281 | 154,986 | 38,623 | 72.23 | 80.86 |
| 10 | 108,364 | 95,092 | 130,704 | 29,298 | 67.96 | 77.83 |
| 13 | 88,125 | 90,117 | 114,809 | 31,522 | 74.70 | 72.96 |

### Table 2. Mean RPKM within ±100 bp of region centers

| Cluster | Regions | Stage 7 | Stage 8 | Stage 9 | Stage 10 | Stage 13 |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 324 | 259.90 | 318.70 | 378.73 | 344.87 | 165.28 |
| 2 | 5,124 | 45.15 | 64.12 | 73.76 | 73.15 | 47.10 |
| 3 | 3,771 | 10.81 | 24.21 | 37.20 | 76.81 | 188.63 |
| 4 | 16,967 | 20.55 | 27.39 | 30.30 | 29.04 | 19.82 |
| 5 | 9,523 | 6.97 | 12.55 | 18.18 | 32.12 | 94.81 |
| 6 | 27,065 | 11.89 | 14.65 | 16.59 | 17.61 | 24.25 |

### Table 3. Fragment-count quality summaries and replicate agreement

| Stage | Retained fragments, rep. 1 / rep. 2 (millions) | Mapping, rep. 1 / rep. 2 (%) | FRiP, rep. 1 / rep. 2 (%) | Within-stage Pearson r |
|---|---:|---:|---:|---:|
| 7 | 3.24 / 5.94 | 17.86 / 42.30 | 0.058 / 0.060 | 0.814 |
| 8 | 14.67 / 14.32 | 66.39 / 67.16 | 2.125 / 2.119 | 0.966 |
| 9 | 16.14 / 15.87 | 77.80 / 78.67 | 6.118 / 5.682 | 0.978 |
| 10 | 7.95 / 8.81 | 35.13 / 39.48 | 9.791 / 8.745 | 0.973 |
| 13 | 9.13 / 8.45 | 30.59 / 34.36 | 23.073 / 22.965 | 0.988 |

Mapping percentages count raw alignments. FRiP uses retained nuclear fragments and each stage's IDR peak set. Pearson r uses log2(CPM + 1) across the common regions. Complete sample-level counts and duplication summaries are in `output/tables/replicate_qc_final.tsv`.

## Figures

![Figure 1A. Peak detection and reproducibility.](output/figures/figure1_peak_counts.png)

**Figure 1A.** Narrow peak counts for the two biological replicates, pooled sample, and IDR-filtered set at each stage.

![Figure 1B. Replicate agreement after fragment-count normalization.](output/figures/figure1B_replicate_correlations.png)

**Figure 1B.** Pearson correlations between the ten samples using log2(CPM + 1) across 62,774 common regions. CPM is normalized by the total retained nuclear fragments in each sample.

![Figure 2. Stage overlap.](output/figures/figure2_stage_overlap.png)

**Figure 2.** Pairwise base-pair Jaccard similarity of IDR-filtered peak sets. Intersection and union lengths are provided in `output/tables/stage_jaccard.tsv`.

![Figure 3. Five-stage accessibility heatmap.](output/figures/figure3_accessibility_heatmap.png)

**Figure 3.** RPKM coverage within ±5 kb of merged-region centers, grouped by the original six-cluster assignments. Each cluster has the same display height, with its region count shown on the left. Consecutive rows were averaged to display all regions. The color scale stops at 45 RPKM; signal summaries use the full values.

![Figure 4. Cluster profiles.](output/figures/figure4_cluster_profiles.png)

**Figure 4.** Mean center RPKM within ±100 bp for each cluster, calculated from all matrix rows. Each panel has its own y-axis range. Stages are evenly spaced for display rather than by elapsed developmental time.

![Figure 5. Motif enrichment.](output/figures/figure5_motif_enrichment.png)

**Figure 5.** Known motifs enriched in newly detected proximal and distal peaks. The plot includes the union of the top two motifs from each group, showing only enrichments with reported q ≤0.05. Dot size shows target frequency and color shows −log10(P). Proximal peaks are within 2 kb of the nearest gene TSS; a missing dot does not establish that the sequence motif is absent.

![Figure S1. Fraction of retained fragments in stage-specific peaks.](output/figures/figureS1_FRiP.png)

**Figure S1.** FRiP for the two biological replicates at each stage, using retained nuclear fragments and stage-specific IDR peaks. Fragments overlapping several peaks were counted once. The reference peak sets differ between stages.

![Figure S2. Fragment-length distributions.](output/figures/figureS2_fragment_lengths.png)

**Figure S2.** Length distributions of retained nuclear fragments, with the two replicates shown in different colors. Lengths above 1,000 bp are outside the displayed range but are included in the denominator.

## Code and supporting results

The main commands are in [`code/scripts/final_project.sh`](code/scripts/final_project.sh), with R analysis in [`final_project.R`](code/scripts/final_project.R) and [`motif_results.R`](code/scripts/motif_results.R). Matrix validation and clustering checks are in [`summarize_matrix.py`](code/scripts/summarize_matrix.py). [`README_final_project.md`](README_final_project.md) describes inputs, dependencies, execution, and GitHub submission. Replicate counting and normalization are documented in [`hpc3_finish_counts.sh`](code/scripts/hpc3_finish_counts.sh) and [`replicate_counts.R`](code/scripts/replicate_counts.R). Supporting tables include replicate QC and correlations, cluster sensitivity, pooled-stage correlations, stage-new counts, sequence denominators, and all known-motif results.

## References

Buenrostro JD, Giresi PG, Zaba LC, Chang HY, Greenleaf WJ. 2013. Transposition of native chromatin for fast and sensitive epigenomic profiling of open chromatin, DNA-binding proteins and nucleosome position. *Nat Methods* **10**: 1213–1218. doi: [10.1038/nmeth.2688](https://doi.org/10.1038/nmeth.2688).

Cui H, Liang W, Shi Z, Zhang L, Li G, Chen R, Tian C, Gan D, Shi X, Sun Z, et al. 2025. CANTAC-seq analysis reveals E2f1 and Otx1 coordinate zygotic genome activation in *Xenopus tropicalis*. *Nat Commun* **16**: 10101. doi: [10.1038/s41467-025-65146-8](https://doi.org/10.1038/s41467-025-65146-8).

Gentsch GE, Spruce T, Owens NDL, Smith JC. 2019. Maternal pluripotency factors initiate extensive chromatin remodelling to predefine first response to inductive signals. *Nat Commun* **10**: 4269. doi: [10.1038/s41467-019-12263-w](https://doi.org/10.1038/s41467-019-12263-w).

Heinz S, Benner C, Spann N, Bertolino E, Lin YC, Laslo P, Cheng JX, Murre C, Singh H, Glass CK. 2010. Simple combinations of lineage-determining transcription factors prime cis-regulatory elements required for macrophage and B cell identities. *Mol Cell* **38**: 576–589. doi: [10.1016/j.molcel.2010.05.004](https://doi.org/10.1016/j.molcel.2010.05.004).

Langmead B, Salzberg SL. 2012. Fast gapped-read alignment with Bowtie 2. *Nat Methods* **9**: 357–359. doi: [10.1038/nmeth.1923](https://doi.org/10.1038/nmeth.1923).

Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R, 1000 Genome Project Data Processing Subgroup. 2009. The Sequence Alignment/Map format and SAMtools. *Bioinformatics* **25**: 2078–2079. doi: [10.1093/bioinformatics/btp352](https://doi.org/10.1093/bioinformatics/btp352).

Li Q, Brown JB, Huang H, Bickel PJ. 2011. Measuring reproducibility of high-throughput experiments. *Ann Appl Stat* **5**: 1752–1779. doi: [10.1214/11-AOAS466](https://doi.org/10.1214/11-AOAS466).

Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, Blondel M, Prettenhofer P, Weiss R, Dubourg V, et al. 2011. Scikit-learn: Machine learning in Python. *J Mach Learn Res* **12**: 2825–2830. https://jmlr.org/papers/v12/pedregosa11a.html.

Quinlan AR, Hall IM. 2010. BEDTools: a flexible suite of utilities for comparing genomic features. *Bioinformatics* **26**: 841–842. doi: [10.1093/bioinformatics/btq033](https://doi.org/10.1093/bioinformatics/btq033).

Ramírez F, Ryan DP, Grüning B, Bhardwaj V, Kilpert F, Richter AS, Heyne S, Dündar F, Manke T. 2016. deepTools2: a next generation web server for deep-sequencing data analysis. *Nucleic Acids Res* **44**: W160–W165. doi: [10.1093/nar/gkw257](https://doi.org/10.1093/nar/gkw257).

Zhang Y, Liu T, Meyer CA, Eeckhoute J, Johnson DS, Bernstein BE, Nusbaum C, Myers RM, Brown M, Li W, et al. 2008. Model-based analysis of ChIP-Seq (MACS). *Genome Biol* **9**: R137. doi: [10.1186/gb-2008-9-9-r137](https://doi.org/10.1186/gb-2008-9-9-r137).
