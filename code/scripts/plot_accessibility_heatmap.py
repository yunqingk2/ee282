#!/usr/bin/env python3
"""Replot the exported six-cluster result without overlapping labels.
Run after summarize_matrix.py from the project root.
"""

import csv, gzip
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

# Load signals and match the genomic regions to clusters.
x = np.load("data/processed/full_matrix.npy", mmap_mode="r")
with gzip.open("data/processed/center_by_region.tsv.gz", "rt") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

keys = [(r["Chr"], r["Start"], r["End"]) for r in rows]
lookup = {key: i for i, key in enumerate(keys)}
clusters = {f"cluster_{i}": [] for i in range(1, 7)}
with open("data/source/CANTAC_allStages_kmeans6_regions.bed") as f:
    for r in csv.reader(f, delimiter="\t"):
        if r and not r[0].startswith("#"):
            clusters[r[-1]].append(lookup[tuple(r[:3])])

# Draw one panel for each cluster and developmental stage.
fig, axes = plt.subplots(
    6, 5, figsize=(12, 10), sharex=True, gridspec_kw={"hspace": 0.09, "wspace": 0.06}
)
for i, (cluster, ix) in enumerate(clusters.items()):
    # Average consecutive rows only for display, retaining all input regions.
    groups = np.array_split(np.asarray(ix), min(600, len(ix)))
    for j, stage in enumerate(["St7", "St8", "St9", "St10", "St13"]):
        display = np.vstack(
            [np.asarray(x[g, j * 500 : (j + 1) * 500]).mean(axis=0) for g in groups]
        )
        axes[i, j].imshow(
            display,
            aspect="auto",
            interpolation="nearest",
            extent=(-5, 5, len(groups), 0),
            cmap="Blues",
            vmin=0,
            vmax=45,
            rasterized=True,
        )
        axes[i, j].set_yticks([])
        axes[i, j].set_xticks([-5, 0, 5])
        axes[i, j].tick_params(axis="x", labelsize=9)
        if i == 0:
            axes[i, j].set_title(stage, fontweight="bold", fontsize=12)
        if j == 0:
            axes[i, j].set_ylabel(
                f"Cluster {i+1}\nn = {len(ix):,}",
                rotation=0,
                labelpad=43,
                va="center",
                fontsize=10,
            )
        if i == 5:
            axes[i, j].set_xlabel("Distance (kb)", fontsize=10)
            labels = axes[i, j].get_xticklabels()
            labels[0].set_ha("left")
            labels[-1].set_ha("right")

# Add the color scale and save the figure.
fig.subplots_adjust(left=0.12, right=0.88, top=0.91, bottom=0.07)
cax = fig.add_axes([0.90, 0.22, 0.015, 0.54])
cb = fig.colorbar(ScalarMappable(norm=Normalize(0, 45), cmap="Blues"), cax=cax)
cb.set_label("RPKM (display capped at 45)", fontsize=10)
fig.suptitle(
    "Chromatin accessibility across developmental stages",
    fontweight="bold",
    fontsize=15,
    y=0.97,
)

for ext in ["png", "pdf"]:
    fig.savefig(f"output/figures/figure3_accessibility_heatmap.{ext}", dpi=220)
plt.close(fig)
