#!/usr/bin/env python3
"""Read the real deepTools header, retain every region, and check clustering.
Usage: python3 code/scripts/summarize_matrix.py MATRIX.gz CLUSTERS.bed
Requires numpy, scipy, scikit-learn. Large numeric cache stays outside Git.
"""

from pathlib import Path
import csv, gzip, json, sys
import numpy as np
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits

matrix_path = Path(sys.argv[1])
cluster_path = Path(sys.argv[2])
processed = Path("data/processed")
tables = Path("output/tables")
processed.mkdir(parents=True, exist_ok=True)
tables.mkdir(parents=True, exist_ok=True)

# Read the cluster assignments for each genomic region.
labels = {}
with cluster_path.open() as f:
    for row in csv.reader(f, delimiter="\t"):
        if row and not row[0].startswith("#"):
            labels[tuple(row[:3])] = row[-1]

# Read the coverage matrix and calculate the center signal.
with gzip.open(matrix_path, "rt") as f:
    line = next(f)
    if not line.startswith("@"):
        raise ValueError("Missing deepTools metadata header")
    header = json.loads(line[1:])
    n = header["group_boundaries"][-1]
    p = header["sample_boundaries"][-1]
    stages = header["sample_labels"]
    bounds = header["sample_boundaries"]
    if stages != ["St7", "St8", "St9", "St10", "St13"]:
        raise ValueError("Unexpected sample order")

    x = np.lib.format.open_memmap(
        processed / "full_matrix.npy", mode="w+", dtype="float32", shape=(n, p)
    )
    original = []
    keys = []
    with gzip.open(processed / "center_by_region.tsv.gz", "wt") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["Chr", "Start", "End"] + stages)
        for i, line in enumerate(f):
            fields = line.rstrip("\n").split("\t", 6)
            arr = np.fromstring(fields[6], sep="\t", dtype=np.float32)
            if arr.size != p:
                raise ValueError(f"Row {i} has {arr.size} instead of {p} columns")
            if not np.isfinite(arr).all():
                raise ValueError(f"Nonfinite signal at row {i}")
            x[i] = arr
            key = tuple(fields[:3])
            keys.append(key)
            original.append(labels[key])
            vals = []
            for j, stage in enumerate(stages):
                b = header["bin size"][j]
                u = header["upstream"][j]
                idx = np.arange(bounds[j], bounds[j + 1])
                left = np.arange(len(idx)) * b - u
                keep = (left >= -100) & (left + b <= 100)
                vals.append(float(arr[idx[keep]].mean(dtype=np.float64)))
            w.writerow(fields[:3] + vals)
        if i + 1 != n:
            raise ValueError(f"Header says {n} rows; read {i+1}")
    x.flush()

print(f"Validated matrix: {n} regions x {p} bins", flush=True)
(tables / "matrix_metadata.json").write_text(json.dumps(header, indent=2) + "\n")

# Same raw 2,500-column matrix as the original heatmap, no row standardization.
# Seeds and n_init are explicit; labels themselves carry no biological ordering.
rows = []
with threadpool_limits(limits=2):
    for k in [4, 5, 6]:
        km = KMeans(
            n_clusters=k, random_state=282, n_init=5, max_iter=200, algorithm="lloyd"
        ).fit(x)
        np.savetxt(
            processed / f"kmeans_k{k}_labels.tsv",
            km.labels_,
            fmt="%d",
            header="Cluster_zero_based",
            comments="",
        )
        rows.append(
            {
                "K": k,
                "Inertia": float(km.inertia_),
                "Iterations": int(km.n_iter_),
                "ARI_vs_exported_k6": float(adjusted_rand_score(original, km.labels_)),
                "Seed": 282,
                "N_init": 5,
                "N_regions": n,
            }
        )
        print(rows[-1], flush=True)

# Save the clustering comparison.
with (tables / "cluster_sensitivity.tsv").open("w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
