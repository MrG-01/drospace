"""
Step 3: FCA Cluster Mapping
============================
Map VFB cell type annotations to FCA snRNA-seq cluster IDs.

Reads the FCA h5ad and searches the annotation column for matches
to the cell types resolved by VFB in Step 2. Uses exact substring
matching first, then falls back to fuzzy matching.

Input:  results/02_vfb_annotations.tsv, data/fca_{tissue}.h5ad
Output: results/03_cluster_mapping.tsv
"""

import logging
import re

import anndata
import pandas as pd
import scanpy as sc

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)


def normalize_label(s):
    """Normalize a cell type label for fuzzy comparison."""
    s = str(s).lower().strip()
    s = re.sub(r"[^a-z0-9 ]", "", s)
    s = re.sub(r"\s+", " ", s)
    return s


def find_matching_clusters(adata, cell_type, annotation_col):
    """
    Find FCA clusters matching a cell type from VFB.

    Strategy:
    1. Exact match against annotation column values
    2. Substring match (cell_type contained in annotation or vice versa)
    3. Normalized fuzzy match

    Returns list of (cluster_label, n_cells) tuples.
    """
    if annotation_col not in adata.obs.columns:
        # Try common alternatives
        for alt_col in ["annotation", "cell_type", "broad_annotation",
                        "narrow_annotation", "leiden", "louvain"]:
            if alt_col in adata.obs.columns:
                annotation_col = alt_col
                break
        else:
            log.error(f"No annotation column found in h5ad. "
                      f"Available: {list(adata.obs.columns)}")
            return []

    cluster_labels = adata.obs[annotation_col].unique()
    ct_norm = normalize_label(cell_type)

    matches = []

    for label in cluster_labels:
        label_norm = normalize_label(label)

        # Exact match
        if ct_norm == label_norm:
            n_cells = int((adata.obs[annotation_col] == label).sum())
            matches.append((str(label), n_cells, "exact"))
            continue

        # Substring match
        if ct_norm in label_norm or label_norm in ct_norm:
            n_cells = int((adata.obs[annotation_col] == label).sum())
            matches.append((str(label), n_cells, "substring"))
            continue

        # Token overlap — at least 2 shared meaningful tokens
        ct_tokens = set(ct_norm.split()) - {"cell", "cells", "neuron", "neurons", "type", "of", "the", "a"}
        label_tokens = set(label_norm.split()) - {"cell", "cells", "neuron", "neurons", "type", "of", "the", "a"}
        overlap = ct_tokens & label_tokens
        if len(overlap) >= 2:
            n_cells = int((adata.obs[annotation_col] == label).sum())
            matches.append((str(label), n_cells, "token_overlap"))

    return matches


def get_cluster_markers(adata, cluster_label, annotation_col, n_genes=10):
    """Get top marker genes for a specific cluster via rank_genes_groups."""
    try:
        mask = adata.obs[annotation_col] == cluster_label
        if mask.sum() < 5:
            return ""

        # Use a lightweight approach: just compute mean expression
        cluster_data = adata[mask]
        if hasattr(cluster_data.X, "toarray"):
            mean_expr = cluster_data.X.toarray().mean(axis=0)
        else:
            mean_expr = cluster_data.X.mean(axis=0)

        # Handle matrix vs array
        if hasattr(mean_expr, "A1"):
            mean_expr = mean_expr.A1

        top_idx = mean_expr.argsort()[-n_genes:][::-1]
        gene_names = adata.var_names[top_idx].tolist()
        return ";".join(gene_names)
    except Exception as e:
        log.warning(f"Could not compute markers for {cluster_label}: {e}")
        return ""


def main():
    annotation_col = snakemake.params.annotation_col

    # Load VFB annotations
    vfb_df = pd.read_csv(snakemake.input.vfb_annot, sep="\t")
    log.info(f"Loaded {len(vfb_df)} VFB annotations")

    # Load FCA h5ad (backed mode for memory efficiency on large files)
    log.info(f"Loading FCA h5ad: {snakemake.input.h5ad}")
    adata = sc.read_h5ad(snakemake.input.h5ad)
    log.info(f"  Shape: {adata.shape}")
    log.info(f"  Obs columns: {list(adata.obs.columns)}")

    # Log available annotation values for debugging
    if annotation_col in adata.obs.columns:
        unique_annots = adata.obs[annotation_col].nunique()
        log.info(f"  Unique '{annotation_col}' values: {unique_annots}")
        log.info(f"  Sample annotations: {adata.obs[annotation_col].unique()[:10].tolist()}")

    records = []

    # Get unique cell types to query
    cell_types = vfb_df["cell_type"].unique()
    skip_prefixes = ("unresolved:", "error:")
    cell_types = [
        ct for ct in cell_types
        if not any(ct.startswith(p) for p in skip_prefixes)
    ]

    log.info(f"Mapping {len(cell_types)} cell types to FCA clusters")

    for cell_type in cell_types:
        log.info(f"  Searching for: {cell_type}")

        # Find the body_ids associated with this cell type
        body_ids = vfb_df.loc[
            vfb_df["cell_type"] == cell_type, "body_id"
        ].unique().tolist()

        # Find matching clusters
        matches = find_matching_clusters(adata, cell_type, annotation_col)

        if matches:
            log.info(f"    → {len(matches)} cluster match(es)")
            for cluster_label, n_cells, match_type in matches:
                marker_genes = get_cluster_markers(
                    adata, cluster_label, annotation_col
                )
                for bid in body_ids:
                    records.append({
                        "body_id": bid,
                        "cell_type": cell_type,
                        "fca_cluster_id": cluster_label,
                        "match_type": match_type,
                        "n_cells": n_cells,
                        "marker_genes": marker_genes,
                    })
        else:
            log.warning(f"    → No cluster matches for '{cell_type}'")
            for bid in body_ids:
                records.append({
                    "body_id": bid,
                    "cell_type": cell_type,
                    "fca_cluster_id": "NO_MATCH",
                    "match_type": "none",
                    "n_cells": 0,
                    "marker_genes": "",
                })

    df = pd.DataFrame(records)
    df.to_csv(snakemake.output.tsv, sep="\t", index=False)
    log.info(f"Wrote {len(df)} rows to {snakemake.output.tsv}")


main()
