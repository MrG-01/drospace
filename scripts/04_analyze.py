"""
Step 4: Subset & Analyze
=========================
Subset the FCA h5ad to matched clusters and perform:
  1. Differential expression (rank_genes_groups)
  2. UMAP visualization with cluster highlighting
  3. Dot plot of top marker genes

Input:  results/03_cluster_mapping.tsv, data/fca_{tissue}.h5ad
Output: results/04_de_results.tsv, results/04_umap.png, results/04_dotplot.png
"""

import logging

import matplotlib
matplotlib.use("Agg")  # non-interactive backend for Snakemake
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)


def main():
    n_top_genes = snakemake.params.n_top_genes
    method = snakemake.params.method
    min_cells = snakemake.params.min_cells
    point_size = snakemake.params.point_size
    dpi = snakemake.params.dpi

    # Load cluster mapping
    cluster_df = pd.read_csv(snakemake.input.cluster_map, sep="\t")
    log.info(f"Loaded {len(cluster_df)} cluster mappings")

    # Get valid cluster IDs (skip NO_MATCH)
    cluster_ids = cluster_df.loc[
        cluster_df["fca_cluster_id"] != "NO_MATCH", "fca_cluster_id"
    ].unique().tolist()

    if len(cluster_ids) == 0:
        log.warning("No valid cluster matches found — creating empty outputs")
        pd.DataFrame(columns=["group", "names", "scores", "pvals", "pvals_adj",
                               "logfoldchanges"]).to_csv(
            snakemake.output.de_tsv, sep="\t", index=False
        )
        fig, ax = plt.subplots(1, 1, figsize=(6, 6))
        ax.text(0.5, 0.5, "No cluster matches found", ha="center", va="center",
                fontsize=14, transform=ax.transAxes)
        ax.set_axis_off()
        fig.savefig(snakemake.output.umap, dpi=dpi, bbox_inches="tight")
        fig.savefig(snakemake.output.dotplot, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        return

    log.info(f"Matched clusters: {cluster_ids}")

    # Load FCA h5ad
    log.info(f"Loading FCA h5ad: {snakemake.input.h5ad}")
    adata = sc.read_h5ad(snakemake.input.h5ad)
    log.info(f"  Full dataset shape: {adata.shape}")

    # Determine annotation column
    annotation_col = None
    for col in ["annotation", "cell_type", "broad_annotation",
                "narrow_annotation", "leiden", "louvain"]:
        if col in adata.obs.columns:
            annotation_col = col
            break

    if annotation_col is None:
        log.error(f"No annotation column found. Available: {list(adata.obs.columns)}")
        raise ValueError("Cannot determine annotation column in h5ad")

    log.info(f"Using annotation column: '{annotation_col}'")

    # ----- Subset to matched clusters -----
    mask = adata.obs[annotation_col].isin(cluster_ids)
    adata_sub = adata[mask].copy()
    log.info(f"  Subset shape: {adata_sub.shape} ({mask.sum()} cells)")

    if adata_sub.n_obs == 0:
        log.warning("Subset is empty — no cells in matched clusters")
        pd.DataFrame().to_csv(snakemake.output.de_tsv, sep="\t", index=False)
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "Empty subset", ha="center", va="center")
        fig.savefig(snakemake.output.umap, dpi=dpi)
        fig.savefig(snakemake.output.dotplot, dpi=dpi)
        plt.close(fig)
        return

    # Filter clusters with too few cells
    cluster_counts = adata_sub.obs[annotation_col].value_counts()
    keep_clusters = cluster_counts[cluster_counts >= min_cells].index.tolist()
    adata_sub = adata_sub[adata_sub.obs[annotation_col].isin(keep_clusters)].copy()
    log.info(f"  After min_cells filter ({min_cells}): {adata_sub.shape}")

    if adata_sub.n_obs == 0 or len(keep_clusters) == 0:
        log.warning("No clusters pass min_cells filter")
        pd.DataFrame().to_csv(snakemake.output.de_tsv, sep="\t", index=False)
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "No clusters pass filter", ha="center", va="center")
        fig.savefig(snakemake.output.umap, dpi=dpi)
        fig.savefig(snakemake.output.dotplot, dpi=dpi)
        plt.close(fig)
        return

    # ----- Preprocessing (if not already done) -----
    # Check if normalized data exists
    if "log1p" not in adata_sub.uns:
        log.info("Running basic preprocessing on subset...")
        sc.pp.normalize_total(adata_sub, target_sum=1e4)
        sc.pp.log1p(adata_sub)

    # Compute HVGs if not present
    if "highly_variable" not in adata_sub.var.columns:
        try:
            sc.pp.highly_variable_genes(adata_sub, min_mean=0.0125, max_mean=3,
                                         min_disp=0.5)
        except Exception as e:
            log.warning(f"HVG computation failed: {e}")

    # PCA + neighbors + UMAP (if not precomputed)
    if "X_pca" not in adata_sub.obsm:
        log.info("Computing PCA...")
        sc.tl.pca(adata_sub, svd_solver="arpack")

    if "neighbors" not in adata_sub.uns:
        log.info("Computing neighbors...")
        sc.pp.neighbors(adata_sub, n_neighbors=15, n_pcs=40)

    if "X_umap" not in adata_sub.obsm:
        log.info("Computing UMAP...")
        sc.tl.umap(adata_sub)

    # ----- Differential Expression -----
    log.info(f"Running DE ({method}) for {len(keep_clusters)} clusters...")
    sc.tl.rank_genes_groups(
        adata_sub,
        groupby=annotation_col,
        method=method,
        n_genes=n_top_genes,
    )

    # Extract DE results to DataFrame
    de_results = sc.get.rank_genes_groups_df(adata_sub, group=None)
    de_results.to_csv(snakemake.output.de_tsv, sep="\t", index=False)
    log.info(f"Wrote {len(de_results)} DE results to {snakemake.output.de_tsv}")

    # ----- UMAP Plot -----
    log.info("Generating UMAP plot...")
    sc.settings.set_figure_params(dpi=dpi, facecolor="white", frameon=False)

    fig, ax = plt.subplots(1, 1, figsize=(10, 8))
    sc.pl.umap(
        adata_sub,
        color=annotation_col,
        size=point_size,
        legend_loc="on data",
        legend_fontsize=6,
        legend_fontoutline=2,
        title="DroSpace: Matched FCA Clusters",
        ax=ax,
        show=False,
    )
    fig.savefig(snakemake.output.umap, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    log.info(f"Saved UMAP to {snakemake.output.umap}")

    # ----- Dot Plot -----
    log.info("Generating dot plot...")
    # Get top genes per cluster for dot plot
    top_genes_per_cluster = []
    for cluster in keep_clusters:
        try:
            cluster_de = de_results[de_results["group"] == cluster]
            top = cluster_de.nlargest(5, "scores")["names"].tolist()
            top_genes_per_cluster.extend(top)
        except Exception:
            pass

    # Deduplicate while preserving order
    seen = set()
    top_genes_unique = []
    for g in top_genes_per_cluster:
        if g not in seen:
            seen.add(g)
            top_genes_unique.append(g)

    if top_genes_unique:
        fig_dot = sc.pl.dotplot(
            adata_sub,
            var_names=top_genes_unique[:30],  # limit to 30 genes
            groupby=annotation_col,
            return_fig=True,
            show=False,
        )
        fig_dot.savefig(snakemake.output.dotplot, dpi=dpi, bbox_inches="tight")
        plt.close("all")
        log.info(f"Saved dot plot to {snakemake.output.dotplot}")
    else:
        fig, ax = plt.subplots()
        ax.text(0.5, 0.5, "No DE genes for dot plot", ha="center", va="center")
        fig.savefig(snakemake.output.dotplot, dpi=dpi)
        plt.close(fig)

    log.info("Step 4 complete!")


main()
