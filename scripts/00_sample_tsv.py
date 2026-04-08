"""
Step 0: Sample Schlegel 2024 TSV & Split into Batches
=====================================================
Read the large Schlegel_2024.tsv file, group by cell_type, pick the
root_id with the highest `flow` value, and split into batch files
for parallel NeuronBridge queries.

Input:  Schlegel_2024.tsv (or specified in config)
Output: data/batches/manifest.tsv + data/batches/batch_*.tsv
"""

import os
import logging
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)


def main():
    tsv_path = snakemake.params.tsv_path
    limit = snakemake.params.limit
    batch_size = snakemake.params.batch_size
    batch_dir = snakemake.params.batch_dir

    log.info(f"Reading full dataset from {tsv_path}...")
    try:
        df = pd.read_csv(
            tsv_path,
            sep="\t",
            usecols=["root_id", "cell_type", "flow"]
        )
    except Exception as e:
        log.error(f"Failed to read {tsv_path}: {e}")
        raise e

    log.info(f"Loaded {len(df)} rows. Filtering for valid cell types...")

    # Drop rows without a cell type
    df = df.dropna(subset=["cell_type"])
    df = df[df["cell_type"].str.strip() != ""]

    log.info(f"Found {len(df)} rows with cell types. Grouping by cell type...")

    # Convert flow to numeric
    df["flow"] = pd.to_numeric(df["flow"], errors="coerce").fillna(0.0)

    # Sort descending by flow so the highest flow is first
    df = df.sort_values(by=["cell_type", "flow"], ascending=[True, False])

    # Group by cell_type and pick the first (highest flow)
    sampled = df.groupby("cell_type").first().reset_index()

    log.info(f"Sampled {len(sampled)} distinct cell types.")

    # Apply limit if specified
    if limit is not None and limit > 0:
        log.info(f"Applying query limit: reducing from {len(sampled)} to {limit} cell types.")
        sampled = sampled.head(limit)

    # Rename root_id to body_id for pipeline compatibility
    sampled = sampled.rename(columns={"root_id": "body_id"})

    # ── Split into batches ──────────────────────────────────────────────────
    os.makedirs(batch_dir, exist_ok=True)

    n_total = len(sampled)
    n_batches = max(1, (n_total + batch_size - 1) // batch_size)
    log.info(f"Splitting {n_total} IDs into {n_batches} batches of ≤{batch_size}")

    manifest_rows = []
    for i in range(n_batches):
        start = i * batch_size
        end = min(start + batch_size, n_total)
        batch_df = sampled.iloc[start:end]

        batch_id = str(i).zfill(4)
        batch_path = os.path.join(batch_dir, f"batch_{batch_id}.tsv")
        batch_df.to_csv(batch_path, sep="\t", index=False)

        manifest_rows.append({
            "batch_id": batch_id,
            "n_ids": len(batch_df),
            "path": batch_path,
        })
        log.info(f"  Wrote batch {batch_id}: {len(batch_df)} IDs → {batch_path}")

    # Write manifest
    manifest_df = pd.DataFrame(manifest_rows)
    manifest_df.to_csv(snakemake.output.manifest, sep="\t", index=False)
    log.info(f"Wrote manifest with {len(manifest_rows)} batches to {snakemake.output.manifest}")


main()
