"""
Step 1b: Merge NeuronBridge Batch Results
==========================================
Concatenate all per-batch NeuronBridge TSV files into a single result table.

Input:  results/01_neuronbridge/batch_*.tsv
Output: results/01_neuronbridge_matches.tsv
"""

import logging
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)


def main():
    batch_files = snakemake.input.batches
    log.info(f"Merging {len(batch_files)} NeuronBridge batch files...")

    frames = []
    for f in sorted(batch_files):
        try:
            df = pd.read_csv(f, sep="\t")
            frames.append(df)
            log.info(f"  Loaded {len(df)} rows from {f}")
        except Exception as e:
            log.error(f"  Failed to read {f}: {e}")

    if frames:
        merged = pd.concat(frames, ignore_index=True)
    else:
        log.warning("No batch files produced any data!")
        merged = pd.DataFrame()

    merged.to_csv(snakemake.output.tsv, sep="\t", index=False)
    log.info(f"Wrote {len(merged)} total rows to {snakemake.output.tsv}")


main()
