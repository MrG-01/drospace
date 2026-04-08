# DroSpace — Project Context & Guidelines

## Overview

DroSpace is an automated bioinformatics pipeline that maps *Drosophila* EM connectome skeletons to snRNA-seq clusters. It ingests the Schlegel et al. 2024 whole-brain FlyWire connectome cell-type table and programmatically links each cell type to GAL4 driver lines, VFB cell ontology annotations, and Fly Cell Atlas snRNA-seq clusters.

## Architecture

```
Schlegel_2024.tsv
  │  (Step 0: sample_tsv — checkpoint, splits into batches)
  ▼
data/batches/batch_*.tsv
  │  (Step 1: neuronbridge_batch — runs N jobs in parallel)
  ▼
results/01_neuronbridge/batch_*.tsv
  │  (Step 1b: merge_neuronbridge — concatenates batches)
  ▼
results/01_neuronbridge_matches.tsv
  │  (Step 2: vfb_annotation)
  ▼
results/02_vfb_annotations.tsv
  │  (Step 3: fca_cluster_map)  +  data/fca_head.h5ad (downloaded in parallel)
  ▼
results/03_cluster_mapping.tsv
  │  (Step 4: subset_and_analyze)
  ▼
results/04_de_results.tsv, results/04_umap.png, results/04_dotplot.png
```

## Tech Stack

- **Workflow manager:** Snakemake ≥8 (with checkpoint-based dynamic batching)
- **Package manager:** Pixi (conda-forge + bioconda + PyPI)
- **Language:** Python ≥3.11
- **Core libraries:** scanpy, anndata, pandas, matplotlib, seaborn
- **External APIs:** neuronbridge-python (Janelia S3), vfb-connect (VFB Neo4j/OWL)
- **Platforms:** macOS (osx-64) for development, Linux (linux-64) for production

## Coding Standards

- All pipeline scripts live in `scripts/` and are invoked via Snakemake `script:` directives.
- Scripts use `snakemake.input`, `snakemake.output`, `snakemake.params`, and `snakemake.log` objects — never hardcoded paths.
- Every script configures logging to `snakemake.log[0]` at the top.
- Use `pandas` for all tabular I/O (TSV format, tab-separated).
- Use `scanpy` for all h5ad operations and single-cell analysis.
- Prefer `matplotlib.use("Agg")` in scripts that produce figures.
- API-calling scripts must handle errors gracefully: log the error and emit a sentinel row (e.g., `gal4_line="ERROR: ..."`), never crash the whole batch.

## Parallelization

- The NeuronBridge step is the main bottleneck (~2s per API call × ~5,600 cell types).
- We use a Snakemake `checkpoint` to dynamically split the input into batches of configurable size.
- Each batch runs as an independent job. Set `--resources nb_api=N` to control concurrency.
- The FCA h5ad download runs in parallel with the NeuronBridge lookups since they share no dependencies.

## Key Files

| File | Purpose |
|------|---------|
| `config.yaml` | All pipeline parameters |
| `workflow/Snakefile` | Rule definitions and DAG |
| `scripts/00_sample_tsv.py` | Preprocess Schlegel TSV, split into batches |
| `scripts/01_neuronbridge.py` | Query NeuronBridge API (per batch) |
| `scripts/01b_merge_batches.py` | Concatenate batch results |
| `scripts/02_vfb_annotate.py` | VFB cell type + gene annotation |
| `scripts/03_fca_map.py` | Map cell types to FCA snRNA-seq clusters |
| `scripts/04_analyze.py` | DE analysis, UMAP, and dot plots |
| `Schlegel_2024.tsv` | Schlegel et al. 2024 FlyWire connectome table |
| `pixi.toml` | Pixi environment and task definitions |

## Rules

- Do not modify `Schlegel_2024.tsv` — it is the immutable input dataset.
- Do not hardcode body IDs anywhere — they come from the TSV via `config.yaml`.
- The `neuronbridge-python` library has a known Pydantic schema mismatch with the live Janelia API. We patch this with a `scrub()` function in `01_neuronbridge.py`. Do not remove this patch.
- When adding new pipeline steps, follow the existing pattern: create a script in `scripts/`, add a rule in the Snakefile, wire inputs/outputs, and add a log directive.
