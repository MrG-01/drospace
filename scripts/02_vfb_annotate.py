"""
Step 2: Virtual Fly Brain Annotation
=====================================
For each GAL4 line from NeuronBridge, query VFB to resolve:
  - Cell type name (FBbt ontology term)
  - FBbt ID
  - Associated enhancer / regulatory genes

Input:  results/01_neuronbridge_matches.tsv
Output: results/02_vfb_annotations.tsv
"""

import logging
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)


def annotate_gal4_lines(nb_df):
    """
    Query Virtual Fly Brain for each unique GAL4 line.

    Uses vfb_connect to look up cell type annotations, FBbt IDs,
    and associated genes via the VFB Neo4j knowledge base.

    Returns a list of annotation dicts.
    """
    from vfb_connect import vfb

    log.info("VFB_connect initialized")

    # Get unique GAL4 lines, skipping error/missing entries
    skip_values = {"NOT_FOUND", "NO_MATCHES", ""}
    gal4_lines = [
        line for line in nb_df["gal4_line"].unique()
        if line not in skip_values and not str(line).startswith("ERROR")
    ]

    log.info(f"Querying VFB for {len(gal4_lines)} unique GAL4 lines")

    # Build a lookup from GAL4 line back to body_ids
    line_to_bodies = {}
    for _, row in nb_df.iterrows():
        line = row["gal4_line"]
        bid = row["body_id"]
        line_to_bodies.setdefault(line, set()).add(bid)

    records = []

    for line_name in gal4_lines:
        log.info(f"  Looking up: {line_name}")
        body_ids = line_to_bodies.get(line_name, set())

        try:
            # Try querying VFB by the published name / line label
            # VFB accepts labels, symbols, synonyms, IDs, and xrefs
            term_info = vfb.terms([line_name])

            if term_info is not None and not term_info.empty:
                for _, row in term_info.iterrows():
                    cell_type = row.get("label", row.get("Name", "unknown"))
                    fbbt_id = row.get("id", row.get("ID", ""))
                    # Extract description for gene context
                    description = row.get("description", "")
                    synonyms = row.get("synonyms", "")
                    tags = row.get("tags", "")

                    for bid in body_ids:
                        records.append({
                            "body_id": bid,
                            "gal4_line": line_name,
                            "cell_type": cell_type,
                            "fbbt_id": fbbt_id,
                            "description": description,
                            "synonyms": str(synonyms),
                            "genes": "",  # populated below if available
                        })

                log.info(f"    → Found {len(term_info)} term(s)")
            else:
                log.warning(f"    → No VFB terms found for '{line_name}'")
                for bid in body_ids:
                    records.append({
                        "body_id": bid,
                        "gal4_line": line_name,
                        "cell_type": f"unresolved:{line_name}",
                        "fbbt_id": "",
                        "description": "",
                        "synonyms": "",
                        "genes": "",
                    })

        except Exception as e:
            log.error(f"    → Error querying '{line_name}': {e}", exc_info=True)
            for bid in body_ids:
                records.append({
                    "body_id": bid,
                    "gal4_line": line_name,
                    "cell_type": f"error:{line_name}",
                    "fbbt_id": "",
                    "description": "",
                    "synonyms": "",
                    "genes": str(e),
                })

    # ----- Attempt gene lookup for resolved FBbt IDs -----
    resolved_fbbt = [r["fbbt_id"] for r in records if r["fbbt_id"]]
    if resolved_fbbt:
        try:
            log.info(f"Attempting gene lookup for {len(set(resolved_fbbt))} FBbt IDs")
            for rec in records:
                if rec["fbbt_id"]:
                    try:
                        region_terms = vfb.get_terms_by_region(rec["cell_type"])
                        if region_terms is not None and not region_terms.empty:
                            gene_labels = region_terms["label"].tolist()
                            rec["genes"] = ";".join(gene_labels[:20])
                    except Exception:
                        pass  # gene lookup is best-effort
        except Exception as e:
            log.warning(f"Bulk gene lookup failed: {e}")

    return records


def main():
    nb_df = pd.read_csv(snakemake.input.nb_matches, sep="\t")
    log.info(f"Loaded {len(nb_df)} NeuronBridge matches")

    records = annotate_gal4_lines(nb_df)

    df = pd.DataFrame(records)
    df.to_csv(snakemake.output.tsv, sep="\t", index=False)
    log.info(f"Wrote {len(df)} rows to {snakemake.output.tsv}")


main()
