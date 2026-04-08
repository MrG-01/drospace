"""
Step 1: NeuronBridge Lookup
===========================
Query the NeuronBridge API for each EM body ID to find matching GAL4 lines.

Input:  data/sampled_body_ids.tsv
Output: results/01_neuronbridge_matches.tsv
"""

import sys
import logging
import pandas as pd

logging.basicConfig(
    filename=snakemake.log[0],
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
log = logging.getLogger(__name__)


def query_neuronbridge(df_input, max_matches, min_score):
    """
    Query NeuronBridge for precomputed EM → LM matches.

    df_input should be a DataFrame with 'body_id' and 'cell_type'.
    """
    from neuronbridge import client
    import requests

    # Monkey-patch to bypass pydantic Extra.forbid errors caused by new Janelia API fields
    _orig_json = requests.Response.json
    def patched_json(self, **kwargs):
        data = _orig_json(self, **kwargs)
        def scrub(d):
            if isinstance(d, dict):
                if 'defaultSearchLibrary' in d:
                    del d['defaultSearchLibrary']
                for k, v in d.items():
                    scrub(v)
            elif isinstance(d, list):
                for v in d:
                    scrub(v)
        try:
            scrub(data)
        except Exception as e:
            log.warning(f"Error patching JSON: {e}")
        return data
    requests.Response.json = patched_json

    nb = client.Client()
    
    # Restore original json method
    requests.Response.json = _orig_json
    
    log.info(f"NeuronBridge client initialized (version: {nb.version})")

    records = []

    for _, row in df_input.iterrows():
        body_id = row["body_id"]
        cell_type = row["cell_type"]
        log.info(f"Querying body ID: {body_id} (cell_type: {cell_type})")
        
        # Base record template
        base_rec = {
            "body_id": body_id,
            "external_cell_type": cell_type,
        }

        try:
            # Get the EM neuron image/metadata
            em_image = nb.get_em_image(body_id)

            if em_image is None:
                log.warning(f"No EM image found for body ID {body_id}")
                records.append({**base_rec, **{
                    "match_rank": 0,
                    "gal4_line": "NOT_FOUND",
                    "score": 0.0,
                    "algorithm": "none",
                    "published_name": "",
                }})
                continue

            # Fetch CDS matches for this EM image
            cdm_matches = nb.get_cds_matches(em_image)

            if cdm_matches is None or len(cdm_matches) == 0:
                log.warning(f"No CDS matches for body ID {body_id}")
                # Try PPP matches as fallback
                pppm_matches = nb.get_ppp_matches(em_image)
                if pppm_matches is not None and len(pppm_matches) > 0:
                    matches = pppm_matches
                    algo = "ppp"
                else:
                    log.warning(f"No PPP matches either for body ID {body_id}")
                    records.append({**base_rec, **{
                        "match_rank": 0,
                        "gal4_line": "NO_MATCHES",
                        "score": 0.0,
                        "algorithm": "none",
                        "published_name": "",
                    }})
                    continue
            else:
                matches = cdm_matches
                algo = "cds"

            # Process matches: sort by score, filter, and take top-N
            for rank, match in enumerate(matches[:max_matches], start=1):
                score = getattr(match, "score", 0.0) or 0.0
                score = float(score)

                if score < min_score:
                    continue

                # Extract the published name / line name
                published_name = getattr(match, "publishedName", "") or ""
                line_name = getattr(match, "lineName", published_name) or published_name

                # The GAL4 line identifier
                gal4_line = published_name if published_name else line_name

                records.append({**base_rec, **{
                    "match_rank": rank,
                    "gal4_line": gal4_line,
                    "score": score,
                    "algorithm": algo,
                    "published_name": published_name,
                }})

            log.info(
                f"  Found {min(len(matches), max_matches)} matches for {body_id}"
            )

        except Exception as e:
            log.error(f"Error querying body ID {body_id}: {e}", exc_info=True)
            records.append({**base_rec, **{
                "match_rank": 0,
                "gal4_line": f"ERROR: {e}",
                "score": 0.0,
                "algorithm": "error",
                "published_name": "",
            }})

    return records


def main():
    input_tsv = snakemake.input.tsv
    max_matches = snakemake.params.max_matches
    min_score = snakemake.params.min_score

    df_input = pd.read_csv(input_tsv, sep="\t")
    
    log.info(f"Starting NeuronBridge lookup for {len(df_input)} cell types/body IDs")
    log.info(f"  max_matches={max_matches}, min_score={min_score}")

    records = query_neuronbridge(df_input, max_matches, min_score)

    df = pd.DataFrame(records)
    df.to_csv(snakemake.output.tsv, sep="\t", index=False)
    log.info(f"Wrote {len(df)} rows to {snakemake.output.tsv}")


main()
