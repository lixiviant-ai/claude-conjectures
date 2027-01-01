"""Exact local single-modification residue-inclusion evaluator for topdown_peaks requests.

Python >=3.10 standard library only. Zero external dependencies and zero bare asserts.
"""
from __future__ import annotations

import csv
import io

from baselines.chain_math import require


def evaluate_topdown_peaks_request(req: dict[str, object]) -> tuple[list[int], str]:
    """Enumerate all single-modification candidate sites consistent with peak_list_tsv."""
    require(
        req.get("schema") == "lixiviant.proteomics.proteoform-localization-request.v1",
        f"unexpected request schema: {req.get('schema')}",
    )
    require(
        req.get("analysis_mode") == "topdown_peaks",
        f"unexpected analysis_mode: {req.get('analysis_mode')}",
    )
    params = req.get("parameters")
    require(isinstance(params, dict), "missing parameters object")
    seq_len = int(params["sequence_length"])
    mod_count = int(params["modification_count"])
    sites = [int(s) for s in params["candidate_sites"]]
    require(seq_len >= 2 and mod_count == 1, "only single-modification requests supported")
    require(len(sites) > 0 and len(sites) == len(set(sites)), "invalid candidate_sites")
    require(all(1 <= s <= seq_len for s in sites), "candidate site out of 1..sequence_length")

    peak_tsv = str(params["peak_list_tsv"])
    rows = list(csv.DictReader(io.StringIO(peak_tsv), delimiter="\t"))
    require(len(rows) > 0, "empty peak_list_tsv")

    compatible = set(sites)
    for row in rows:
        ion_type = row["ion_type"]
        ion_num = int(row["ion_number"])
        mc = int(row["mod_count"])
        require(ion_type in ("b", "y"), f"unsupported ion_type: {ion_type}")
        require(0 < ion_num < seq_len, f"ion_number out of bounds: {ion_num}")
        require(mc in (0, 1), f"unsupported mod_count: {mc}")
        compatible = {
            s
            for s in compatible
            if int((s > seq_len - ion_num) if ion_type == "y" else (s <= ion_num)) == mc
        }

    ordered = sorted(compatible)
    status = ["inconsistent_fragments", "uniquely_localized", "ambiguous_localization"][
        min(len(ordered), 2)
    ]
    return ordered, status
