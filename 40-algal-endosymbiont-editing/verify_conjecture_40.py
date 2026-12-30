#!/usr/bin/env python3
"""
Standalone First-Principles Verifier for Claude Conjecture #40
(40-algal-endosymbiont-editing: Revision 3 bounded descriptive audit).

Requirements:
- Python 3.9+ standard library only (zero external packages, zero network calls).
- Safe under `python -B -I -O` (explicit local path bootstrap, zero bare `assert`).
- Enforces exact sha256_manifest.json membership (no missing or extra files),
  exact byte sizes, SHA-256 digests, Unix LF line endings, and reconstructed
  provenance labeling on all CC40R_* input tables.
- Separates locally recomputed arithmetic, literal sequence checks, and optimization
  from summaries derived from exported records or upstream archive scans.
- Recomputes primary-data checks, oriented switches, exact Fisher/binomial tests,
  exact conditional permutations & complete-case/Frechet/M-fixed/closer 3-run
  Figure-4 R_TO_C (75/85, 0/85 M-ALT) chance-fusion diagnostics, 1,276 -> 630
  transition accounting with explicit 288 tie conventions, all-24 Hsp90 translations,
  whole-library CC40R_00324 holdout, flowcell & single-series reconciled clean G-cohort
  audits (5,059/5,059 + 23-fragment difference ledger), disjoint DNA D01..D10 sums &
  executable switch eligibility (in_strict_std0_m_563, 813 within-run / 809 pooled),
  17/17 Logan contrary leads, matched ERR868493.20276130, 32-query direct H ledger,
  borrowed mu=77 sensitivity, 216-row paralog-panel cost parity with explicit
  two-stage vs. exhaustive placement testing on spot 128543156 R1 and Panel 3b
  5-level same-library counterfactual, and reconciled Tier 2 bounds with exact
  obs_Q_sub = full_oriented_ERR1711937_205814[78:346] crosswalk.
- Ships `--self-test --tmp-dir <dir>` running 28 negative mutations (including
  25 refreshed-manifest semantic corruptions) to verify rejection integrity.
"""
import argparse
import ast
import csv
from decimal import Decimal
import hashlib
import json
import os
import shutil
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from baselines.conditional_fusion_exact import (
    empirical_independent_arm_baseline,
    summarise_conditional_groups,
)
from baselines.regenerate_rev2_tables import (
    regenerate_chance_fusion,
    regenerate_dna_disjoint_and_eligibility,
    regenerate_hsp90_all24,
    regenerate_switch_ledger,
)
from baselines.score_switches_and_q import (
    best_exact_crop_match,
    exact_binomial_two_sided,
    exact_fisher_two_sided,
    place_oriented_read,
    revcomp,
    score_oriented_switch,
)
from baselines.verify_dna_reversal_and_bounds import (
    exact_paralog_support_dp,
    nb_q_threshold,
    poisson_q_threshold,
    verify_direct_h_hit,
    zero_event_upper_bound,
)


class VerificationError(RuntimeError):
    """Raised whenever any integrity, provenance, or scientific check fails."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_tsv(path: Path) -> list:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def load_fasta(path: Path) -> dict:
    seqs = {}
    cur_id = None
    chunks = []
    for raw_ln in path.read_text(encoding="utf-8").splitlines():
        ln = raw_ln.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            if cur_id is not None:
                seqs[cur_id] = "".join(chunks)
            cur_id = ln[1:].split()[0]
            chunks = []
        else:
            chunks.append(ln.upper())
    if cur_id is not None:
        seqs[cur_id] = "".join(chunks)
    return seqs


# ---------------------------------------------------------------------------
# Block 1: Manifest Exact Membership, LF Hygiene, AST Zero-Assert, Provenance
# ---------------------------------------------------------------------------
def check_block1_manifest_and_hygiene(root: Path) -> dict:
    manifest_p = root / "sha256_manifest.json"
    require(manifest_p.is_file(), f"Missing sha256_manifest.json at {manifest_p}")
    manifest_raw = manifest_p.read_bytes()
    require(b"\r" not in manifest_raw, "sha256_manifest.json contains CR/CRLF bytes")
    manifest = json.loads(manifest_raw.decode("utf-8"))
    files_spec = manifest.get("files")
    require(isinstance(files_spec, dict) and len(files_spec) > 0, "Empty manifest files map")

    actual_rel = set()
    for sub in ("inputs", "results", "baselines"):
        sub_dir = root / sub
        require(sub_dir.is_dir(), f"Missing required directory: {sub}")
        for p in sorted(sub_dir.rglob("*")):
            if p.is_file():
                if "__pycache__" in p.parts or p.suffix == ".pyc":
                    continue
                rel = p.relative_to(root).as_posix()
                actual_rel.add(rel)

    expected_rel = set(files_spec.keys())
    missing = sorted(expected_rel - actual_rel)
    extra = sorted(actual_rel - expected_rel)
    require(not missing, f"Missing manifested files: {missing}")
    require(not extra, f"Extra unmanifested files in manifest scope: {extra}")

    total_bytes = 0
    for rel in sorted(expected_rel):
        fp = root / rel
        raw = fp.read_bytes()
        total_bytes += len(raw)
        require(b"\r" not in raw, f"Non-LF (CR/CRLF) bytes detected in {rel}")
        exp = files_spec[rel]
        require(len(raw) == int(exp["bytes"]), f"Byte size mismatch in {rel}: {len(raw)} != {exp['bytes']}")
        digest = sha256_bytes(raw)
        require(digest == exp["sha256"], f"SHA-256 mismatch in {rel}: {digest} != {exp['sha256']}")

    py_files = [root / "verify_conjecture_40.py"] + sorted((root / "baselines").glob("*.py"))
    for pf in py_files:
        if pf.is_file():
            raw = pf.read_bytes()
            require(b"\r" not in raw, f"Non-LF bytes in Python script {pf.name}")
            tree = ast.parse(raw.decode("utf-8"), filename=str(pf))
            assert_lines = [node.lineno for node in ast.walk(tree) if isinstance(node, ast.Assert)]
            require(not assert_lines, f"Bare assert statement(s) forbidden in {pf.name} at lines {assert_lines}")

    provenance_tables = (
        "inputs/decisive_targets_panel.tsv",
        "inputs/decisive_competitors.tsv",
        "inputs/decisive_rna_reads.tsv",
        "inputs/decisive_dna_reads.tsv",
        "inputs/lhc_switches_for_conditional.tsv",
        "inputs/rna_h_queries_29.tsv",
        "inputs/rev2_lhc_attrition_ledger.tsv",
        "inputs/rev2_strict_rc_gain5_event_ledger.tsv",
        "inputs/rev2_hsp90_cc40r_00267_all24.tsv",
        "inputs/rev2_logan_dna30_contrary_leads.tsv",
        "inputs/rev2_cc40r_00052_matched_dna.tsv",
        "inputs/rev2_paralog_panel_spots.tsv",
        "inputs/rev2_rna_h_queries_32.tsv",
    )
    for tsv_rel in provenance_tables:
        rows = load_tsv(root / tsv_rel)
        require(len(rows) > 0, f"Empty table {tsv_rel}")
        for idx, r in enumerate(rows, 1):
            pt = r.get("provenance_track")
            require(pt == "reconstructed", f"Invalid provenance_track={pt!r} in {tsv_rel} row {idx}")

    return {
        "provenance_class": "locally_recomputed",
        "manifest_files_verified": len(expected_rel),
        "manifest_total_bytes": total_bytes,
        "crlf_files": 0,
        "ast_asserts": 0,
        "provenance_tables_checked": len(provenance_tables),
    }


# ---------------------------------------------------------------------------
# Block 2: First-Principles Oriented Switch DP, Q-Triplets, Matched DNA & Mosaic
# ---------------------------------------------------------------------------
def check_block2_decisive_reads(root: Path) -> dict:
    targets = {r["pair_id"]: r for r in load_tsv(root / "inputs/decisive_targets_panel.tsv")}
    comps = {r["contig_id"]: r for r in load_tsv(root / "inputs/decisive_competitors.tsv")}
    rna_reads = {f"{r['run']}.{r['spot_id']}": r for r in load_tsv(root / "inputs/decisive_rna_reads.tsv")}
    dna_reads = {f"{r['run']}:{r['spot_id']}": r for r in load_tsv(root / "inputs/decisive_dna_reads.tsv")}

    # 2a. TruSeq MS ERR1740118.123233899 (CC40R_00083)
    r1 = rna_reads["ERR1740118.123233899"]
    t83 = targets["CC40R_00083"]
    pl1 = place_oriented_read(r1["r1_seq"], r1["r1_qual"], t83["s_win_seq"], t83["m_win_seq"])
    sib83 = best_exact_crop_match(pl1["qsub"], comps["ERR1712078_50034"]["full_oriented_seq"])
    sc1 = score_oriented_switch(
        pl1["qsub"], pl1["qqual"], pl1["s_crop"], pl1["m_crop"],
        competitors={"SIB_50034": sib83[1]} if sib83 else {}, min_phred=20, min_arm_votes=3,
    )
    require(sc1["ms_gain_comp"] is not None and sc1["ms_gain_comp"] >= 8, f"TruSeq MS 123233899 lost MS gain: {sc1}")
    require(sc1["sm_gain_comp"] is None or sc1["sm_gain_comp"] <= 0, f"TruSeq MS 123233899 unexpected SM gain: {sc1}")

    # 2b. TruSeq MS + Q41 G ERR1719161.32740624 (CC40R_00052) + Matched DNA ERR868493.20276130 (SAMEA2622106)
    r2 = rna_reads["ERR1719161.32740624"]
    t52 = targets["CC40R_00052"]
    s52, m52 = t52["s_win_seq"], t52["m_win_seq"]
    require(s52[93] == "A" and m52[93] == "C", "CC40R_00052 site 93 expected S=A, M=C")
    pl2_r1 = place_oriented_read(r2["r1_seq"], r2["r1_qual"], s52, m52)
    sib52_r1 = best_exact_crop_match(pl2_r1["qsub"], comps["ERR1712224_1850956"]["full_oriented_seq"])
    sc2_r1 = score_oriented_switch(
        pl2_r1["qsub"], pl2_r1["qqual"], pl2_r1["s_crop"], pl2_r1["m_crop"],
        competitors={"SIB_1850956": sib52_r1[1]} if sib52_r1 else {}, min_phred=20, min_arm_votes=3,
    )
    pl2_r2 = place_oriented_read(r2["r2_seq"], r2["r2_qual"], s52, m52)
    sib52_r2 = best_exact_crop_match(pl2_r2["qsub"], comps["ERR1712224_1850956"]["full_oriented_seq"])
    sc2_r2 = score_oriented_switch(
        pl2_r2["qsub"], pl2_r2["qqual"], pl2_r2["s_crop"], pl2_r2["m_crop"],
        competitors={"SIB_1850956": sib52_r2[1]} if sib52_r2 else {}, min_phred=20, min_arm_votes=3,
    )
    require(sc2_r1["ms_gain_comp"] is not None and sc2_r1["ms_gain_comp"] >= 6, f"TruSeq MS 32740624 R1 lost MS gain: {sc2_r1}")
    require(sc2_r2["ms_gain_comp"] is not None and sc2_r2["ms_gain_comp"] >= 12, f"TruSeq MS 32740624 R2 lost MS gain: {sc2_r2}")
    require(r2["r1_seq"][74] == "G" and (ord(r2["r1_qual"][74]) - 33) == 26, "32740624 R1[74]=G(Q26) mismatch")
    rc_r2 = revcomp(r2["r2_seq"])
    require(rc_r2[57] == "G" and (ord(r2["r2_qual"][::-1][57]) - 33) == 41, "32740624 rc(R2)[57]=G(Q41) mismatch")
    unmasked_r2 = [
        sum(a != b for a, b in zip(rc_r2, ref))
        for ref in (s52[36:137], m52[36:137], m52[36:100] + s52[100:137])
    ]
    require(unmasked_r2 == [32, 22, 4], f"32740624 R2 unmasked S/M/MS@100 mismatch: {unmasked_r2}")

    # Matched DNA ERR868493.20276130 in BOTH decisive_dna_reads.tsv and rev2_cc40r_00052_matched_dna.tsv
    d202 = dna_reads["ERR868493:20276130"]
    m052_rows = {r["role"]: r for r in load_tsv(root / "inputs/rev2_cc40r_00052_matched_dna.tsv")}
    m202 = m052_rows["PRIMARY_MATCHED_DNA_SITE93"]
    require(m202["spot_id"] == "20276130" and m202["biosample"] == "SAMEA2622106", "Matched DNA 20276130 metadata mismatch")
    require(m202["r1_seq"] == d202["r1_seq"] and m202["r2_seq"] == d202["r2_seq"], "Matched DNA 20276130 seq parity mismatch")
    require(m202["r2_seq"][21] == "A" and (ord(m202["r2_qual"][21]) - 33) == 41, "ERR868493.20276130 R2[21]=A(Q41) failed")
    require(m202["r2_seq"][16:] == s52[88:173], "ERR868493.20276130 R2[16:101] != S[88:173]")
    require(sum(a != b for a, b in zip(m202["r2_seq"][16:], m52[88:173])) == 49, "20276130 R2 suffix diffs from M != 49")
    require(revcomp(m202["r1_seq"]) == s52[118:219], "ERR868493.20276130 rc(R1) != S[118:219]")
    require(m202["r2_seq"] == s52[80:88] + "TTTTAAAT" + s52[88:173], "ERR868493.20276130 literal S[80:88]+TTTTAAAT+S[88:173] failed")

    # 2c. TruSeq pure-Q molecules (ERR1740118.188494520, 131181928, 110605180) + exact unmasked Hamming vs ERR1739847_575504
    q575 = comps["ERR1739847_575504"]["full_oriented_seq"]
    expected_q_ham = {
        "ERR1740118.188494520": (2, 1),
        "ERR1740118.131181928": (0, 4),
        "ERR1740118.110605180": (1, 0),
    }
    for spot_key, pid, min_g_tot in [
        ("ERR1740118.188494520", "CC40R_00109", 18),
        ("ERR1740118.131181928", "CC40R_00238", 18),
        ("ERR1740118.110605180", "CC40R_00238", 15),
    ]:
        rr = rna_reads[spot_key]
        tt = targets[pid]
        g_pos_map = {}
        non_g_pos_map = {}
        mate_hams = []
        for mate_s, mate_q in ((rr["r1_seq"], rr["r1_qual"]), (rr["r2_seq"], rr["r2_qual"])):
            pl = place_oriented_read(mate_s, mate_q, tt["s_win_seq"], tt["m_win_seq"])
            q_match = best_exact_crop_match(pl["qsub"], q575)
            require(q_match is not None and q_match[0] <= 4, f"TruSeq pure-Q {spot_key} failed Q match")
            mate_hams.append(q_match[0])
            for i in range(pl["ov"]):
                if pl["s_crop"][i] == "A" and pl["m_crop"][i] == "C":
                    tpos = pl["t0"] + i
                    b = pl["qsub"][i]
                    if b == "G":
                        g_pos_map[tpos] = ord(pl["qqual"][i]) - 33
                    else:
                        non_g_pos_map[tpos] = b
        require(tuple(mate_hams) == expected_q_ham[spot_key],
                f"TruSeq pure-Q {spot_key} unmasked R1/R2 Hamming mismatch: {mate_hams} != {expected_q_ham[spot_key]}")
        require(len(g_pos_map) >= min_g_tot and len(non_g_pos_map) == 0,
                f"TruSeq pure-Q {spot_key} A/C->G purity check failed: G={len(g_pos_map)} nonG={len(non_g_pos_map)}")

    # 2d. PsbO_OEE1 (CC40R_00012) observed cDNA states
    t12 = targets["CC40R_00012"]
    rp1 = rna_reads["ERR1711937.122553677"]
    pl_p1 = place_oriented_read(rp1["r1_seq"], rp1["r1_qual"], t12["s_win_seq"], t12["m_win_seq"])
    sc_p1 = score_oriented_switch(pl_p1["qsub"], pl_p1["qqual"], pl_p1["s_crop"], pl_p1["m_crop"], min_phred=20, min_arm_votes=3)
    require(sc_p1["ms_gain_pair"] is not None and sc_p1["ms_gain_pair"] >= 10, f"PsbO 122553677 R1 lost MS/QS gain: {sc_p1}")
    pl_p1_r2 = place_oriented_read(rp1["r2_seq"], rp1["r2_qual"], t12["s_win_seq"], t12["m_win_seq"])
    ac_p1_union = {}
    for pl_m in (pl_p1_r2, pl_p1):
        for i in range(pl_m["ov"]):
            if pl_m["s_crop"][i] == "A" and pl_m["m_crop"][i] == "C":
                ac_p1_union[pl_m["t0"] + i] = pl_m["qsub"][i]
    c_p1 = Counter(ac_p1_union.values())
    require(c_p1["G"] == 18 and c_p1["A"] == 7 and c_p1["C"] == 0, f"PsbO 122553677 18G/7A failed: {dict(c_p1)}")
    require(ac_p1_union.get(187) == "A" and ac_p1_union.get(299) == "G", "PsbO 122553677 early A@187 / G@299 check failed")

    rp2 = rna_reads["ERR1711937.128543156"]
    g12 = {}
    other12 = {}
    for ms, mq in ((rp2["r1_seq"], rp2["r1_qual"]), (rp2["r2_seq"], rp2["r2_qual"])):
        pl = place_oriented_read(ms, mq, t12["s_win_seq"], t12["m_win_seq"])
        for i in range(pl["ov"]):
            if pl["s_crop"][i] == "A" and pl["m_crop"][i] == "C":
                tpos = pl["t0"] + i
                if pl["qsub"][i] == "G":
                    g12[tpos] = True
                else:
                    other12[tpos] = pl["qsub"][i]
    require(len(g12) == 30 and len(other12) == 0, f"PsbO 128543156 pure 30/30 G failed: G={len(g12)}")

    rp3 = rna_reads["ERR1711937.41262738"]
    c15 = Counter()
    seen15 = set()
    for ms, mq in ((rp3["r1_seq"], rp3["r1_qual"]), (rp3["r2_seq"], rp3["r2_qual"])):
        pl = place_oriented_read(ms, mq, t12["s_win_seq"], t12["m_win_seq"])
        for i in range(pl["ov"]):
            if pl["s_crop"][i] == "A" and pl["m_crop"][i] == "C":
                tpos = pl["t0"] + i
                if tpos not in seen15:
                    seen15.add(tpos)
                    c15[pl["qsub"][i]] += 1
    require(c15["C"] == 17 and c15["G"] == 14 and c15["A"] == 0, f"PsbO 41262738 17C/14G failed: {dict(c15)}")

    # 2e. CC40R_00324 pair-only non-uniqueness specimen & competitor mosaic architecture
    rfp = rna_reads["ERR1712224.119969515"]
    t324 = targets["CC40R_00324"]
    sib324_full = comps["ERR1712224_4209724"]["full_oriented_seq"]
    require(revcomp(rfp["r1_seq"]) == sib324_full[195:295] and rfp["r2_seq"] == sib324_full[30:131],
            "CC40R_00324 119969515 exact placement on ERR1712224_4209724 failed")
    left_m = sum(1 for i in range(0, 98) if t324["s_win_seq"][i] != t324["m_win_seq"][i] and sib324_full[i + 157] == t324["m_win_seq"][i])
    left_s = sum(1 for i in range(0, 98) if t324["s_win_seq"][i] != t324["m_win_seq"][i] and sib324_full[i + 157] == t324["s_win_seq"][i])
    right_s = sum(1 for i in range(98, 193) if t324["s_win_seq"][i] != t324["m_win_seq"][i] and sib324_full[i + 157] == t324["s_win_seq"][i])
    right_m = sum(1 for i in range(98, 193) if t324["s_win_seq"][i] != t324["m_win_seq"][i] and sib324_full[i + 157] == t324["m_win_seq"][i])
    require((left_m, left_s, right_s, right_m) == (37, 6, 40, 1),
            f"ERR1712224_4209724 mosaic arm counts mismatch: {(left_m, left_s, right_s, right_m)}")

    pl_fp = place_oriented_read(rfp["r1_seq"], rfp["r1_qual"], t324["s_win_seq"], t324["m_win_seq"])
    sib_fp = best_exact_crop_match(pl_fp["qsub"], sib324_full)
    require(sib_fp is not None and sib_fp[0] == 0, "Paralog specimen 119969515 sibling mismatch != 0")
    sc_fp = score_oriented_switch(
        pl_fp["qsub"], pl_fp["qqual"], pl_fp["s_crop"], pl_fp["m_crop"],
        competitors={"SIB_4209724": sib_fp[1]}, min_phred=20, min_arm_votes=3,
    )
    require(sc_fp["ms_gain_pair"] >= 15 and sc_fp["costs_masked"]["SIB_4209724"] == 0 and sc_fp["ms_gain_comp"] < 0,
            f"CC40R_00324 119969515 competition check failed: {sc_fp}")

    # 2f. Hsp90 CC40R_00267 SM specimen (ERR1740118.190670828)
    rh = rna_reads["ERR1740118.190670828"]
    t267 = targets["CC40R_00267"]
    pl_h = place_oriented_read(rh["r1_seq"], rh["r1_qual"], t267["s_win_seq"], t267["m_win_seq"])
    sc_h = score_oriented_switch(pl_h["qsub"], pl_h["qqual"], pl_h["s_crop"], pl_h["m_crop"], min_phred=20, min_arm_votes=3)
    require(sc_h["sm_gain_pair"] is not None and sc_h["sm_gain_pair"] >= 5 and sc_h["sm_cost"] >= 18,
            f"Hsp90 CC40R_00267 SM specimen check failed: {sc_h}")

    # 2g. Matched DNA LITERAL_S specimens (ERR868364:55247846 & ERR868493:105057840)
    for dkey, pid, mate_idx, exp_ac_a in [
        ("ERR868364:55247846", "CC40R_00010", 1, 11),
        ("ERR868493:105057840", "CC40R_00052", 2, 11),
    ]:
        dr = dna_reads[dkey]
        tt = targets[pid]
        seq = dr["r1_seq"] if mate_idx == 1 else dr["r2_seq"]
        qual = dr["r1_phred33"] if mate_idx == 1 else dr["r2_phred33"]
        pl_d = place_oriented_read(seq, qual, tt["s_win_seq"], tt["m_win_seq"])
        sc_d = score_oriented_switch(pl_d["qsub"], pl_d["qqual"], pl_d["s_crop"], pl_d["m_crop"], min_phred=20, min_arm_votes=3)
        require(sc_d["costs_masked"]["S"] == 0 and sc_d["costs_masked"]["M"] >= 40,
                f"DNA LITERAL_S {dkey} failed exact S match: {sc_d['costs_masked']}")
        require(sc_d["ac_counts"]["A"] == exp_ac_a and sc_d["ac_counts"]["G"] == 0 and sc_d["ac_counts"]["C"] == 0,
                f"DNA LITERAL_S {dkey} unexpected A/C/G: {sc_d['ac_counts']}")

    return {
        "provenance_class": "locally_recomputed",
        "decisive_rna_verified": 9,
        "decisive_dna_verified": 3,
        "matched_dna_20276130_site93_q41": True,
        "truseq_ms_123233899_gain_comp": sc1["ms_gain_comp"],
        "truseq_ms_32740624_gain_comp": sc2_r2["ms_gain_comp"],
        "cc40r_00324_mosaic_arms_M_S": [left_m, left_s, right_s, right_m],
    }


# ---------------------------------------------------------------------------
# Block 3: Exact Fisher (SMARTer vs TruSeq) & Exact Binomial Switch Tests
# ---------------------------------------------------------------------------
def check_block3_fisher_and_binomial(root: Path) -> dict:
    sw_rows = load_tsv(root / "results/phase1b_rna_switch_summary.tsv")
    g_rows = load_tsv(root / "results/phase1b_rna_g_and_chemistry.tsv")

    def find_sw(section, subset):
        for r in sw_rows:
            if (
                r["section"] == section
                and r["screen"] == "Q30_5V"
                and r["subset"] == subset
                and r["gain_min"] == "5"
                and r["adapter_filter"] == "ADAPTER_FREE"
            ):
                return r
        raise VerificationError(f"Missing switch summary row: {section}/{subset}")

    rc_all = find_sw("OVERALL_STRICT_BY_LINEAGE", "STRICT_R_TO_C")
    ms_rc, sm_rc = int(rc_all["comp_ms_raw"]), int(rc_all["comp_sm_raw"])
    require(ms_rc == 479 and sm_rc == 151, f"Unexpected STRICT_R_TO_C MS/SM: {ms_rc}/{sm_rc}")
    p_rc = exact_binomial_two_sided(ms_rc, ms_rc + sm_rc)
    require(p_rc < 1e-39, f"Unexpected STRICT_R_TO_C binomial p={p_rc}")

    rc_nolhc = find_sw("WITHOUT_LHC_II", "STRICT_RC_NO_LHC_II")
    ms_nl, sm_nl = int(rc_nolhc["comp_ms_raw"]), int(rc_nolhc["comp_sm_raw"])
    require(ms_nl == 84 and sm_nl == 51, f"Unexpected STRICT_RC_NO_LHC_II MS/SM: {ms_nl}/{sm_nl}")
    p_nl = exact_binomial_two_sided(ms_nl, ms_nl + sm_nl)
    require(abs(p_nl - 0.00568) < 1e-4, f"Unexpected non-LHC_II binomial p={p_nl}")

    chem_smarter = find_sw("BY_CHEMISTRY_RC", "SMARTER")
    chem_rep = find_sw("BY_CHEMISTRY_RC", "SMARTER_REP")
    chem_truseq = find_sw("BY_CHEMISTRY_RC", "TRUSEQ")
    s_foc_ms, s_foc_sm, s_foc_s = int(chem_smarter["comp_ms_raw"]), int(chem_smarter["comp_sm_raw"]), int(chem_smarter["whole_s"])
    s_all_ms = s_foc_ms + int(chem_rep["comp_ms_raw"])
    s_all_s = s_foc_s + int(chem_rep["whole_s"])
    t_ms, t_sm, t_s = int(chem_truseq["comp_ms_raw"]), int(chem_truseq["comp_sm_raw"]), int(chem_truseq["whole_s"])
    require((s_foc_ms, s_foc_sm, s_foc_s, t_ms, t_sm, t_s) == (414, 124, 27092, 15, 14, 1001),
            f"Unexpected chemistry MS/SM/S counts: {(s_foc_ms, s_foc_sm, s_foc_s, t_ms, t_sm, t_s)}")
    p_ms_foc = exact_fisher_two_sided(s_foc_ms, s_foc_s, t_ms, t_s)
    p_ms_all = exact_fisher_two_sided(s_all_ms, s_all_s, t_ms, t_s)
    require(abs(p_ms_foc - 1.0) < 1e-3 and abs(p_ms_all - 0.8938) < 1e-3,
            f"Unexpected SMARTer vs TruSeq MS Fisher p: foc={p_ms_foc}, all={p_ms_all}")

    # Revision 2 chemistry directionality & normalization contrasts
    p_ms_sm_chem = exact_fisher_two_sided(s_foc_ms, s_foc_sm, t_ms, t_sm)
    p_truseq_sign_all = exact_binomial_two_sided(t_ms, t_ms + t_sm)
    p_truseq_sign_ex267 = exact_binomial_two_sided(15, 15 + 6)
    rr_sw_cap = (414 / 507471) / (15 / 214884)
    require(abs(p_ms_sm_chem - 0.006112) < 1e-4, f"Unexpected SMARTer vs TruSeq MS:SM Fisher p={p_ms_sm_chem}")
    require(abs(p_truseq_sign_all - 1.0) < 1e-6 and abs(p_truseq_sign_ex267 - 0.078354) < 1e-4,
            f"Unexpected TruSeq sign test p: all={p_truseq_sign_all}, ex267={p_truseq_sign_ex267}")
    require(abs(rr_sw_cap - 11.68697) < 1e-3, f"Unexpected MS/sw_capable ratio: {rr_sw_cap}")

    def find_fisher(group, cat):
        for r in g_rows:
            if r["section"] == "CHEMISTRY_NORMALIZED_FISHER" and r["group"] == group and r["category"] == cat:
                return r
        raise VerificationError(f"Missing CHEMISTRY_NORMALIZED_FISHER row: {group}/{cat}")

    f_q_all = find_fisher("SMARTER_FOCAL_vs_TRUSEQ", "HIGH_G_Q_G5_F75_PER_S_ALL_LOCI")
    sm_q_cnt, sm_q_den, tr_q_cnt, tr_q_den = int(f_q_all["A"]), int(f_q_all["C"]), int(f_q_all["G"]), int(f_q_all["T"])
    require((sm_q_cnt, sm_q_den, tr_q_cnt, tr_q_den) == (470, 33182, 24, 1254), "HIGH_G_Q all-loci counts mismatch")
    p_q_all = exact_fisher_two_sided(sm_q_cnt, sm_q_den, tr_q_cnt, tr_q_den)
    require(abs(p_q_all - 0.1476) < 2e-3 and abs(p_q_all - float(f_q_all["g_rate"])) < 1e-4, f"HIGH_G_Q Fisher p mismatch: {p_q_all}")

    f_q_mat = find_fisher("SMARTER_FOCAL_vs_TRUSEQ", "HIGH_G_Q_G5_F75_PER_S_MATCHED_LOCI")
    sm_m_cnt, sm_m_den, tr_m_cnt, tr_m_den = int(f_q_mat["A"]), int(f_q_mat["C"]), int(f_q_mat["G"]), int(f_q_mat["T"])
    require((sm_m_cnt, sm_m_den, tr_m_cnt, tr_m_den) == (344, 25094, 24, 1254), "HIGH_G_Q matched-136 counts mismatch")
    p_q_matched = exact_fisher_two_sided(sm_m_cnt, sm_m_den, tr_m_cnt, tr_m_den)
    require(abs(p_q_matched - 0.1378) < 2e-3 and abs(p_q_matched - float(f_q_mat["g_rate"])) < 1e-4, f"HIGH_G_Q matched Fisher p mismatch: {p_q_matched}")

    return {
        "provenance_class": "locally_recomputed",
        "strict_rc_ms_sm": [ms_rc, sm_rc],
        "strict_rc_binomial_p": p_rc,
        "no_lhc_ms_sm": [ms_nl, sm_nl],
        "fisher_ms_per_s_p": round(p_ms_foc, 4),
        "fisher_ms_sm_dir_p": round(p_ms_sm_chem, 6),
        "truseq_sign_all_and_ex267_p": [round(p_truseq_sign_all, 4), round(p_truseq_sign_ex267, 6)],
        "ms_per_sw_capable_ratio": round(rr_sw_cap, 4),
        "fisher_high_g_q_all_p": round(p_q_all, 4),
        "fisher_high_g_q_matched136_p": round(p_q_matched, 4),
    }


# ---------------------------------------------------------------------------
# Block 4: Chance-Fusion Exact Permutations, Complete-Case n=211, Fig-4 & Attrition
# ---------------------------------------------------------------------------
def check_block4_chance_fusion(root: Path) -> dict:
    rows_all = load_tsv(root / "inputs/lhc_switches_for_conditional.tsv")
    rows_ns = load_tsv(root / "inputs/lhc_nonswitch_parental_baseline.tsv")
    summ_rows = {
        (r["dataset"], r["stratification"]): r
        for r in load_tsv(root / "results/phase1b_chance_fusion_summary.tsv")
    }
    require(len(rows_all) == 346, f"Expected 346 LHC_II switch rows, got {len(rows_all)}")
    rows_g5 = [r for r in rows_all if r["in_gain5"] == "1"]
    require(len(rows_g5) == 221, f"Expected 221 gain>=5 LHC_II switch rows, got {len(rows_g5)}")

    # Verify zero 0.0 underflows in phase1b_chance_fusion_summary.tsv using Decimal
    for (ds, st), row in summ_rows.items():
        if row["p_at_least"] != "NA":
            val = Decimal(row["p_at_least"])
            require(val > 0, f"Underflowed zero p_at_least in phase1b_chance_fusion_summary.tsv: {ds}/{st}")

    def run_strats(subset_rows: list, ds_name: str):
        strats = {
            "1_NAIVE_POOLED_LOCUS_ALLELE": {"all": [(r["left"], r["right"]) for r in subset_rows]},
            "2_STRAT_LIBRARY": defaultdict(list),
            "3_STRAT_LIBRARY_X_LOCUS": defaultdict(list),
            "4_STRAT_LIB_X_LOCUS_X_BND_X_CALL": defaultdict(list),
            "5_POOLED_BINARY_REF_ALT": {"all": [(r["left_allele"], r["right_allele"]) for r in subset_rows]},
        }
        for r in subset_rows:
            strats["2_STRAT_LIBRARY"][r["library"]].append((r["left"], r["right"]))
            strats["3_STRAT_LIBRARY_X_LOCUS"][f"{r['library']}|{r['locus']}"].append((r["left"], r["right"]))
            strats["4_STRAT_LIB_X_LOCUS_X_BND_X_CALL"][r["stratum"]].append((r["left"], r["right"]))
        out = {}
        for sname, grps in strats.items():
            res = summarise_conditional_groups(grps)
            exp_row = summ_rows[(ds_name, sname)]
            require(res["n"] == int(exp_row["n_resolved"]), f"{ds_name}/{sname} n mismatch")
            require(res["observed"] == int(exp_row["observed_matches"]), f"{ds_name}/{sname} obs mismatch")
            require(abs(res["expected"] - float(exp_row["expected_matches"])) < 2e-3, f"{ds_name}/{sname} expected mismatch")
            require(res["minimum"] == int(exp_row["min_possible"]) and res["maximum"] == int(exp_row["max_possible"]),
                    f"{ds_name}/{sname} min/max mismatch")
            out[sname] = {"obs": res["observed"], "exp": round(res["expected"], 4)}
        return out

    run_strats(rows_all, "LHC_II_SURV_MS_SM_GAIN3_ADFREE")
    res_g5 = run_strats(rows_g5, "LHC_II_SURV_MS_SM_GAIN5_ADFREE")

    emp_g3 = empirical_independent_arm_baseline(rows_ns, len(rows_all))
    emp_g5 = empirical_independent_arm_baseline([r for r in rows_ns if r["in_gain5"] == "1"], len(rows_g5))
    require(abs(emp_g3["scaled_expected"] - float(summ_rows[("LHC_II_SURV_MS_SM_GAIN3_ADFREE", "6_INDEP_ARM_NONSWITCH_PARENTAL_FREQ")]["expected_matches"])) < 0.05,
            "Empirical baseline G3 mismatch")
    require(abs(emp_g5["scaled_expected"] - float(summ_rows[("LHC_II_SURV_MS_SM_GAIN5_ADFREE", "6_INDEP_ARM_NONSWITCH_PARENTAL_FREQ")]["expected_matches"])) < 0.05,
            "Empirical baseline G5 mismatch")

    # Revision 2 complete-case n=211, Fig-4 3-run, DP>=30, Frechet, M-fixed, attrition & exact tails
    cf_regen = regenerate_chance_fusion(root)
    audit_by_sub = {r["subset"]: r for r in load_tsv(root / "results/rev2_chance_fusion_audit.tsv")}

    for sub_key in (
        "GAIN5_ALL_9RUNS",
        "GAIN5_FIG4_3RUNS",
        "GAIN5_FIG4_3RUNS_R_TO_C",
        "GAIN5_FIG4_3RUNS_TRANSITION_ONLY",
        "GAIN5_Q30_5V_FIG4_3RUNS_R_TO_C",
        "GAIN5_DP_GE_30",
    ):
        calc = cf_regen[sub_key]
        tab = audit_by_sub[sub_key]
        require(calc["n_resolved"] == int(tab["n_resolved"]), f"{sub_key} n_resolved mismatch")
        require(calc["lib_locus_var_M"] == int(tab["lib_locus_var_M"]) == 0, f"{sub_key} expected 0 M-varying groups")
        require(calc["n_complete"] == int(tab["n_complete"]), f"{sub_key} n_complete mismatch")
        require(calc["cc_obs_matches"] == int(tab["cc_obs_matches"]), f"{sub_key} cc_obs_matches mismatch")
        require(abs(calc["cc_exp_indep_matches"] - float(tab["cc_exp_indep_matches"])) < 1e-4, f"{sub_key} indep exp mismatch")
        require(abs(calc["cc_frechet_lo"] - float(tab["cc_frechet_lo"])) < 1e-4, f"{sub_key} Frechet lo mismatch")
        require(abs(calc["cc_frechet_hi"] - float(tab["cc_frechet_hi"])) < 1e-4, f"{sub_key} Frechet hi mismatch")
        require(abs(calc["cc_exp_M_fixed_S_resampled"] - float(tab["cc_exp_M_fixed_S_resampled"])) < 1e-4, f"{sub_key} M-fixed mismatch")

    g5_all = cf_regen["GAIN5_ALL_9RUNS"]
    g5_f4 = cf_regen["GAIN5_FIG4_3RUNS"]
    g5_f4_rc = cf_regen["GAIN5_FIG4_3RUNS_R_TO_C"]
    g5_f4_tr = cf_regen["GAIN5_FIG4_3RUNS_TRANSITION_ONLY"]
    g5_f4_q30 = cf_regen["GAIN5_Q30_5V_FIG4_3RUNS_R_TO_C"]
    g5_30 = cf_regen["GAIN5_DP_GE_30"]
    require((g5_all["n_complete"], g5_all["cc_obs_matches"], g5_all["cc_obs_M_ALT"], g5_all["cc_obs_S_ALT"]) == (211, 193, 2, 20),
            f"GAIN5_ALL_9RUNS complete-case mismatch: {g5_all}")
    require(abs(g5_all["cc_frechet_lo"] - 161.2631) < 1e-3 and abs(g5_all["cc_frechet_hi"] - 169.8834) < 1e-3,
            "GAIN5_ALL_9RUNS Frechet range mismatch")
    require(abs(g5_all["cc_exp_M_fixed_S_resampled"] - 200.5160) < 1e-3, "GAIN5_ALL_9RUNS M-fixed mismatch")
    require((g5_f4["REF_REF"], g5_f4["REF_ALT"], g5_f4["ALT_REF"], g5_f4["ALT_ALT"]) == (96, 11, 0, 0),
            f"Fig-4 3-run counts mismatch: {g5_f4}")
    require((g5_f4["bin_REF_REF"], g5_f4["bin_REF_ALT"], g5_f4["lib_locus_bnd_bins"], g5_f4["bin_discordant"]) == (56, 6, 62, 0),
            f"Fig-4 3-run collapsed bin counts mismatch: {g5_f4}")
    require((g5_f4_rc["REF_REF"], g5_f4_rc["REF_ALT"], g5_f4_rc["ALT_REF"], g5_f4_rc["ALT_ALT"]) == (75, 10, 0, 0)
            and (g5_f4_rc["bin_REF_REF"], g5_f4_rc["lib_locus_bnd_bins"]) == (45, 50)
            and (g5_f4_rc["n_complete"], g5_f4_rc["cc_obs_matches"], g5_f4_rc["cc_obs_M_ALT"]) == (82, 72, 0)
            and abs(g5_f4_rc["cc_exp_indep_matches"] - 63.0648) < 1e-3
            and abs(g5_f4_rc["cc_exp_M_ALT"] - 18.3384) < 1e-3,
            f"Closer Fig-4 3-run R_TO_C mismatch: {g5_f4_rc}")
    require((g5_f4_tr["matches_all"], g5_f4_tr["n_resolved"], g5_f4_tr["bin_REF_REF"], g5_f4_tr["lib_locus_bnd_bins"]) == (21, 22, 11, 12),
            f"Closer Fig-4 3-run TRONLY mismatch: {g5_f4_tr}")
    require((g5_f4_q30["matches_all"], g5_f4_q30["n_resolved"], g5_f4_q30["bin_REF_REF"], g5_f4_q30["lib_locus_bnd_bins"], g5_f4_q30["cc_obs_M_ALT"]) == (71, 79, 44, 48, 0),
            f"Closer Fig-4 3-run Q30 R_TO_C mismatch: {g5_f4_q30}")
    require(g5_30["n_complete"] == 165 and g5_30["cc_obs_matches"] == 152 and g5_30["cc_obs_M_ALT"] == 0,
            f"DP>=30 complete-case mismatch: {g5_30}")

    # Exact attrition cascade
    att_q20 = cf_regen["attrition"]["Q20_3V_STRICT_ALL_LHC_G5"]
    att_q30 = cf_regen["attrition"]["Q30_5V_STRICT_RC_LHC_G5_495"]
    require((att_q20["raw"], att_q20["dedup"], att_q20["both_arm_marked"], att_q20["resolved"], att_q20["complete_scored"])
            == (666, 652, 282, 221, 211), f"Q20/3v attrition mismatch: {att_q20}")
    require((att_q30["raw"], att_q30["dedup"], att_q30["both_arm_marked"], att_q30["resolved"], att_q30["complete_scored"])
            == (495, 483, 224, 179, 169), f"Q30/5v 495-pool attrition mismatch: {att_q30}")

    # Exact non-zero gain-3 permutation tails
    tails = {(r["dataset"], r["scheme"]): r for r in load_tsv(root / "results/rev2_chance_fusion_exact_tails.tsv")}
    t_pool = tails[("GAIN3_ALL_9RUNS", "1_NAIVE_POOLED_LOCUS_ALLELE")]
    t_lib = tails[("GAIN3_ALL_9RUNS", "2_STRAT_LIBRARY")]
    require(Decimal(t_pool["p_ge_sci"]) > 0 and t_pool["p_ge_sci"] == "1.2995482521E-448", f"Gain3 pooled tail mismatch: {t_pool}")
    require(Decimal(t_lib["p_ge_sci"]) > 0 and t_lib["p_ge_sci"] == "2.8173723253E-348", f"Gain3 library tail mismatch: {t_lib}")

    return {
        "provenance_class": "locally_recomputed",
        "gain5_complete_n211_obs_vs_indep": [193, round(g5_all["cc_exp_indep_matches"], 4)],
        "gain5_frechet_bounds": [round(g5_all["cc_frechet_lo"], 4), round(g5_all["cc_frechet_hi"], 4)],
        "gain5_m_fixed_exp": round(g5_all["cc_exp_M_fixed_S_resampled"], 4),
        "gain5_fig4_3runs_raw_and_bin": ["96/107", "56/62"],
        "gain5_fig4_3runs_rc_raw_bin_and_scored": ["75/85", "45/50", "72/82 vs 63.06 (0 vs 18.34 M-ALT)"],
        "gain5_lib_locus_var_M": "0/79",
        "attrition_q20_and_q30": [[666, 652, 282, 221, 211], [495, 483, 224, 179, 169]],
        "gain3_exact_tails_nonzero": [t_pool["p_ge_sci"], t_lib["p_ge_sci"]],
        "gain5_strat_lib_locus_exp": res_g5["3_STRAT_LIBRARY_X_LOCUS"]["exp"],
    }


# ---------------------------------------------------------------------------
# Block 5: Fig. 3a DNA Reversal + 30-Run Logan DNA + Borrowed mu=77 Bounds
# ---------------------------------------------------------------------------
def check_block5_dna_reversal_and_bounds(root: Path) -> dict:
    rev_rows = load_tsv(root / "results/phase1b_dna_reversal_summary.tsv")
    logan30 = load_tsv(root / "results/phase1b_logan_dna30_summary.tsv")
    host_rows = load_tsv(root / "results/phase1b_dna_host_bounds_and_exon_sensitivity.tsv")
    ctrl_rows = load_tsv(root / "results/phase1b_dna_switch_and_g_controls.tsv")
    host_ref = load_json(root / "results/rev2_host_and_stn110_refinements.json")

    def find_rev(axis, stratum, rule="V1_SINGLE_MATE", diag="D_COVERED_10"):
        for r in rev_rows:
            if r["axis"] == axis and r["stratum"] == stratum and r["rule_variant"] == rule and r["diag_rule"] == diag:
                return r
        raise VerificationError(f"Missing DNA reversal row: {axis}/{stratum}/{rule}/{diag}")

    r_std0 = find_rev("RULE_VARIANT", "STRICT_CODING_STD0_IN_FULL")
    require(int(r_std0["S"]) == 564 and int(r_std0["M"]) == 0, f"STRICT_CODING_STD0 DNA S/M mismatch")
    r_rc = find_rev("SELECTION_EFFECT", "STRICT_CODING_STD0_R_TO_C")
    r_tr = find_rev("SELECTION_EFFECT", "STRICT_CODING_STD0_TRANS_ONLY")
    require(int(r_rc["S"]) == 535 and int(r_tr["S"]) == 29 and int(r_rc["M"]) == 0 and int(r_tr["M"]) == 0, "STD0 split mismatch")
    r_gc = find_rev("SELECTION_EFFECT", "SYNONYMOUS_GC_MIMIC_ALL")
    require(int(r_gc["S"]) == 1406 and int(r_gc["M"]) == 16080, "SYNONYMOUS_GC_MIMIC DNA S/M mismatch")
    r_all = find_rev("RULE_VARIANT", "ALL_2562_FULL_PANEL")
    require(int(r_all["S"]) == 2781 and int(r_all["M"]) == 21663, "ALL_2562 DNA reversal S/M mismatch")

    l30_per_run = defaultdict(Counter)
    l30_all_rows = defaultdict(Counter)
    runs_seen = set()
    for r in logan30:
        if r["run"] == "ALL_RUNS":
            l30_all_rows[r["tier_group"]][r["class"]] += int(r["n_contig_hits"])
        else:
            runs_seen.add(r["run"])
            l30_per_run[r["tier_group"]][r["class"]] += int(r["n_contig_hits"])
    require(len(runs_seen) == 30, f"Expected 30 Logan DNA runs, got {len(runs_seen)}")
    require(l30_per_run == l30_all_rows, "Logan DNA 30-run sum mismatch vs ALL_RUNS subtotals")
    str_s30 = l30_per_run["STRICT_PLUS_STR"]["LITERAL_S"] + l30_per_run["STRICT_PLUS_STR"]["LITERAL_S_WITH_G"]
    str_m30 = l30_per_run["STRICT_PLUS_STR"]["LITERAL_M"] + l30_per_run["STRICT_PLUS_STR"]["LITERAL_M_WITH_G"]
    all_s30 = sum(c["LITERAL_S"] + c["LITERAL_S_WITH_G"] for c in l30_per_run.values())
    all_m30 = sum(c["LITERAL_M"] + c["LITERAL_M_WITH_G"] for c in l30_per_run.values())
    require(str_s30 > str_m30 * 10 and all_m30 > all_s30 * 3, "Logan30 reversal invariants failed")

    # Borrowed mu=77 Poisson & NB thresholds including k=0.5 cutoff 2.591 and 75 bp NB k=1 P(0)=0.080148
    q_pois = poisson_q_threshold(77.0, 0.05)
    q_nb2 = nb_q_threshold(77.0, 2.0, 0.05)
    q_nb1 = nb_q_threshold(77.0, 1.0, 0.05)
    q_nb05 = nb_q_threshold(77.0, 0.5, 0.05)
    found_bounds = {r["stratum"]: float(r["metric_1"]) for r in host_rows if r["section"] == "HOST_RECOVERY_BOUNDS"}
    require(abs(found_bounds["POISSON_MU_77"] - q_pois) < 2e-5, "Poisson q_05 mismatch")
    require(abs(found_bounds["NEGBIN_MU_77_k=2"] - q_nb2) < 2e-5, "NB k=2 q_05 mismatch")
    require(abs(found_bounds["NEGBIN_MU_77_k=1"] - q_nb1) < 2e-5, "NB k=1 q_05 mismatch")
    require(abs(q_nb05 - 2.590909) < 1e-4, f"NB k=0.5 cutoff mismatch: {q_nb05}")

    hr = host_ref["host_bounds_refinements"]
    require(abs(hr["exact_5pct_cutoffs_at_mu77"]["NB_k0p5"] - q_nb05) < 2e-5, "Refinement JSON NB k=0.5 cutoff mismatch")
    kp75 = hr["key_verified_sensitivity_points"]["FIXED_EXON_75bp_div0"]
    q75_b = float(kp75["model_B_end2end_rel_yield"])
    p0_75_k1 = 1.0 / (1.0 + 77.0 * q75_b)
    require(abs(q75_b - 0.14905) < 1e-5 and abs(p0_75_k1 - 0.080148) < 1e-5, f"75bp Model B NB k=1 P(0) mismatch: {p0_75_k1}")
    require(abs(float(kp75["P0_modelB_NB_k1_mu77"]) - p0_75_k1) < 2e-5, "Refinement JSON 75bp P(0) mismatch")

    exon_50 = [r for r in host_rows if r["section"] == "EXON_SENSITIVITY_SIM" and r["stratum"] == "FIXED_EXON_50bp" and r["param"] == "div=0.0%"]
    exon_115 = [r for r in host_rows if r["section"] == "EXON_SENSITIVITY_SIM" and r["stratum"] == "REALISTIC_ALGAL_LOGNORM_MED115" and r["param"] == "div=0.0%"]
    require(len(exon_50) == 1 and abs(float(exon_50[0]["metric_1"]) - 0.00004) < 1e-6 and float(exon_50[0]["metric_2"]) == 0.0,
            "50 bp exon Model B=0.00004 / Model A=0.0 check failed")
    require(len(exon_115) == 1 and float(exon_115[0]["metric_1"]) > q_nb1 and float(exon_115[0]["metric_2"]) > q_nb1,
            "Median 115 bp algal exons vs NB k=1 check failed")

    ub_564 = zero_event_upper_bound(564, 0.05)
    ub_562 = zero_event_upper_bound(562, 0.05)
    ub_844 = zero_event_upper_bound(844, 0.05)
    ub_846 = zero_event_upper_bound(846, 0.05)
    ub_813 = zero_event_upper_bound(813, 0.05)
    ub_809 = zero_event_upper_bound(809, 0.05)
    require(abs(ub_564 - 0.005297) < 2e-5 and abs(ub_562 - 0.005316) < 2e-5, "Zero-event 564/562 UB math failed")
    require(abs(ub_844 - 0.003543) < 2e-5 and abs(ub_846 - 0.003535) < 2e-5
            and abs(ub_813 - 0.003678) < 2e-5 and abs(ub_809 - 0.003696) < 2e-5,
            "Zero-event 844/846/813/809 UB math failed")
    require(len(ctrl_rows) > 0, "Empty DNA switch controls table")

    return {
        "provenance_class": "derived_from_exported_records",
        "subcheck_provenance": {
            "host_bounds_and_zero_event_ub_math": "locally_recomputed",
            "dna_reversal_and_logan30_sums": "derived_from_exported_records",
        },
        "dna_std0_sm": [564, 0],
        "dna_all2562_sm": [2781, 21663],
        "logan30_strict_plus_str_sm": [str_s30, str_m30],
        "logan30_all_sm": [all_s30, all_m30],
        "borrowed_mu77_q05_pois_k2_k1_k0p5": [round(q_pois, 5), round(q_nb2, 5), round(q_nb1, 5), round(q_nb05, 5)],
        "exon75_modelB_NB_k1_P0": round(p0_75_k1, 6),
    }


# ---------------------------------------------------------------------------
# Block 6: Direct H-Query Verification (29 Frozen + Complete 32-Query Ledger)
# ---------------------------------------------------------------------------
def check_block6_direct_h_queries(root: Path) -> dict:
    queries29 = {r["query_name"]: r["sequence"] for r in load_tsv(root / "inputs/rna_h_queries_29.tsv")}
    hits = load_tsv(root / "inputs/dna_direct_h_hits.tsv")
    require(len(queries29) == 29, f"Expected 29 legacy RNA H queries, got {len(queries29)}")
    max_ident = 0.0
    n_qualifying = 0
    for h in hits:
        qname = h["query_name"]
        require(qname in queries29, f"DNA hit references unknown RNA query: {qname}")
        chk = verify_direct_h_hit(queries29[qname], h)
        require(chk["ov_len"] == int(h["ov_len"]) and chk["mis"] == int(h["mis"]), f"Direct H-hit mismatch on {qname}")
        require(abs(chk["identity"] - float(h["identity"])) < 1e-4, f"Direct H-hit identity mismatch on {qname}")
        if chk["identity"] > max_ident:
            max_ident = chk["identity"]
        if chk["ov_len"] >= 60 and chk["identity"] >= 0.95:
            n_qualifying += 1
    require(n_qualifying == 0, f"Found {n_qualifying} qualifying (>=95%, >=60 bp) legacy DNA H hits")

    # Revision 2 complete 32-query + 3 R2 ledger verification
    q32 = {r["query_name"]: r["sequence"] for r in load_tsv(root / "inputs/rev2_rna_h_queries_32.tsv")}
    led32 = load_tsv(root / "results/rev2_direct_h_32queries_ledger.tsv")
    require(len(q32) == 32 and len(led32) == 32, f"Expected 32 queries & 32 ledger rows, got {len(q32)}/{len(led32)}")
    led_by_idx = {}
    for row in led32:
        qname = row["query_name"]
        require(qname in q32, f"32-query ledger unknown query: {qname}")
        require(int(row["query_len"]) == len(q32[qname]), f"32-query length mismatch on {qname}")
        require(int(row["n_diags_ge95_ge60"]) == 0 and int(row["n_diags_ge95_span60"]) == 0,
                f"Unexpected >=95%/60bp DNA hit in 32-query ledger on {qname}")
        led_by_idx[int(row["query_idx"])] = row

    # Verify literal H6 56/62 = 90.323% (alongside 53/59 = 89.831%), Q28 62/68 = 91.176%, and 3 ERR1740118 R1/R2 controls
    h6 = led_by_idx[6]
    require(h6["best60_matches_over_len"] == "56/62" and abs(float(h6["best60_identity"]) - 56 / 62) < 1e-4,
            f"H6 56/62=90.32% check failed: {h6}")
    require(h6["full55_matches_over_len"] == "53/59" and abs(float(h6["full55_identity"]) - 53 / 59) < 1e-4,
            f"H6 full55 53/59=89.83% check failed: {h6}")
    q28 = led_by_idx[28]
    require(q28["best60_matches_over_len"] == "62/68" and abs(float(q28["best60_identity"]) - 62 / 68) < 1e-4,
            f"Q28 62/68=91.18% check failed: {q28}")
    for idx_tr in (30, 31, 32):
        tr = led_by_idx[idx_tr]
        require("ERR1740118." in tr["query_name"] and tr["best60_identity"] == "NA",
                f"ERR1740118 R1 query {idx_tr} expected NA best60: {tr}")
        require("ge95_ge60=0" in tr["companion_r2_check"], f"ERR1740118 R2 check missing ge95_ge60=0: {tr}")

    return {
        "provenance_class": "derived_from_exported_records",
        "subcheck_provenance": {
            "legacy_6_dna_hits_literal_alignment": "locally_recomputed",
            "ledger_32_queries_summary": "derived_from_exported_records",
        },
        "n_canonical_queries_verified": 32,
        "n_companion_r2_checked": 3,
        "qualifying_ge95_ge60_hits": 0,
        "h6_best60_and_full55": ["56/62 (90.32%)", "53/59 (89.83%)"],
        "q28_3p_tail_best60": "62/68 (91.18%)",
    }


# ---------------------------------------------------------------------------
# Block 7: Exact Paralog-Support DP & Full 216-Row Panel Cost Parity
# ---------------------------------------------------------------------------
def check_block7_paralog_support_dp(root: Path) -> dict:
    panels = load_json(root / "inputs/paralog_support_panels.json")
    t2 = load_json(root / "results/tier2_workflow_bounds.json")
    t2_by_id = {p["panel_id"]: p for p in t2["paralog_molecule_support_panels"]}
    require(len(panels) == 6, f"Expected 6 frozen paralog-support panels, got {len(panels)}")

    # Verify full 216-row spot-level cost parity between rev2_paralog_panel_spots.tsv and paralog_support_panels.json
    spot_rows = load_tsv(root / "inputs/rev2_paralog_panel_spots.tsv")
    require(len(spot_rows) == 216, f"Expected 216 panel spot rows, got {len(spot_rows)}")
    spots_by_key = {(r["panel_id"], r["molecule_id"]): r for r in spot_rows}
    require(len(spots_by_key) == 216, "Duplicate (panel_id, molecule_id) in rev2_paralog_panel_spots.tsv")

    total_budgets_checked = 0
    total_atoms_parity = 0
    summary = {}
    for panel in panels:
        pid = panel["panel_id"]
        require(pid in t2_by_id, f"Panel {pid} missing from tier2_workflow_bounds.json")
        require(bool(panel.get("mate_selection_rule")) and bool(panel.get("cost_normalization_rule"))
                and bool(panel.get("placement_selection_rule")) and bool(panel.get("tie_breaking_rule"))
                and bool(panel.get("overhang_penalty_stage")),
                f"Panel {pid} missing placement/tie/overhang traceability rules")
        t2_p = t2_by_id[pid]
        t_start, t_end = panel["target_interval"]
        min_contig = int(panel["min_contiguous_bases"])

        # Cross-check every molecule's atom costs against rev2_paralog_panel_spots.tsv
        for mol in panel["molecules"]:
            srow = spots_by_key.get((pid, mol["id"]))
            require(srow is not None, f"Molecule {pid}/{mol['id']} missing from rev2_paralog_panel_spots.tsv")
            parsed_norm = {}
            for kv in srow["all_norm_costs"].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    parsed_norm[k] = int(v)
            for atom in mol["atoms"]:
                src = atom["source"]
                require(src in parsed_norm and parsed_norm[src] == int(atom["cost"]),
                        f"Panel spot cost parity mismatch on {pid}/{mol['id']}/{src}: json={atom['cost']} vs tsv={parsed_norm.get(src)}")
                total_atoms_parity += 1

        dp0 = exact_paralog_support_dp(panel["molecules"], panel["target_source"], t_start, t_end, min_contig, 0)
        require(dp0["feasible"], f"Panel {pid} unexpectedly infeasible at B=0")
        require(dp0["flip_budget_to_zero"] == t2_p["flip_budget_to_zero"], f"Panel {pid} flip_budget_to_zero mismatch")
        require(dp0["flip_budget_to_ge1"] == t2_p["flip_budget_to_ge1"], f"Panel {pid} flip_budget_to_ge1 mismatch")

        for sw in t2_p["sweep"]:
            B = int(sw["budget"])
            dpB = exact_paralog_support_dp(panel["molecules"], panel["target_source"], t_start, t_end, min_contig, B)
            require(dpB["feasible"], f"Panel {pid} B={B} infeasible in DP")
            require(dpB["min_molecules"] == int(sw["min_molecules"]) and dpB["max_molecules"] == int(sw["max_molecules"]),
                    f"Panel {pid} B={B} interval mismatch")
            total_budgets_checked += 1

        summary[pid] = {
            "B0": [dp0["min_molecules"], dp0["max_molecules"]],
            "flip_to_zero": dp0["flip_budget_to_zero"],
            "flip_to_ge1": dp0["flip_budget_to_ge1"],
        }

    # Explicit PsbO 128543156 R1 placement-rule test (both supplied two-stage and exhaustive ungapped)
    r128 = spots_by_key[("panel1_psbo_CC40R_00012_Q_stage1", "ERR1711937.128543156")]
    require(r128["mate_evaluated"] == "R1" and int(r128["target_norm_cost"]) == 64,
            f"Expected PsbO 128543156 panel1 R1 target_norm_cost=64, got {r128}")
    comps_map = {r["contig_id"]: r["full_oriented_seq"] for r in load_tsv(root / "inputs/decisive_competitors.tsv")}
    q205814_full = comps_map["ERR1711937_205814"]
    r128_seq = r128["eval_seq"]
    n128, m205 = len(r128_seq), len(q205814_full)
    min_ov128 = min(n128, m205, 30)
    best_sup128 = None
    best_exh128 = None
    for st, rseq in (("+", r128_seq), ("-", revcomp(r128_seq))):
        for off in range(min_ov128 - n128, m205 - min_ov128 + 1):
            q0 = 0 if off >= 0 else -off
            t0 = off if off >= 0 else 0
            ov = min(n128 - q0, m205 - t0)
            mis = sum(1 for a, b in zip(rseq[q0:q0 + ov], q205814_full[t0:t0 + ov]) if a != b)
            oh = n128 - ov
            cand_s = (ov - 2 * mis, -mis, ov, st, t0, t0 + ov, mis, oh)
            if best_sup128 is None or cand_s[:3] > best_sup128[:3]:
                best_sup128 = cand_s
            cand_e = (mis + oh, oh, mis, st, t0, t0 + ov)
            if best_exh128 is None or cand_e < best_exh128:
                best_exh128 = cand_e
    sup_eff = best_sup128[6] + best_sup128[7]
    exh_eff = best_exh128[0]
    require((best_sup128[3], best_sup128[4], best_sup128[5], best_sup128[6], best_sup128[7], sup_eff)
            == ("-", 0, 31, 18, 70, 88) and sup_eff - 24 == 64,
            f"128543156 R1 supplied two-stage placement failed: {best_sup128}")
    require((best_exh128[3], best_exh128[4], best_exh128[5], best_exh128[2], best_exh128[1], exh_eff)
            == ("-", 197, 298, 57, 0, 57) and exh_eff - 24 == 33,
            f"128543156 R1 exhaustive ungapped placement failed: {best_exh128}")

    sens = load_json(root / "results/rev3_panel_placement_and_counterfactual_sensitivity.json")
    ex128 = sens["spot_128543156_r1_placement_example"]
    require(ex128["supplied_two_stage"]["eff_mis"] == sup_eff
            and ex128["supplied_two_stage"]["normalized_cost"] == 64
            and ex128["exhaustive_ungapped_alternative"]["eff_mis"] == exh_eff
            and ex128["exhaustive_ungapped_alternative"]["normalized_cost"] == 33
            and ex128["exhaustive_ungapped_alternative"]["t0"] == 197
            and ex128["exhaustive_ungapped_alternative"]["t1"] == 298,
            f"Sensitivity JSON 128543156 R1 placement mismatch: {ex128}")
    psbo_s = sens["panels_placement_sensitivity"]["panel1_psbo_CC40R_00012_Q_stage1"]
    tr_s = sens["panels_placement_sensitivity"]["panel2_truseq_ERR1740118_Q_support"]
    require(psbo_s["n_supplied_two_stage_exact_match"] == 324 and psbo_s["n_lower_under_exhaustive_ungapped"] == 83
            and psbo_s["B0_supplied"] == [13, 13] and psbo_s["B0_exhaustive_ungapped"] == [13, 13]
            and psbo_s["B_flip_zero_supplied"] == 230 and psbo_s["B_flip_zero_exhaustive_ungapped"] == 230
            and len(psbo_s["sweep_differences"]) == 2
            and psbo_s["sweep_differences"][0] == {"budget": 229, "supplied": [1, 25], "exhaustive_ungapped": [1, 26]}
            and psbo_s["sweep_differences"][1] == {"budget": 230, "supplied": [0, 25], "exhaustive_ungapped": [0, 26]},
            f"PsbO placement sensitivity mismatch: {psbo_s}")
    require(tr_s["n_supplied_two_stage_exact_match"] == 272 and tr_s["n_lower_under_exhaustive_ungapped"] == 56
            and tr_s["B0_supplied"] == [20, 23] and tr_s["B0_exhaustive_ungapped"] == [20, 23]
            and tr_s["B_flip_zero_supplied"] == 322 and tr_s["B_flip_zero_exhaustive_ungapped"] == 322
            and tr_s["sweep_differences"] == [],
            f"TruSeq placement sensitivity mismatch: {tr_s}")

    # Recompute 5-level Panel 3b same-library counterfactual directly from paralog_support_panels.json
    p3b = next(p for p in panels if p["panel_id"] == "panel3b_paralog_collapse_CC40R_00324_with_sib")
    cf_rules_exp = [
        ("all_exported_competitors", (), [0, 0]),
        ("omit_only_ERR1712224_4209724", ("SIB_ERR1712224_4209724",), [3, 3]),
        ("omit_same_library_ERR1712224_and_repeat_ERR1712124", ("SIB_ERR1712224_", "SIB_ERR1712124_"), [6, 9]),
        ("omit_same_library_and_SIB_FOCAL", ("SIB_ERR1712224_", "SIB_ERR1712124_", "SIB_FOCAL_"), [6, 9]),
        ("omit_all_siblings", ("SIB_",), [13, 23]),
    ]
    cf_json_by_id = {r["rule_id"]: r for r in sens["panel3b_same_library_counterfactual_B0"]["rules"]}
    t3b_s, t3b_e = p3b["target_interval"]
    for rid, pfxs, exp_b0 in cf_rules_exp:
        mod_mols = []
        strict_adv = {}
        for mol in p3b["molecules"]:
            filt_atoms = [a for a in mol["atoms"] if not (pfxs and a["source"].startswith(pfxs))]
            mn = min(int(a["cost"]) for a in filt_atoms)
            renorm = [dict(a, cost=int(a["cost"]) - mn) for a in filt_atoms]
            mod_mols.append(dict(mol, atoms=renorm))
            t_cost = next(a["cost"] for a in renorm if a["source"] == p3b["target_source"])
            other_min = min(a["cost"] for a in renorm if a["source"] != p3b["target_source"])
            if other_min - t_cost > 0:
                strict_adv[mol["id"]] = other_min - t_cost
        dp_cf = exact_paralog_support_dp(mod_mols, p3b["target_source"], t3b_s, t3b_e, int(p3b["min_contiguous_bases"]), 0)
        got_b0 = [dp_cf["min_molecules"], dp_cf["max_molecules"]]
        require(got_b0 == exp_b0 and cf_json_by_id[rid]["B0_switch_support"] == exp_b0,
                f"Panel 3b counterfactual {rid} mismatch: dp={got_b0}, json={cf_json_by_id[rid]['B0_switch_support']}, exp={exp_b0}")
        require(cf_json_by_id[rid]["strictly_favored_spots_and_advantages"] == strict_adv,
                f"Panel 3b counterfactual {rid} strictly favored spot map mismatch")

    require(summary["panel1_psbo_CC40R_00012_Q_stage1"]["B0"] == [13, 13] and summary["panel1_psbo_CC40R_00012_Q_stage1"]["flip_to_zero"] == 230,
            "Panel 1 PsbO Q support invariant failed")
    require(summary["panel2_truseq_ERR1740118_Q_support"]["B0"] == [20, 23] and summary["panel2_truseq_ERR1740118_Q_support"]["flip_to_zero"] == 322,
            "Panel 2 TruSeq Q support invariant failed")
    require(summary["panel3a_paralog_collapse_CC40R_00324_no_sib"]["B0"] == [13, 23], "Panel 3a no-sib MS bound failed")
    require(summary["panel3b_paralog_collapse_CC40R_00324_with_sib"]["B0"] == [0, 0], "Panel 3b with-sib collapse failed")
    require(summary["panel4a_focal_dna_STD0_target_M"]["B0"] == [0, 0] and summary["panel4a_focal_dna_STD0_target_M"]["flip_to_ge1"] == 30,
            "Panel 4a DNA M invariant failed")
    require(summary["panel4b_focal_dna_STD0_target_Q"]["B0"] == [0, 0] and summary["panel4b_focal_dna_STD0_target_Q"]["flip_to_ge1"] == 26,
            "Panel 4b DNA Q invariant failed")

    return {
        "provenance_class": "locally_recomputed",
        "panels_verified": len(panels),
        "panel_spot_rows_parity": 216,
        "atom_costs_exact_parity": total_atoms_parity,
        "total_budget_points_matched": total_budgets_checked,
        "spot_128543156_r1_supplied_vs_exhaustive": [[88, 64], [57, 33]],
        "panel3b_same_library_counterfactual_B0": [[0, 0], [3, 3], [6, 9], [6, 9], [13, 23]],
        "panel_bounds": summary,
    }


# ---------------------------------------------------------------------------
# Block 8: 5' Completeness, Station 110, Manifests, Citations & Reconciled Tier 2
# ---------------------------------------------------------------------------
def check_block8_exported_records_and_citations(root: Path) -> dict:
    fp_rows = load_tsv(root / "results/phase1c_five_prime_completeness.tsv")
    fp_sum = load_json(root / "results/phase1c_five_prime_summary.json")
    host_ref = load_json(root / "results/rev2_host_and_stn110_refinements.json")

    n_tot = len(fp_rows)
    n_comp = sum(int(r["complete_5p_utr_plus_met"]) for r in fp_rows)
    n_sl_m = sum(int(r["m_has_dino_sl10"]) for r in fp_rows)
    n_sl_s = sum(int(r["s_has_dino_sl10"]) for r in fp_rows)
    require(n_tot == fp_sum["total_strict_focal_pairs"] == 201, f"5' completeness count mismatch: {n_tot}")
    require(n_comp == fp_sum["total_complete_5p_utr_plus_met"] == 11, f"5' complete count mismatch: {n_comp}")
    require(n_sl_m == 0 and n_sl_s == 0, f"Unexpected dino SL hits: M={n_sl_m}, S={n_sl_s}")
    fp_bd = host_ref["five_prime_completeness_refinements"]["breakdown_of_201_m_contigs"]
    require(fp_bd["both_inframe_upstop_and_met_complete"] == 11
            and fp_bd["inframe_met_only_no_upstop"] == 38
            and fp_bd["inframe_upstop_only_no_met"] == 20
            and fp_bd["neither_upstop_nor_met"] == 132
            and (11 + 38 + 20 + 132) == 201, "5' 11/38/20/132 breakdown mismatch")

    # Station 110 split (R_TO_C + TRONLY = combined)
    st110 = load_json(root / "results/phase1c_station110_depth_swap.json")
    st_ref = host_ref["station_110_refinements"]["depths"]
    require(st110["depth_5m"]["dna_std0_m_reads"] == 0 and st110["depth_50m"]["dna_std0_m_reads"] == 0, "Station 110 DNA STD0 M != 0")
    require(st110["reciprocal_overlap"]["logan_rna_strict_loci_shared"] == 468, "Station 110 RNA overlap mismatch")
    for dk, exp_rc, exp_tr, exp_comb in [
        ("depth_5m", [59, 10], [33, 19], [92, 29]),
        ("depth_50m", [81, 15], [67, 34], [148, 49]),
    ]:
        rc_v = st_ref[dk]["strict_R_TO_C_Q30_gain5_adfree"]["raw_MS_SM"]
        tr_v = st_ref[dk]["strict_TRANSITION_ONLY_Q30_gain5_adfree"]["raw_MS_SM"]
        cb_v = st_ref[dk]["combined_RC_plus_TRONLY_matching_station110_json"]["raw_MS_SM"]
        require(rc_v == exp_rc and tr_v == exp_tr and cb_v == exp_comb
                and [rc_v[0] + tr_v[0], rc_v[1] + tr_v[1]] == cb_v, f"Station 110 {dk} R_TO_C/TRONLY split mismatch")

    rna_man = load_tsv(root / "results/phase1b_rna_stream_manifest.tsv")
    dna_man = load_tsv(root / "results/phase1b_dna_stream_manifest.tsv")
    rna_spots = sum(int(r["scanned_spots"]) for r in rna_man)
    dna_spots = sum(int(r["streamed_spots"]) for r in dna_man)
    require(len(rna_man) == 9 and rna_spots == 1050011372, f"RNA manifest total spots mismatch: {rna_spots}")
    require(len(dna_man) == 8 and dna_spots == 908516852, f"DNA manifest total spots mismatch: {dna_spots}")

    cits = load_json(root / "results/citations_verified.json")
    require(cits["n_citations"] == 12 and cits["n_verified"] == 12, "Citations verified mismatch")

    # Reconciled Tier 2 verification (4 completed workflows, 124 primary + 2 exploratory, 85 summary rows, observed-Q PsbO)
    t2 = load_json(root / "results/tier2_workflow_bounds.json")
    t2_tsv = load_tsv(root / "results/tier2_workflow_summary.tsv")
    comps = {r["contig_id"]: r["full_oriented_seq"] for r in load_tsv(root / "inputs/decisive_competitors.tsv")}
    sc = t2["summary_counts"]
    require(len(t2["workflows_audited"]) == 4 and "sequence.mapping-candidates.v1" not in t2["workflows_audited"],
            "Expected exactly 4 completed workflows in workflows_audited")
    require(t2["incomplete_workflows_omitted_from_completed_roster"] == ["sequence.mapping-candidates.v1"],
            "Expected sequence.mapping-candidates.v1 in incomplete roster")
    require(sc["completed_verified_calls"] == 124 and sc["exploratory_verified_calls"] == 2
            and sc["completed_verified_total_incl_exploratory"] == 126
            and sc["incomplete_local_requests_omitted_from_completed_roster"] == 25,
            f"Tier 2 reconciled call counts mismatch: {sc}")
    require(len(t2["fastq_qc_runs"]) == 5 and len(t2["certified-compare:decisive_pairs"]) == 54, "Tier 2 QC/compare count mismatch")
    require(len(t2["mapping_candidates_exact_affine"]) == 25
            and all(entry.get("workflow_run_completed") is False for entry in t2["mapping_candidates_exact_affine"]),
            "Expected 25 mapping-candidates entries with workflow_run_completed=False")

    # Recompute TruSeq Q affine score range directly from mapping_candidates_exact_affine
    q_map = next(m for m in t2["mapping_candidates_exact_affine"] if m["job"] == "truseq_CC40R_00109_Q_575504")
    q_scores = [int(r["best_overall_score"]) for r in q_map["reads"]]
    require(min(q_scores) == 182 and max(q_scores) == 202, f"TruSeq Q affine range mismatch: {q_scores}")
    tr_rec = t2["truseq_q_exact_affine_scores_vs_ERR1739847_575504"]
    require(tr_rec["verified_min_score"] == 182 and tr_rec["verified_max_score"] == 202, "TruSeq Q affine metadata mismatch")

    # Verify anchored calls: 9 prior (128543156 R1 labeled Q_synth) + 2 observed-Q_205814 calls (accept=0, reject=8)
    # plus exact obs_Q_sub = full_oriented_ERR1711937_205814[78:346] literal crosswalk (reject [0:268] conflation!)
    require(len(t2["adjudicate_locus_pileup"]) == 9 and len(t2["adjudicate_locus_anchored"]) == 11,
            f"Expected 9 pileup + 11 anchored adjudicate-locus rows, got {len(t2['adjudicate_locus_pileup'])}+{len(t2['adjudicate_locus_anchored'])}")
    q205814 = comps["ERR1711937_205814"]
    q2689633 = comps["ERR1711937_2689633"]
    obs_q_sub = q205814[78:346]
    rna_dec_map = {f"{r['run']}.{r['spot_id']}": r for r in load_tsv(root / "inputs/decisive_rna_reads.tsv")}
    p1_spots = {r["molecule_id"]: r for r in load_tsv(root / "inputs/rev2_paralog_panel_spots.tsv")
                if r["panel_id"] == "panel1_psbo_CC40R_00012_Q_stage1"}
    r2_128_seq = rna_dec_map["ERR1711937.128543156"]["r2_seq"]
    r1_934_seq = p1_spots["ERR1711937.93436091"]["eval_seq"]
    require(len(q205814) == 346 and len(obs_q_sub) == 268, "ERR1711937_205814 length check failed")
    require(q205814[222:323] == r2_128_seq and obs_q_sub[144:245] == r2_128_seq,
            "128543156 R2 exact full[222:323] / obs_Q_sub[144:245] crosswalk failed")
    require(q205814[90:191] == r1_934_seq and obs_q_sub[12:113] == r1_934_seq,
            "93436091 R1 exact full[90:191] / obs_Q_sub[12:113] crosswalk failed")

    obs_q_checked = 0
    synth_q_checked = 0
    expected_full_coords = {
        "rev2_psbo_obsQ205814_ERR1711937_128543156_R2": ([144, 245], [222, 323]),
        "rev2_psbo_obsQ205814_ERR1711937_93436091_R1": ([12, 113], [90, 191]),
    }
    for anc in t2["adjudicate_locus_anchored"]:
        if anc["case_id"] == "psbo_Q_ERR1711937_128543156_R1" and anc["tested_allele"] == "Q_allele":
            require("SYNTHETIC_Q_REF" in anc.get("reference_provenance_label", ""), "Prior 128543156 R1 must be labeled SYNTHETIC_Q_REF")
            aseq = anc["allele_seq"]
            require(aseq not in q205814 and revcomp(aseq) not in q205814 and aseq not in q2689633 and revcomp(aseq) not in q2689633,
                    "Prior 128543156 R1 17-mer unexpectedly found in observed PsbO Q contigs")
            synth_q_checked += 1
        elif anc["case_id"] in expected_full_coords:
            exp_loc, exp_full = expected_full_coords[anc["case_id"]]
            require(anc["accept_cost"] == 0 and anc["reject_cost"] == 8 and anc["workflow_verified"] is True,
                    f"Observed-Q_205814 anchored call cost/status mismatch: {anc}")
            require(anc["allele_seq"] in obs_q_sub and anc["allele_seq"] in q205814,
                    f"Observed-Q_205814 anchor sequence absent from ERR1711937_205814: {anc['case_id']}")
            require(anc.get("obs_q_sub_offset_in_full_oriented") == [78, 346]
                    and anc.get("observed_q_sub_coords") == exp_loc
                    and anc.get("observed_q_full_oriented_coords") == exp_full,
                    f"Observed-Q_205814 full-contig coordinate crosswalk mismatch on {anc['case_id']}: {anc}")
            require("[0:268]" not in anc.get("reference_provenance_label", "")
                    and "[78:346]" in anc.get("reference_provenance_label", ""),
                    f"Conflated [0:268] or missing [78:346] in reference_provenance_label on {anc['case_id']}")
            obs_q_checked += 1
    require(synth_q_checked == 1 and obs_q_checked == 2, f"Expected 1 Q_synth + 2 obs-Q_205814 anchored checks, got {synth_q_checked}/{obs_q_checked}")

    # Verify exact 85 summary rows = 5 + 54 + 6 + 20, zero mapping-candidates rows, zero [0:268] conflation
    wf_counts = Counter(r["workflow_id"] for r in t2_tsv)
    require(len(t2_tsv) == 85 and wf_counts == {
        "sequence.fastq-qc.v2": 5,
        "sequence.certified-compare.v1": 54,
        "sequence.paralog-molecule-support.v1": 6,
        "sequence.adjudicate-locus.v1": 20,
    }, f"tier2_workflow_summary.tsv row breakdown mismatch: {dict(wf_counts)}")
    for row in t2_tsv:
        if row["case_id"].startswith("anchored_psbo_obsQ205814_"):
            require("[0:268]" not in row["scope"] and "[78:346]" in row["scope"],
                    f"tier2_workflow_summary.tsv obs_Q_sub offset mismatch: {row}")

    return {
        "provenance_class": "derived_from_exported_records",
        "subcheck_provenance": {
            "obs_Q_sub_literal_crosswalk_78_346": "locally_recomputed",
            "manifests_citations_tier2_summaries": "derived_from_exported_records",
        },
        "rna_runs_and_spots_upstream": [len(rna_man), rna_spots],
        "dna_runs_and_spots_upstream": [len(dna_man), dna_spots],
        "five_prime_split_11_38_20_132": [11, 38, 20, 132],
        "citations_verified": [cits["n_verified"], cits["n_citations"]],
        "tier2_completed_primary_and_exploratory": [124, 2],
        "tier2_summary_rows": 85,
        "truseq_q_affine_range": [182, 202],
        "psbo_obsQ205814_anchored_verified": obs_q_checked,
        "obs_Q_sub_crosswalk": "full_oriented_ERR1711937_205814[78:346]",
    }


# ---------------------------------------------------------------------------
# Block 9: Rev2 Switch Ledger (1,276->630), Grid, All-24 Hsp90, Holdout, Flowcell & Clean G
# ---------------------------------------------------------------------------
def check_block9_rev2_rna_audits(root: Path) -> dict:
    # 9a. Exact 1,276 -> 630 transition accounting from inputs/rev2_strict_rc_gain5_event_ledger.tsv
    sw_led = regenerate_switch_ledger(root)
    require(sw_led["total_pair_only_gain5"] == 1276 and sw_led["pair_only_MS_SM"] == [678, 598],
            f"Switch ledger total/pair_dir mismatch: {sw_led}")
    require(sw_led["arith_identity_errors"] == 0, f"Switch ledger arithmetic errors: {sw_led['arith_identity_errors']}")
    oc = sw_led["outcomes"]
    require(oc.get("RETAINED_MS_GAIN_GE5") == 479 and oc.get("RETAINED_SM_GAIN_GE5") == 151, f"Retained MS/SM mismatch: {oc}")
    require(oc.get("EXPLAINED_BY_Q_GAIN_LE0") == 26 and oc.get("EXPLAINED_BY_SIB_GAIN_LE0") == 262, f"Explained Q/SIB mismatch: {oc}")
    tc = sw_led["gain_le0_288_tie_conventions"]
    require(tc["best_cost_partition"] == {"q_strictly_cheaper": 14, "q_sib_tied": 12, "sib_strictly_cheaper": 262},
            f"288 best-cost tie partition mismatch: {tc}")
    require(tc["independent_availability_le_sw_cost"] == {"q_only": 14, "both_q_and_sib": 38, "sib_only": 236},
            f"288 independent availability partition mismatch: {tc}")
    require(sw_led["shrunk_total"] == 358 and sw_led["shrunk_by_gain_comp"] == {"1": 126, "2": 97, "3": 70, "4": 65},
            f"Shrunk 358 breakdown mismatch: {sw_led['shrunk_by_gain_comp']}")
    require(sw_led["retained_all_9runs"] == {"raw": [479, 151], "dup_fams": [433, 141], "lib_gene_bnd": [298, 86]},
            f"Retained all 9 runs units mismatch: {sw_led['retained_all_9runs']}")
    require(sw_led["retained_fig4_3runs"] == {"raw": [219, 47], "dup_fams": [196, 45], "lib_gene_bnd": [136, 30]},
            f"Retained Fig-4 3 runs mismatch: {sw_led['retained_fig4_3runs']}")
    require(sw_led["retained_ex_lhc_ii"] == {"raw": [84, 51], "dup_fams": [82, 46], "lib_gene_bnd": [63, 23]},
            f"Retained ex-LHC_II mismatch: {sw_led['retained_ex_lhc_ii']}")

    # 9b. Unified directionality grid parity (targets & negative controls in identical units)
    grid = {(r["screen"], r["gain_min"], r["subset"]): r for r in load_tsv(root / "results/rev2_switch_directionality_grid.tsv")}
    expected_grid = [
        ("Q30_5V", "1", "STRICT_R_TO_C_ALL_9RUNS_INCL_HSP90", 2954, 4548, 2083, 1921, 1188, 997),
        ("Q30_5V", "3", "STRICT_R_TO_C_ALL_9RUNS_INCL_HSP90", 885, 1355, 773, 464, 509, 271),
        ("Q30_5V", "5", "STRICT_R_TO_C_ALL_9RUNS_INCL_HSP90", 479, 151, 433, 141, 298, 86),
        ("Q20_3V", "3", "STRICT_R_TO_C_ALL_9RUNS_INCL_HSP90", 1137, 1950, 979, 653, 619, 392),
        ("Q20_3V", "5", "STRICT_R_TO_C_ALL_9RUNS_INCL_HSP90", 465, 154, 425, 138, 289, 79),
        ("Q30_5V", "5", "F_CTRL_SYN_GC_MIMIC", 1991, 1244, 556, 891, 185, 249),
        ("Q30_5V", "5", "G_CTRL_FAILED_EXT", 4139, 4498, 786, 778, 177, 170),
    ]
    for scr, gmn, sub, r_ms, r_sm, f_ms, f_sm, b_ms, b_sm in expected_grid:
        gr = grid[(scr, gmn, sub)]
        got = (int(gr["comp_ms_raw"]), int(gr["comp_sm_raw"]), int(gr["ms_dup_fams"]), int(gr["sm_dup_fams"]),
               int(gr["ms_lib_gene_bnd"]), int(gr["sm_lib_gene_bnd"]))
        require(got == (r_ms, r_sm, f_ms, f_sm, b_ms, b_sm), f"Directionality grid mismatch for {scr}/{gmn}/{sub}: {got}")

    # 9c. All 24/24 Hsp90 CC40R_00267 SM reads re-translated directly (Table 1 & Table 6)
    hsp = regenerate_hsp90_all24(root)
    require(hsp["n_reads"] == 24 and hsp["all_5p_S_to_3p_M"] and hsp["translation_mismatches"] == 0,
            f"Hsp90 all-24 metadata/translation mismatch: {hsp}")
    require(hsp["zero_stop_tab1_span"] == 24
            and hsp["zero_stop_tab1_best_of_six_both_mates"] == 23
            and hsp["zero_stop_tab6_both_mates"] == 24,
            f"Hsp90 zero-stop count mismatch: {hsp}")
    require(hsp["kkkk_at_121_133"] == 23 and hsp["kkrkk_at_118_133"] == 1, f"Hsp90 KKKK/KKRKK mismatch: {hsp}")

    # 9d. Strictly adapter-free microhomology audit
    mh = {(r["screen"], r["gain_min"], r["adapter_stratum"], r["direction"]): r
          for r in load_tsv(root / "results/rev2_microhomology_audit.tsv")}
    mh_ms = mh[("Q30_5V", "5", "ADAPTER_FREE", "SWITCH_MS")]
    mh_sm = mh[("Q30_5V", "5", "ADAPTER_FREE", "SWITCH_SM")]
    mh_ad = mh[("Q30_5V", "5", "ADAPTER_FLAGGED", "SWITCH_MS")]
    require(int(mh_ms["n_reads"]) == 479 and int(mh_ad["n_reads"]) == 142 and int(mh_sm["n_reads"]) == 151, "Microhomology n mismatch")
    require(abs(float(mh_ms["mean_microhom_bp"]) - 1.9165) < 1e-4 and abs(float(mh_ms["bg_random_cut_mh_bp"]) - 1.8660) < 1e-4,
            "Adapter-free MS microhomology mismatch")
    require(abs(float(mh_sm["mean_microhom_bp"]) - 2.3974) < 1e-4 and abs(float(mh_sm["bg_random_cut_mh_bp"]) - 1.8789) < 1e-4,
            "Adapter-free SM microhomology mismatch")

    # 9e. CC40R_00324 whole-library holdout summary
    ho = load_tsv(root / "results/rev2_cc40r_00324_holdout_summary.tsv")
    indep_logan = [r for r in ho if r["holdout_role"] == "HOLDOUT_INDEP_RNA" and r["tier"] == "LOGAN_S3_FULL_ASSEMBLY"]
    indep_raw = [r for r in ho if r["holdout_role"] == "HOLDOUT_INDEP_RNA" and r["tier"] == "RAW_RNA_CAPTURED"]
    dna_ho = [r for r in ho if r["holdout_role"].startswith("HOLDOUT_DNA_")]
    rep_ctrl = [r for r in ho if r["holdout_role"] == "HELD_IN_SAME_LIBRARY_REPEAT" and r["tier"] == "LOGAN_S3_FULL_ASSEMBLY"]
    require(len(indep_logan) == 7 and sum(int(r["items_scanned"]) for r in indep_logan) == 33451636
            and sum(int(r["junc_ge95"]) for r in indep_logan) == 0, "CC40R_00324 independent RNA Logan holdout mismatch")
    require(len(indep_raw) == 7 and sum(int(r["junc_ge95"]) for r in indep_raw) == 0, "CC40R_00324 independent raw RNA holdout mismatch")
    require(sum(int(r["junc_ge95"]) for r in dna_ho) == 0, "CC40R_00324 DNA holdout mismatch")
    require(len(rep_ctrl) == 1 and int(rep_ctrl[0]["junc_exact_ge80bp"]) == 1, "CC40R_00324 positive repeat control mismatch")

    # 9f. Flowcell inventory & 6-library / LOO rates
    fc = {r["run_accession"]: r for r in load_tsv(root / "results/rev2_rna_flowcell_lane_inventory.tsv")}
    require(fc["ERR1719161"]["flowcell_from_headers"] == fc["ERR1739848"]["flowcell_from_headers"] == "D2C5KACXX"
            and fc["ERR1719161"]["lane_from_headers"] == "3" and fc["ERR1739848"]["lane_from_headers"] == "7"
            and fc["ERR1719161"]["shared_flowcell_in_46run_manifest"] == "ERR1739848",
            "H7:D2C5KACXX shared flowcell correction check failed")
    require(fc["ERR1740118"]["flowcell_from_headers"] == "C2FHFACXX"
            and fc["ERR1740118"]["shared_flowcell_in_46run_manifest"] == "NONE",
            "ERR1740118 unshared flowcell check failed")
    lib_rows = load_tsv(root / "results/rev2_rna_library_and_loo_rates.tsv")
    libs6 = [r for r in lib_rows if r["section"] == "PER_LIBRARY_6_DISTINCT"]
    loo6 = [r for r in lib_rows if r["section"] == "LEAVE_ONE_LIBRARY_OUT"]
    require(len(libs6) == 6 and len(loo6) == 6 and all(int(r["rc_ms_raw"]) > int(r["rc_sm_raw"]) for r in loo6),
            "6-library / LOO check failed")

    # 9g. Clean Q30/5v g>=5 adapter-free G-rate cohort (single reconciled 5,059-call series + 23-row diff ledger)
    gc_rows = load_tsv(root / "results/rev2_g_rate_clean_cohort.tsv")
    gc = {(r["cohort"], r["chemistry"], r["bucket"]): r for r in gc_rows}
    for cohort, chem, bkt, exp_g, exp_tot, exp_pct in [
        ("Q30_5V_G5_ADFREE_STRICT_RC", "ALL_9RUNS", "MS_TRANS", 210, 993, 21.15),
        ("Q30_5V_G5_ADFREE_STRICT_RC", "ALL_9RUNS", "MS_FLANK", 434, 3022, 14.36),
        ("Q30_5V_G5_ADFREE_STRICT_RC", "ALL_9RUNS", "SM_TRANS", 18, 215, 8.37),
        ("Q30_5V_G5_ADFREE_STRICT_RC", "ALL_9RUNS", "SM_FLANK", 108, 829, 13.03),
        ("Q30_5V_G5_ADFREE_STRICT_RC", "TRUSEQ", "MS_TRANS", 6, 25, 24.00),
        ("Q30_5V_G5_ADFREE_STRICT_RC", "TRUSEQ", "MS_FLANK", 3, 75, 4.00),
        ("Q30_5V_G5_ADFREE_STRICT_RC", "TRUSEQ", "SM_TRANS", 0, 21, 0.00),
        ("Q30_5V_G5_ADFREE_STRICT_RC", "TRUSEQ", "SM_FLANK", 1, 76, 1.32),
        ("Q30_5V_G5_ADFREE_F_CTRL_SYN_GC_MIMIC", "ALL_9RUNS", "MS_TRANS", 194, 3611, 5.37),
        ("Q30_5V_G5_ADFREE_F_CTRL_SYN_GC_MIMIC", "ALL_9RUNS", "MS_FLANK", 589, 12368, 4.76),
        ("Q30_5V_G5_ADFREE_G_CTRL_FAILED_EXT", "ALL_9RUNS", "MS_TRANS", 857, 5356, 16.00),
        ("Q30_5V_G5_ADFREE_G_CTRL_FAILED_EXT", "ALL_9RUNS", "MS_FLANK", 2541, 12831, 19.80),
        ("LEGACY_Q30_5V_G1_ALL_STRICT", "TRUSEQ", "SM_FLANK", 796, 6088, 13.07),
    ]:
        row = gc[(cohort, chem, bkt)]
        require(int(row["G"]) == exp_g and int(row["total_acgt"]) == exp_tot and abs(float(row["g_pct"]) - exp_pct) < 0.02,
                f"Clean G cohort mismatch for {cohort}/{chem}/{bkt}: {row}")

    # Enforce 100% numeric-vs-audit_note parity on every Q30_5V_G5_ADFREE_STRICT_RC row (no dual-series drift!)
    strict_g_rows = [r for r in gc_rows if r["cohort"] == "Q30_5V_G5_ADFREE_STRICT_RC"]
    require(len(strict_g_rows) == 30, f"Expected 30 Q30_5V_G5_ADFREE_STRICT_RC rows, got {len(strict_g_rows)}")
    for r in strict_g_rows:
        exp_note = f"reconciled_merged_once(A={r['A']},C={r['C']},G={r['G']},T={r['T']},tot={r['total_acgt']})"
        require(r["audit_note"] == exp_note,
                f"G-rate table dual-series conflict on {r['chemistry']}/{r['bucket']}: note={r['audit_note']!r} != {exp_note!r}")
    require(gc[("Q30_5V_G5_ADFREE_STRICT_RC", "ALL_9RUNS", "MS_TRANS")]["mean_q_g"] == "37.97",
            "Expected reconciled mean_q_g=37.97 on ALL_9RUNS MS_TRANS")
    f_ctrl_diff_pp = 100.0 * (194 / 3611 - 589 / 12368)
    g_ctrl_diff_pp = 100.0 * (857 / 5356 - 2541 / 12831)
    require(abs(f_ctrl_diff_pp - 0.61) < 0.01 and abs(g_ctrl_diff_pp - (-3.80)) < 0.01,
            f"Control MS transition minus flank pp mismatch: F={f_ctrl_diff_pp:.4f}, G={g_ctrl_diff_pp:.4f}")

    # Verify 23-fragment difference ledger accounting for exact 75-call prior helper discrepancy
    g_rec = load_tsv(root / "results/rev3_g_rate_replay_reconciliation.tsv")
    require(len(g_rec) == 23 and all(r["reconciled_exact"] == "1" for r in g_rec),
            f"Expected 23 reconciled G-rate diff ledger rows, got {len(g_rec)}")
    rec_deltas = tuple(sum(int(r[k]) for r in g_rec) for k in ("delta_A", "delta_C", "delta_G", "delta_T", "delta_tot"))
    require(rec_deltas == (32, 21, 19, 3, 75), f"G-rate diff ledger delta sum mismatch: {rec_deltas}")

    return {
        "provenance_class": "derived_from_exported_records",
        "subcheck_provenance": {
            "switch_ledger_1276_and_hsp90_all24_translations": "locally_recomputed",
            "grid_microhomology_holdout_flowcell_clean_g_reconciliation": "derived_from_exported_records",
        },
        "switch_ledger_1276_to_630_verified": True,
        "hsp90_all24_span_tab1best6_tab6best6": [24, 23, 24],
        "cc40r_00324_indep_logan_contigs_and_hits": [33451636, 0],
        "shared_flowcell_D2C5KACXX_corrected": True,
        "clean_g_all_ms_trans_pct_and_reconciled_rows": [21.15, 23],
        "control_ms_trans_minus_flank_pp": [round(f_ctrl_diff_pp, 2), round(g_ctrl_diff_pp, 2)],
        "clean_g_truseq_sm_flank": "1/76 (1.32%)",
    }


# ---------------------------------------------------------------------------
# Block 10: Rev2 Disjoint DNA D01..D10, Switch Eligibility & 17 Logan Leads
# ---------------------------------------------------------------------------
def check_block10_rev2_dna_audits(root: Path) -> dict:
    dna_reg = regenerate_dna_disjoint_and_eligibility(root)
    dis_rows = load_tsv(root / "results/rev2_dna_disjoint_decomposition.tsv")
    dis_by_key = {(r["scope"], r["stratum"]): r for r in dis_rows}

    sc_all = dna_reg["disjoint_scopes"]["ALL_8_DNA_RUNS"]
    sc_sh = dna_reg["disjoint_scopes"]["SHARED_BIOSAMPLE_6_WGS_RUNS"]
    require(sc_all["sum_spots"] == 30623 and sc_all["sum_S"] == 2781 and sc_all["sum_M"] == 21663,
            f"ALL_8 disjoint sum mismatch: {sc_all}")
    require(sc_all["std0_S_M"] == [564, 0] and sc_all["strict_plus_str_R_TO_C_S_M"] == [766, 0],
            f"ALL_8 STD0/R_TO_C disjoint derivation mismatch: {sc_all}")
    require(sc_all["union_gc_or_failed_M"] == 20501 and abs(sc_all["union_gc_or_failed_M_pct"] - 94.6360) < 1e-3,
            f"ALL_8 union M mismatch: {sc_all}")
    require(sc_sh["sum_spots"] == 28019 and sc_sh["sum_S"] == 2438 and sc_sh["sum_M"] == 20625,
            f"SHARED_6_WGS disjoint sum mismatch: {sc_sh}")
    require(sc_sh["std0_S_M"] == [562, 0] and sc_sh["strict_plus_str_R_TO_C_S_M"] == [764, 0],
            f"SHARED_6_WGS STD0/R_TO_C mismatch: {sc_sh}")
    require(int(dis_by_key[("SHARED_BIOSAMPLE_6_WGS_RUNS", "STRICT_PLUS_STR_ALL_IN_FULL")]["S"]) == 842
            and int(dis_by_key[("SHARED_BIOSAMPLE_6_WGS_RUNS", "STRICT_PLUS_STR_ALL_IN_FULL")]["M"]) == 23,
            "SHARED_6_WGS STRICT+STR 842:23 mismatch")
    require(int(dis_by_key[("ALL_8_DNA_RUNS", "ALL_2562_NONREP_EXACT_SUM")]["M"]) == sc_all["sum_M"]
            and int(dis_by_key[("ALL_8_DNA_RUNS", "UNION_GC_MIMIC_OR_FAILED_CTRL_EXACT")]["M"]) == sc_all["union_gc_or_failed_M"],
            "Disjoint rollup row mismatch vs atomic sum")

    # Verify SHARED_6_WGS + UNMATCHED_2_CTRL == ALL_8
    unm = dis_by_key[("UNMATCHED_2_CTRL_RUNS_WGA_OTHER", "ALL_2562_NONREP_EXACT_SUM")]
    require(sc_sh["sum_spots"] + int(unm["n_spots"]) == sc_all["sum_spots"]
            and sc_sh["sum_S"] + int(unm["S"]) == sc_all["sum_S"]
            and sc_sh["sum_M"] + int(unm["M"]) == sc_all["sum_M"], "Shared + unmatched != ALL_8")

    # Sample x pair STD0 coverage table check
    cov_rows = load_tsv(root / "results/rev2_dna_sample_pair_coverage.tsv")
    require(sum(int(r["total_S"]) for r in cov_rows) == 564 and sum(int(r["total_M"]) for r in cov_rows) == 0,
            "STD0 coverage table total S/M mismatch")
    require(sum(int(r["shared_6wgs_S"]) for r in cov_rows) == 562 and sum(int(r["shared_6wgs_M"]) for r in cov_rows) == 0,
            "STD0 coverage table shared 6 WGS S/M mismatch")
    require(sum(1 for r in cov_rows if int(r["total_S"]) > 0) == 90, "STD0 active S-covered pair count != 90")

    # Executable DNA switch eligibility denominators
    se = dna_reg["switch_eligibility"]
    require(se == {
        "total_strict_plus_str_spots": 883,
        "strict_std0_m_563_all": 563,
        "strict_std0_m_563_shared": 561,
        "denom_844_strict_S": 844,
        "denom_846_S_plus_SW": 846,
        "callable_5v_of_846": 846,
        "min_non_ac_votes_of_846": 17,
        "dedup_unique_of_846": 813,
        "within_run_unique_of_846": 813,
        "pooled_unique_md5_of_846": 809,
        "max_q0_ms_5v_gain_of_846": 1,
        "max_q0_sm_5v_gain_of_846": -1,
        "kit_q30_ms_unavailable_of_846": 754,
        "pass_raw_gain3": 2,
        "pass_cal_gain5": 0,
    }, f"Executable DNA switch eligibility mismatch: {se}")

    # All 17/17 Logan DNA contrary leads & 15 unique contigs FASTA verification
    leads = load_tsv(root / "inputs/rev2_logan_dna30_contrary_leads.tsv")
    c_fa = load_fasta(root / "inputs/rev2_logan_dna30_contrary_contigs.fa")
    require(len(leads) == 17 and len(c_fa) == 15, f"Expected 17 Logan contrary leads / 15 contigs, got {len(leads)}/{len(c_fa)}")
    cls_cnt = Counter(r["logan30_class"] for r in leads)
    require(cls_cnt == {"SWITCH_MS": 1, "SWITCH_SM": 3, "LITERAL_M": 5, "THIRD_TEMPLATE_G_AT_AC": 8},
            f"Logan contrary lead class breakdown mismatch: {dict(cls_cnt)}")
    for r in leads:
        cid = r["contig_id"]
        require(cid in c_fa and len(c_fa[cid]) == int(r["contig_len_bp"]), f"Contrary contig FASTA missing/len mismatch: {cid}")
        cl = r["logan30_class"]
        if cl == "SWITCH_MS":
            require(cid == "ERR868502_647546" and int(r["ms_gain_5v"]) < 5, f"Logan SWITCH_MS contrary lead failed gain5 exclusion: {r}")
        elif cl == "SWITCH_SM":
            require(r["pair_id"] == "CC40R_00427" and int(r["strict_std0"]) == 0 and int(r["sm_gain_5v"]) < 5,
                    f"Logan SWITCH_SM contrary lead mismatch: {r}")
        elif cl == "LITERAL_M":
            require(r["pair_id"] == "CC40R_00427" and int(r["strict_std0"]) == 0 and r["lineage_type"] == "TRANSITION_ONLY",
                    f"Logan LITERAL_M contrary lead mismatch: {r}")
        elif cl == "THIRD_TEMPLATE_G_AT_AC":
            require(int(r["ac_g"]) <= 2 and float(r["m_id"]) < 0.95, f"Logan G contrary lead mismatch: {r}")

    return {
        "provenance_class": "derived_from_exported_records",
        "subcheck_provenance": {
            "disjoint_sums_and_switch_eligibility_flags": "locally_recomputed",
            "logan_17_leads_fasta_and_summary": "derived_from_exported_records",
        },
        "disjoint_all8_spots_S_M": [30623, 2781, 21663],
        "disjoint_union_M_pct": sc_all["union_gc_or_failed_M_pct"],
        "shared_6wgs_std0_and_all": ["562:0", "2438:20625"],
        "strict_std0_flag_563_plus_d07a_bridge": [563, 561, 1],
        "switch_elig_denominators_pass_g5": ["0/844", "0/846 (846/846 >=17v, unmasked Q0)", "0/813 within-run", "0/809 pooled"],
        "logan_contrary_leads_adjudicated": [17, 15],
    }


def run_all_checks(root: Path) -> dict:
    t0 = time.time()
    report = {
        "conjecture": "Claude Conjecture #40 (40-algal-endosymbiont-editing, Revision 3)",
        "root": str(root),
        "blocks": {
            "block1_manifest_hygiene": check_block1_manifest_and_hygiene(root),
            "block2_decisive_reads_dp": check_block2_decisive_reads(root),
            "block3_fisher_and_binomial": check_block3_fisher_and_binomial(root),
            "block4_chance_fusion_exact": check_block4_chance_fusion(root),
            "block5_dna_reversal_and_bounds": check_block5_dna_reversal_and_bounds(root),
            "block6_direct_h_queries_32": check_block6_direct_h_queries(root),
            "block7_paralog_support_dp_216": check_block7_paralog_support_dp(root),
            "block8_exported_tier2_citations": check_block8_exported_records_and_citations(root),
            "block9_rev2_rna_audits": check_block9_rev2_rna_audits(root),
            "block10_rev2_dna_audits": check_block10_rev2_dna_audits(root),
        },
    }
    report["elapsed_s"] = round(time.time() - t0, 3)
    report["status"] = "ALL_CHECKS_PASSED"
    return report


# ---------------------------------------------------------------------------
# Negative Self-Test Suite (24 Distinct Mutations, 21 Refreshed-Manifest)
# ---------------------------------------------------------------------------
def _refresh_manifest(sandbox: Path) -> None:
    files_map = {}
    for sub in ("inputs", "results", "baselines"):
        for p in sorted((sandbox / sub).rglob("*")):
            if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc":
                raw = p.read_bytes()
                files_map[p.relative_to(sandbox).as_posix()] = {
                    "bytes": len(raw),
                    "sha256": sha256_bytes(raw),
                }
    man = {"schema": "cc40_sanitized_sha256_manifest.v2", "files": files_map}
    (sandbox / "sha256_manifest.json").write_bytes((json.dumps(man, indent=2) + "\n").encode("utf-8"))


def _write_lf(p: Path, text: str) -> None:
    p.write_bytes(text.replace("\r\n", "\n").replace("\r", "\n").encode("utf-8"))


def _save_tsv_lf(p: Path, rows: list) -> None:
    keys = list(rows[0].keys())
    lines = ["\t".join(keys)] + ["\t".join(str(r[k]) for k in keys) for r in rows]
    _write_lf(p, "\n".join(lines) + "\n")


def run_self_tests(root: Path, tmp_parent: Path) -> dict:
    tmp_parent.mkdir(parents=True, exist_ok=True)
    sandbox_base = Path(tempfile.mkdtemp(prefix="cc40_selftest_", dir=str(tmp_parent)))
    results = []

    def mutate_and_expect_fail(name: str, mutator, refresh_manifest: bool = False):
        sb = sandbox_base / name
        shutil.copytree(root, sb, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        mutator(sb)
        if refresh_manifest:
            _refresh_manifest(sb)
        try:
            run_all_checks(sb)
        except (VerificationError, ValueError, KeyError, ArithmeticError) as exc:
            results.append({"test": name, "refreshed_manifest": refresh_manifest, "caught": True, "reason": str(exc)[:140]})
            return
        finally:
            shutil.rmtree(sb, ignore_errors=True)
        raise VerificationError(f"SELF-TEST FAILURE: mutation '{name}' was NOT rejected!")

    try:
        # 1-4: Manifest & LF integrity
        mutate_and_expect_fail("01_missing_manifest_file", lambda s: (s / "inputs/dna_direct_h_hits.tsv").unlink(), False)
        mutate_and_expect_fail("02_extra_unmanifested_file", lambda s: _write_lf(s / "inputs/rogue.tsv", "a\n1\n"), False)

        def m03(s):
            p = s / "results/phase1a_logan_discovery_summary.tsv"
            _write_lf(p, p.read_text(encoding="utf-8") + " ")
        mutate_and_expect_fail("03_unrefreshed_sha256_tamper", m03, False)

        def m04(s):
            p = s / "inputs/dna_direct_h_hits.tsv"
            p.write_bytes(p.read_bytes().replace(b"\n", b"\r\n"))
        mutate_and_expect_fail("04_crlf_line_ending_refreshed", m04, True)

        # 5-15: Core refreshed-manifest semantic corruptions
        def m05(s):
            p = s / "inputs/decisive_rna_reads.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["run"] == "ERR1740118" and r["spot_id"] == "123233899":
                    r["r1_qual"] = "!" * len(r["r1_qual"])
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("05_semantic_low_phred_truseq_ms", m05, True)

        def m06(s):
            p = s / "inputs/decisive_rna_reads.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["run"] == "ERR1740118" and r["spot_id"] == "188494520":
                    r["r1_seq"] = r["r1_seq"].replace("G", "A")
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("06_semantic_corrupt_truseq_pure_q", m06, True)

        def m07(s):
            p = s / "inputs/decisive_competitors.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["contig_id"] == "ERR1712224_4209724":
                    r["full_oriented_seq"] = "A" * len(r["full_oriented_seq"])
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("07_semantic_corrupt_paralog_sibling", m07, True)

        def m08(s):
            p = s / "inputs/decisive_dna_reads.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["run"] == "ERR868364" and r["spot_id"] == "55247846":
                    seq = list(r["r1_seq"])
                    seq[20] = "C" if seq[20] != "C" else "G"
                    r["r1_seq"] = "".join(seq)
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("08_semantic_corrupt_dna_literal_s", m08, True)

        def m09(s):
            p = s / "inputs/lhc_switches_for_conditional.tsv"
            rows = load_tsv(p)
            rows[0]["right"] = rows[0]["left"] + "_MUT"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("09_semantic_corrupt_lhc_conditional", m09, True)

        def m10(s):
            p = s / "results/phase1b_rna_g_and_chemistry.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["section"] == "CHEMISTRY_NORMALIZED_FISHER" and r["group"] == "SMARTER_FOCAL_vs_TRUSEQ" and r["category"] == "HIGH_G_Q_G5_F75_PER_S_ALL_LOCI":
                    r["G"] = "0"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("10_semantic_corrupt_truseq_q_count", m10, True)

        def m11(s):
            p = s / "results/phase1b_dna_reversal_summary.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["axis"] == "RULE_VARIANT" and r["stratum"] == "STRICT_CODING_STD0_IN_FULL" and r["rule_variant"] == "V1_SINGLE_MATE" and r["diag_rule"] == "D_COVERED_10":
                    r["M"] = "1"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("11_semantic_corrupt_dna_std0_zero_m", m11, True)

        def m12(s):
            qrows = load_tsv(s / "inputs/rna_h_queries_29.tsv")
            q0 = qrows[0]
            p = s / "inputs/dna_direct_h_hits.tsv"
            rows = load_tsv(p)
            rows.append({
                "run": "ERR868364", "spot_id": "99999999", "mate": "1", "strand": "+",
                "query_type": q0["query_type"], "query_name": q0["query_name"],
                "q_start": "0", "q_end": "70", "ov_len": "70", "mis": "0", "identity": "1.00000",
                "spans_center": "1", "aligned_dna_seq": q0["sequence"][:70], "best_master_target": "SYNTH",
            })
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("12_semantic_inject_qualifying_dna_h_hit", m12, True)

        def m13(s):
            p = s / "inputs/paralog_support_panels.json"
            panels = load_json(p)
            for pan in panels:
                if pan["panel_id"] == "panel4a_focal_dna_STD0_target_M":
                    for a in pan["molecules"][0]["atoms"]:
                        if a["source"] == "DNA_STRICT_M":
                            a["cost"] = 0
            _write_lf(p, json.dumps(panels, indent=2) + "\n")
        mutate_and_expect_fail("13_semantic_corrupt_paralog_dp_cost", m13, True)

        def m14(s):
            p = s / "results/phase1b_dna_host_bounds_and_exon_sensitivity.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["section"] == "HOST_RECOVERY_BOUNDS" and r["stratum"] == "POISSON_MU_77":
                    r["metric_1"] = "0.50000"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("14_semantic_corrupt_poisson_q05", m14, True)

        def m15(s):
            p = s / "inputs/decisive_targets_panel.tsv"
            rows = load_tsv(p)
            rows[0]["provenance_track"] = "original_id"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("15_provenance_corrupt_original_id", m15, True)

        # 16-24: Revision 2 refreshed-manifest semantic corruptions
        def m16(s):
            p = s / "inputs/rev2_strict_rc_gain5_event_ledger.tsv"
            rows = load_tsv(p)
            rows[0]["comp_gain"] = str(int(rows[0]["comp_gain"]) + 1)
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("16_semantic_corrupt_rev2_switch_ledger_gain", m16, True)

        def m17(s):
            p = s / "results/rev2_dna_disjoint_decomposition.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["scope"] == "ALL_8_DNA_RUNS" and r["stratum"] == "D08_BROAD_CONFIRMED_SYNONYMOUS_GC_MIMIC":
                    r["M"] = str(int(r["M"]) + 5)
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("17_semantic_corrupt_rev2_dna_disjoint_sum", m17, True)

        def m18(s):
            p = s / "inputs/rev2_hsp90_cc40r_00267_all24.tsv"
            rows = load_tsv(p)
            w = rows[0]["win_oriented_seq"]
            rows[0]["win_oriented_seq"] = "TAA" + w[3:]
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("18_semantic_corrupt_rev2_hsp90_stop_codon", m18, True)

        def m19(s):
            p = s / "results/rev2_chance_fusion_audit.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["subset"] == "GAIN5_ALL_9RUNS":
                    r["cc_obs_matches"] = "190"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("19_semantic_corrupt_rev2_chance_fusion_audit", m19, True)

        def m20(s):
            p = s / "results/rev2_direct_h_32queries_ledger.tsv"
            rows = load_tsv(p)
            rows[5]["n_diags_ge95_ge60"] = "1"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("20_semantic_corrupt_rev2_direct_h_32q", m20, True)

        def m21(s):
            p = s / "inputs/rev2_paralog_panel_spots.tsv"
            rows = load_tsv(p)
            rows[0]["all_norm_costs"] = rows[0]["all_norm_costs"].replace("CC40R_00012_M=0", "CC40R_00012_M=99")
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("21_semantic_corrupt_rev2_paralog_panel_spots", m21, True)

        def m22(s):
            p = s / "inputs/rev2_cc40r_00052_matched_dna.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["role"] == "PRIMARY_MATCHED_DNA_SITE93":
                    seq = list(r["r2_seq"])
                    seq[21] = "G"
                    r["r2_seq"] = "".join(seq)
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("22_semantic_corrupt_rev2_matched_dna_20276130", m22, True)

        def m23(s):
            p = s / "inputs/rev2_logan_dna30_contrary_leads.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["contig_id"] == "ERR868502_647546":
                    r["ms_gain_5v"] = "6"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("23_semantic_corrupt_rev2_logan_contrary_gain5", m23, True)

        def m24(s):
            p = s / "results/tier2_workflow_bounds.json"
            t2 = load_json(p)
            for anc in t2["adjudicate_locus_anchored"]:
                if anc["case_id"] == "rev2_psbo_obsQ205814_ERR1711937_128543156_R2":
                    anc["accept_cost"] = 5
            _write_lf(p, json.dumps(t2, indent=2) + "\n")
        mutate_and_expect_fail("24_semantic_corrupt_rev2_obsQ_anchor_cost", m24, True)

        # 25-28: Revision 3 refreshed-manifest semantic regressions (G-rate dual-series, obs_Q_sub offset,
        # 128543156 R1 placement cost rule, and Panel 3b same-library counterfactual)
        def m25(s):
            p = s / "results/rev2_g_rate_clean_cohort.tsv"
            rows = load_tsv(p)
            for r in rows:
                if r["cohort"] == "Q30_5V_G5_ADFREE_STRICT_RC" and r["chemistry"] == "ALL_9RUNS" and r["bucket"] == "MS_TRANS":
                    r["audit_note"] = "reconciled_merged_once(A=580,C=192,G=204,T=1,tot=977)"
            _save_tsv_lf(p, rows)
        mutate_and_expect_fail("25_semantic_corrupt_rev3_g_rate_note_conflict", m25, True)

        def m26(s):
            p = s / "results/tier2_workflow_bounds.json"
            t2 = load_json(p)
            for anc in t2["adjudicate_locus_anchored"]:
                if anc["case_id"] == "rev2_psbo_obsQ205814_ERR1711937_128543156_R2":
                    anc["observed_q_full_oriented_coords"] = [144, 245]
            _write_lf(p, json.dumps(t2, indent=2) + "\n")
        mutate_and_expect_fail("26_semantic_corrupt_rev3_obsQ_full_contig_offset", m26, True)

        def m27(s):
            p = s / "results/rev3_panel_placement_and_counterfactual_sensitivity.json"
            obj = load_json(p)
            obj["spot_128543156_r1_placement_example"]["exhaustive_ungapped_alternative"]["eff_mis"] = 88
            _write_lf(p, json.dumps(obj, indent=2) + "\n")
        mutate_and_expect_fail("27_semantic_corrupt_rev3_placement_128543156_cost", m27, True)

        def m28(s):
            p = s / "results/rev3_panel_placement_and_counterfactual_sensitivity.json"
            obj = load_json(p)
            for rule in obj["panel3b_same_library_counterfactual_B0"]["rules"]:
                if rule["rule_id"] == "omit_same_library_ERR1712224_and_repeat_ERR1712124":
                    rule["B0_switch_support"] = [0, 0]
            _write_lf(p, json.dumps(obj, indent=2) + "\n")
        mutate_and_expect_fail("28_semantic_corrupt_rev3_panel3b_counterfactual", m28, True)
    finally:
        shutil.rmtree(sandbox_base, ignore_errors=True)

    return {
        "n_mutations_tested": len(results),
        "n_mutations_caught": sum(1 for r in results if r["caught"]),
        "n_refreshed_manifest_semantic": sum(1 for r in results if r["refreshed_manifest"]),
        "tests": results,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Standalone Revision 3 verifier for Claude Conjecture #40")
    parser.add_argument("--root", type=Path, default=SCRIPT_DIR, help="Path to sanitized/ package root")
    parser.add_argument("--self-test", action="store_true", help="Run 28 negative mutation self-tests")
    parser.add_argument("--tmp-dir", type=Path, default=None, help="Parent temp directory for --self-test")
    args = parser.parse_args()

    try:
        report = run_all_checks(args.root.resolve())
        if args.self_test:
            tmp_dir = args.tmp_dir if args.tmp_dir else Path(os.environ.get("TEMP", tempfile.gettempdir()))
            report["self_test"] = run_self_tests(args.root.resolve(), tmp_dir.resolve())
        print(json.dumps(report, indent=2))
        return 0
    except (VerificationError, ValueError, KeyError, ArithmeticError) as exc:
        print(f"VERIFICATION FAILED: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
