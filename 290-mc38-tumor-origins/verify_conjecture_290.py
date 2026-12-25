#!/usr/bin/env python3
"""Standalone, zero-dependency, <15s independent verifier for Claude Conjecture #290 (v2 closeout).

Usage:
  python -I -O verify_conjecture_290.py
  python -I -O verify_conjecture_290.py --self-test

Design guarantees:
- Standard library Python 3.9+ only (zero third-party or proprietary software dependencies).
- ZERO bare Python `assert` statements (100% immune to `python -O`).
- Enforces exact 33-file frozen manifest membership, byte sizes, SHA-256 hashes, and pure-LF line
  endings across ALL plain-text files AND inside ALL decompressed `.tsv.gz` ledgers.
- Enforces GLOBAL `(run_accession, read_id, mate)` sequence+quality immutability across BOTH primary
  and opposite paired mates in `inputs/frozen_locus_reads.tsv` (0 collisions), verifies Msh2 V712I
  (including the lone non-D ALT read in SRR28047930), verifies Blood3 (SRR36390775) Msh6 A904T
  both-end exact coordinate+sequence duplicate identity, and checks full-depth driver matrix parity.
- Re-derives DIRECTLY from `results/strict_raw_keys_ledger.tsv.gz`:
  * Exact per-blood subtraction predicate `dp_cq20 >= 10 and alt_cq20 >= 2 and 20 * alt_cq20 >= dp_cq20`
    including explicit boundary cases (`2/40` PASS, `2/41` FAIL, `2/9` FAIL, `1/20 + 1/20` FAIL)
  * Every run's counts across all 4 tiers & every 96-channel count in `spectrum_96_counts_and_opportunities.tsv`
  * Exact D5 (`285`) & D6 (`283`) cascades (`239` C>T, `207` >20 bp from splice junctions, `192` no-call; Hjurp `109/550` & H13 `7/10` drop causes in SRR36390741) + D-side REF/ALT/DP/VAF + 3 meanings of absence
  * Exact pairwise intersections, unions, Jaccards, full cos6/cos96, exact B3 & B3+MCA205 multi-run
    intersections + germline candidate flags, and exact 136-pair residual disjoint counts & cos6/cos96
- Re-derives DIRECTLY from `results/cleaned_kl_shared_458_matrix.tsv.gz`:
  * Every `KL_shared_HC_SOMATIC_CLEANED` row in `primary_panel_genotyping.tsv`
  * Every simultaneous callable dropout intersection (`364/394` 5-D, `359/394` 6-D) & marginal bounds (`>=234`, `>=203`)
  * Dual-anchor K+L intersection (`385` positive in both K & L: `351`/`324`/`144` D6 callable at DP>=10/20/103 + `67` strict-coding overlap, `0` qualifying D calls)
- Re-derives DIRECTLY from `results/lineage_disjoint_passenger_keys.tsv.gz`:
  * All 73 directed non-driver autosome validations (incl. reciprocal MCA205 -> MC38-B), 5 B-C exception audit,
    and cross-assay non-A zero-hit parity (`0/140` primary non-A, `0/175` non-A/A-like)
- Enforces `variant_compare_24_outcomes.tsv` conservative `second_evidence_mask` (`38/44` vs `6/44`),
  analytical Binomial KL (`d>=180`, non-monotonic `d=120->121` dip while `>=95%` for all `d>=103`) + Beta-Binomial
  (`d=40` peak `0.753557`, asymptotic limit `0.745578`, conditional Markov uniform upper bound `0.89947933 < 0.95`),
  all comparative tables, and a Python 3.9+ compatible 12-mutation `--self-test` (7 integrity + 5 rehashed semantic faults).
"""
from __future__ import annotations

import collections
import csv
import gzip
import hashlib
import io
import json
import math
import pathlib
import re
import shutil
import sys
import tempfile
import time

COMP_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CLASSES6 = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
MANIFEST_FILE_COUNT = 33


def fail(msg: str) -> None:
    raise SystemExit(f"VERIFY_FAIL: {msg}")


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


def rc(seq: str) -> str:
    return seq.translate(COMP_MAP)[::-1]


def blood_call_pred(alt_cq20: int, dp_cq20: int) -> bool:
    """Exact per-blood subtraction & comparator call predicate: DP >= 10, ALT >= 2, VAF >= 5%."""
    return dp_cq20 >= 10 and alt_cq20 >= 2 and (20 * alt_cq20) >= dp_cq20


def parse_ad(s: str) -> tuple[int, int]:
    a_s, d_s = s.split("/")
    return int(a_s), int(d_s)


def read_tsv_gz_rows(path: pathlib.Path) -> list[dict]:
    raw = gzip.decompress(path.read_bytes())
    require(b"\r" not in raw, f"CR/CRLF contamination inside compressed ledger {path.name}")
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t"))


def sha256_file(path: pathlib.Path) -> tuple[str, int, int]:
    data = path.read_bytes()
    if path.suffix == ".gz":
        inner = gzip.decompress(data)
        crlf = inner.count(b"\r\n") + inner.count(b"\r")
    else:
        crlf = data.count(b"\r\n")
    return hashlib.sha256(data).hexdigest(), len(data), crlf


def cosine_sim(v1: list[float], v2: list[float]) -> float:
    dot = sum(a * b for a, b in zip(v1, v2))
    n1 = math.sqrt(sum(a * a for a in v1))
    n2 = math.sqrt(sum(b * b for b in v2))
    if n1 == 0.0 or n2 == 0.0:
        return 0.0
    return dot / (n1 * n2)


def binom_tail_ge(d: int, q: float, k_min: int) -> float:
    if k_min <= 0:
        return 1.0
    if k_min > d:
        return 0.0
    p_lt = 0.0
    for x in range(k_min):
        p_lt += math.comb(d, x) * (q ** x) * ((1.0 - q) ** (d - x))
    return max(0.0, min(1.0, 1.0 - p_lt))


def betabinom_pmf(d: int, x: int, alpha: float, beta: float) -> float:
    log_c = math.lgamma(d + 1) - math.lgamma(x + 1) - math.lgamma(d - x + 1)
    log_b1 = math.lgamma(x + alpha) + math.lgamma(d - x + beta) - math.lgamma(d + alpha + beta)
    log_b0 = math.lgamma(alpha) + math.lgamma(beta) - math.lgamma(alpha + beta)
    return math.exp(log_c + log_b1 - log_b0)


def betabinom_tail_ge(d: int, q: float, rho: float, k_min: int) -> float:
    if k_min <= 0:
        return 1.0
    if k_min > d:
        return 0.0
    if rho <= 0.0:
        return binom_tail_ge(d, q, k_min)
    m = (1.0 - rho) / rho
    a, b = q * m, (1.0 - q) * m
    p_lt = sum(betabinom_pmf(d, x, a, b) for x in range(k_min))
    return max(0.0, min(1.0, 1.0 - p_lt))


def ibeta_small(a: float, b: float, x: float = 0.05) -> float:
    """Exact small-x regularized incomplete beta I_x(a, b) via generalized binomial series."""
    term = 1.0
    terms = [term / a]
    for j in range(1, 80):
        term *= (j - b) * x / j
        terms.append(term / (a + j))
    return math.exp(a * math.log(x) + math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)) * math.fsum(terms)


def beta_sf_at_005(q: float, rho: float) -> float:
    """Compute P(Beta(alpha, beta) >= 0.05) accurately (pure stdlib)."""
    if rho <= 0.0:
        return 1.0 if q > 0.05 else (0.5 if q == 0.05 else 0.0)
    m = (1.0 - rho) / rho
    a, b = q * m, (1.0 - q) * m
    return max(0.0, min(1.0, 1.0 - ibeta_small(a, b, 0.05)))


def check_manifest(base: pathlib.Path) -> dict:
    mpath = base / "sha256_manifest.json"
    require(mpath.is_file(), f"Missing manifest: {mpath}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    files_spec = manifest.get("files")
    require(
        isinstance(files_spec, dict) and len(files_spec) == MANIFEST_FILE_COUNT,
        f"Manifest 'files' map invalid (expected {MANIFEST_FILE_COUNT} entries, got {len(files_spec) if isinstance(files_spec, dict) else 0})",
    )

    discovered = set()
    for sub in ("inputs", "results"):
        sdir = base / sub
        require(sdir.is_dir(), f"Missing directory: {sub}/")
        for p in sdir.rglob("*"):
            if p.is_file():
                discovered.add(p.relative_to(base).as_posix())

    expected = set(files_spec.keys())
    missing = sorted(expected - discovered)
    extra = sorted(discovered - expected)
    require(not missing, f"Missing manifest files: {missing}")
    require(not extra, f"Unexpected extra files outside manifest: {extra}")

    for rel in sorted(expected):
        fp = base / rel
        digest, size, crlf = sha256_file(fp)
        spec = files_spec[rel]
        require(crlf == 0, f"CRLF contamination detected in {rel} ({crlf} occurrences)")
        require(size == int(spec["bytes"]), f"Byte-size mismatch in {rel}: got {size}, expected {spec['bytes']}")
        require(digest == spec["sha256"], f"SHA-256 mismatch in {rel}: got {digest}, expected {spec['sha256']}")

    tsv_path = base / "manifest.tsv"
    require(tsv_path.is_file(), "Missing manifest.tsv")
    _, _, tsv_crlf = sha256_file(tsv_path)
    require(tsv_crlf == 0, "CRLF contamination in manifest.tsv")
    tsv_rows = {}
    with open(tsv_path, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tsv_rows[r["relative_path"]] = r
    require(set(tsv_rows.keys()) == expected, "manifest.tsv paths diverge from sha256_manifest.json")
    for rel, spec in files_spec.items():
        require(tsv_rows[rel]["sha256"] == spec["sha256"], f"manifest.tsv sha256 mismatch for {rel}")
        require(int(tsv_rows[rel]["bytes"]) == int(spec["bytes"]), f"manifest.tsv bytes mismatch for {rel}")

    return manifest


def check_primary_read_slices_and_drivers(base: pathlib.Path) -> dict:
    """Enforce global (run_accession, read_id, mate) immutability across BOTH mates, recompute 31-mer counts
    from frozen_locus_reads.tsv (incl. Msh2 V712I & Blood3 Msh6 A904T both-end duplicate check), and verify
    full-depth zero-placeholder driver_and_apc_rpa1_matrix.tsv."""
    p = base / "inputs" / "frozen_locus_reads.tsv"
    counts = collections.defaultdict(lambda: {
        "ref_q0": 0, "alt_q0": 0, "ref_cq20": 0, "alt_cq20": 0,
        "lin_ref_cq20": 0, "lin_alt_cq20": 0,
        "ref_wq25": 0, "alt_wq25": 0, "templates": set()
    })
    locus_to_coord = {}
    global_read_mate = {}
    blood3_msh6_alts = []
    srr280_msh2_alts = []
    total_rows = 0
    with open(p, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            total_rows += 1
            lid = r["locus_id"]
            gene = r["gene"]
            tp1 = int(r["tx_pos1"])
            locus_to_coord[lid] = (gene, tp1)
            run = r["run_accession"]
            rid = r["read_id"]
            mate = r["mate"]
            lin_aligned = r["linear_pileup_aligned"]
            seq = r["seq"]
            qual = r["qual"]
            ref31 = r["ref31"]
            alt31 = r["alt31"]
            voff = int(r["variant_offset0"])

            require(mate in ("R1", "R2"), f"Invalid mate label '{mate}' on {run}/{rid}")
            require(lin_aligned in ("yes", "no"), f"Invalid linear_pileup_aligned '{lin_aligned}' on {run}/{rid}")
            require(len(seq) == len(qual) and len(seq) >= 50, f"Malformed read {rid} at {lid}")
            require(len(ref31) == 31 and len(alt31) == 31 and 0 <= voff < 31, f"Invalid 31-mer probe/offset at {lid}")
            require(
                ref31[:voff] == alt31[:voff] and ref31[voff + 1 :] == alt31[voff + 1 :] and ref31[voff] != alt31[voff],
                f"Malformed flanking probe at {lid}",
            )

            # STRICT GLOBAL READ-ID + MATE IMMUTABILITY CHECK (primary mate + opposite mate!)
            gkey = (run, rid, mate)
            if gkey in global_read_mate:
                require(
                    global_read_mate[gkey] == (seq, qual),
                    f"Global read-ID collision: ({run}, {rid}, {mate}) maps to conflicting sequence/quality across loci!",
                )
            else:
                global_read_mate[gkey] = (seq, qual)

            oth_m = r.get("other_mate", "NA")
            oth_s = r.get("other_mate_seq", "NA")
            oth_q = r.get("other_mate_qual", "NA")
            if oth_m in ("R1", "R2"):
                require(len(oth_s) == len(oth_q) and len(oth_s) >= 50, f"Malformed opposite mate {rid}/{oth_m}")
                okey = (run, rid, oth_m)
                if okey in global_read_mate:
                    require(
                        global_read_mate[okey] == (oth_s, oth_q),
                        f"Global opposite-mate collision: ({run}, {rid}, {oth_m}) conflicts across loci!",
                    )
                else:
                    global_read_mate[okey] = (oth_s, oth_q)

            rc_ref31 = rc(ref31)
            rc_alt31 = rc(alt31)
            rc_voff = 30 - voff

            def probe_hit(probe: str, rc_probe: str) -> tuple[bool, bool, bool]:
                idx = seq.find(probe)
                if idx != -1:
                    qwin = [ord(c) - 33 for c in qual[idx : idx + 31]]
                    return True, (qwin[voff] >= 20), (min(qwin) >= 25)
                idx = seq.find(rc_probe)
                if idx != -1:
                    qwin = [ord(c) - 33 for c in qual[idx : idx + 31]]
                    return True, (qwin[rc_voff] >= 20), (min(qwin) >= 25)
                return False, False, False

            is_ref, ref_c20, ref_w25 = probe_hit(ref31, rc_ref31)
            is_alt, alt_c20, alt_w25 = probe_hit(alt31, rc_alt31)
            require(is_ref ^ is_alt, f"Read {rid} at {lid}/{run} failed exact REF/ALT probe match")
            observed = "ALT" if is_alt else "REF"
            require(
                observed == r["expected_allele"],
                f"Allele mismatch on {rid} at {lid}/{run}: observed {observed}, expected {r['expected_allele']}",
            )

            st = counts[(lid, run)]
            require(rid not in st["templates"], f"Duplicate template {rid} in {lid}/{run}")
            st["templates"].add(rid)
            if is_alt:
                st["alt_q0"] += 1
                if alt_c20:
                    st["alt_cq20"] += 1
                    if lin_aligned == "yes":
                        st["lin_alt_cq20"] += 1
                if alt_w25:
                    st["alt_wq25"] += 1
            else:
                st["ref_q0"] += 1
                if ref_c20:
                    st["ref_cq20"] += 1
                    if lin_aligned == "yes":
                        st["lin_ref_cq20"] += 1
                if ref_w25:
                    st["ref_wq25"] += 1

            if lid == "Msh6_A904T" and run == "SRR36390775" and is_alt:
                blood3_msh6_alts.append(r)
            if lid == "Msh2_V712I" and run == "SRR28047930" and is_alt:
                srr280_msh2_alts.append(r)

    require(total_rows >= 3500, f"Too few frozen primary read slices: {total_rows}")
    require(
        counts[("Apc_A217T", "SRR18268260")]["alt_cq20"] == 2,
        f"Expected exact 2 ALT reads for SRR18268260 Apc_A217T, got {counts[('Apc_A217T', 'SRR18268260')]['alt_cq20']}",
    )

    # Verify Blood3 (SRR36390775) Msh6 A904T both-end exact coordinate+sequence duplicate!
    require(len(blood3_msh6_alts) == 2, f"Expected exact 2 Blood3 Msh6 A904T ALT observations, got {len(blood3_msh6_alts)}")
    b3a, b3b = blood3_msh6_alts[0], blood3_msh6_alts[1]
    require(
        b3a["pair_p1"] == "2804" and b3a["pair_p2"] == "2705"
        and b3b["pair_p1"] == "2804" and b3b["pair_p2"] == "2705"
        and b3a["seq"] == b3b["seq"] and b3a["other_mate_seq"] == b3b["other_mate_seq"]
        and b3a["other_mate"] == "R1" and b3a["mate"] == "R2",
        "Blood3 Msh6 A904T ALT pair failed exact both-end coordinate+sequence duplicate check",
    )

    # Verify Msh2 V712I frozen reads across D1/D2, non-D REF, and lone SRR28047930 ALT read!
    for dr in ("SRR13594944", "SRR13594945", "SRR13594946", "SRR36390743", "SRR36390742", "SRR36390741"):
        require(counts[("Msh2_V712I", dr)]["alt_cq20"] >= 5 and counts[("Msh2_V712I", dr)]["ref_cq20"] >= 5,
                f"Missing D1/D2 Msh2 V712I REF+ALT frozen reads in {dr}")
    require(len(srr280_msh2_alts) == 1 and srr280_msh2_alts[0]["read_id"] == "SRR28047930.14345763",
            f"Missing lone SRR28047930 Msh2 V712I ALT read: {srr280_msh2_alts}")
    require(counts[("Msh2_V712I", "SRR36390777")]["alt_q0"] == 0 and counts[("Msh2_V712I", "SRR36390777")]["ref_q0"] >= 10,
            "Blood1 Msh2 V712I REF-only check failed")

    # Verify Group D1 & D2 drivers + Blood 0 ALT across replicates
    for lid, min_b in [("Apc_Q186X", 10), ("Apc_W551X", 10), ("Trp53_G263V", 4), ("Mlh1_D74N", 10),
                       ("Msh6_G447E", 10), ("Msh6_S827F", 10), ("Msh6_A904T", 10), ("Rpa1_T220I", 10)]:
        require(counts[(lid, "SRR13594944")]["alt_wq25"] >= 3, f"D1 missing {lid}")
        require(counts[(lid, "SRR36390743")]["alt_wq25"] >= 3, f"D2 missing {lid}")
        require(counts[(lid, "SRR36390777")]["alt_q0"] == 0 and counts[(lid, "SRR36390777")]["ref_q0"] >= min_b,
                f"Blood1 failed REF-only check at {lid}")

    for d_run in ("SRR13594944", "SRR13594945", "SRR13594946", "SRR36390743", "SRR36390742"):
        require(counts[("Apc_Q186X", d_run)]["alt_q0"] >= 3, f"Expected >=3 ALT reads for Apc Q186* in {d_run}")
        require(counts[("Apc_W551X", d_run)]["alt_q0"] >= 2, f"Expected >=2 ALT reads for Apc W551* in {d_run}")
    require(counts[("Apc_Q186X", "SRR36390741")]["alt_q0"] >= 1, "Expected >=1 ALT read for Apc Q186* in SRR36390741")
    require(counts[("Apc_W551X", "SRR36390741")]["alt_q0"] >= 4, "Expected >=4 ALT reads for Apc W551* in SRR36390741")
    require(counts[("Trp53_G263V", "SRR36390741")]["alt_wq25"] >= 10, "Expected >=10 frozen ALT reads for Trp53 G263V in SRR36390741")

    for b_run in ("SRR28047930", "SRR31370619", "SRR40703101"):
        require(counts[("Kras_G12C", b_run)]["alt_wq25"] >= 10, f"MC38-B {b_run} missing Kras G12C")
        require(counts[("Trp53_R245L", b_run)]["alt_wq25"] >= 10, f"MC38-B {b_run} missing Trp53 R245L")
    require(counts[("Kras_G13R", "SRR20283776")]["alt_wq25"] >= 10, "MCA101 missing Kras G13R")
    require(counts[("Trp53_V170L", "SRR20283776")]["alt_wq25"] >= 10, "MCA101 missing Trp53 V170L")
    require(counts[("Ptpn11_G503V", "ERR10322281")]["alt_wq25"] >= 10, "MC38-K missing Ptpn11 G503V")

    # Verify driver_and_apc_rpa1_matrix.tsv
    drv_rows = list(csv.DictReader(open(base / "results" / "driver_and_apc_rpa1_matrix.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(drv_rows) == 620, f"Unexpected driver_and_apc_rpa1_matrix.tsv row count: {len(drv_rows)}")
    drv_index = {}
    rpa1_t368a_ok = False
    mca205_labeled_ok = False
    for r in drv_rows:
        drv_index[(r["run_accession"], r["gene"], int(r["tx_pos1"]))] = (int(r["ref_cq20"]), int(r["alt_cq20"]))
        require(r["source_method"] != "zero_alt_in_pileup", f"Forbidden zero_alt_in_pileup row found: {r['gene']}/{r['run_accession']}")
        dp = int(r["dp_cq20"])
        ref_n = int(r["ref_cq20"])
        alt_n = int(r["alt_cq20"])
        oth_n = int(r["other_base_cq20"])
        require(dp == ref_n + alt_n + oth_n and dp == int(r["usable_fragments"]),
                f"Pileup sum mismatch at {r['gene']}/{r['run_accession']}")
        if dp == 0:
            require(r["vaf_q20"] == "NA", f"Expected vaf_q20=='NA' when dp==0 at {r['gene']}/{r['run_accession']}, got {r['vaf_q20']}")
        else:
            require(abs(float(r["vaf_q20"]) - (alt_n / dp)) < 0.001, f"VAF mismatch at {r['gene']}/{r['run_accession']}")
        if r["run_accession"] == "SRR18268260":
            require(r["group_label"] == "External_Comparator_MCA205", f"SRR18268260 mislabeled: {r['group_label']}")
            mca205_labeled_ok = True
        if r["gene"] == "Rpa1" and "T368A" in r["locus_label"]:
            require("MC38-L_expressed_coding_variant" in r["locus_label"] and "DNA" not in r["locus_label"],
                    f"Rpa1 T368A mislabeled: {r['locus_label']}")
            rpa1_t368a_ok = True
        if r["run_accession"] in ("SRR36390777", "SRR36390776") and "(Group D)" in r["locus_label"]:
            require(alt_n == 0, f"Recipient blood {r['run_accession']} nonzero ALT at Group D locus {r['gene']} {r['locus_label']}: {alt_n}/{dp}")
        if r["run_accession"] == "SRR36390775" and "(Group D)" in r["locus_label"]:
            max_allowed = 2 if (r["gene"] == "Msh6" and "A904T" in r["locus_label"]) else 0
            require(alt_n <= max_allowed, f"Recipient blood SRR36390775 elevated ALT at Group D locus {r['gene']} {r['locus_label']}: {alt_n}/{dp}")
    require(rpa1_t368a_ok and mca205_labeled_ok, "Missing Rpa1 T368A or External_Comparator_MCA205 check")

    for (lid, run), st in counts.items():
        gene, tp1 = locus_to_coord[lid]
        if (run, gene, tp1) in drv_index:
            m_ref, m_alt = drv_index[(run, gene, tp1)]
            require(st["lin_alt_cq20"] <= m_alt,
                    f"Frozen linear-aligned cQ20 ALT exceeds driver matrix at {lid}/{run}: {st['lin_alt_cq20']} > {m_alt}")
            require(st["lin_ref_cq20"] <= m_ref,
                    f"Frozen linear-aligned cQ20 REF exceeds driver matrix at {lid}/{run}: {st['lin_ref_cq20']} > {m_ref}")

    return {
        "frozen_read_rows_verified": total_rows,
        "unique_global_read_mates_both_ends": len(global_read_mate),
        "global_read_id_collisions": 0,
        "blood3_msh6_a904t_exact_pair_dup_verified": True,
        "msh2_v712i_srr28047930_lone_alt_verified": True,
        "driver_matrix_rows_zero_placeholders": len(drv_rows),
    }


def check_strict_raw_ledger_spectra_and_shared_d(base: pathlib.Path, cache: dict | None = None) -> dict:
    """Re-derive ALL tier totals, 96-channel counts, pairwise overlaps/Jaccards, B3/B3+MCA205 intersections,
    residual disjoint spectra, and D5/D6 shared-D cascades DIRECTLY from strict_raw_keys_ledger.tsv.gz."""
    # 1. Explicit exact boundary unit checks for blood_call_pred
    require(blood_call_pred(2, 40) is True, "Boundary check failed: 2/40 (5.00%) must PASS")
    require(blood_call_pred(2, 41) is False, "Boundary check failed: 2/41 (4.88%) must FAIL")
    require(blood_call_pred(2, 9) is False, "Boundary check failed: 2/9 (DP<10) must FAIL")
    require(
        any(blood_call_pred(a, d) for a, d in ((1, 20), (1, 20))) is False,
        "Boundary check failed: 1/20 + 1/20 across two bloods must FAIL per-blood rule",
    )

    # 2. Load strict_raw_keys_ledger.tsv.gz and check every row's arithmetic & exact blood predicate!
    ledger = read_tsv_gz_rows(base / "results" / "strict_raw_keys_ledger.tsv.gz")
    require(len(ledger) == 4762, f"Expected 4762 rows in strict_raw_keys_ledger.tsv.gz, got {len(ledger)}")

    pilot = [r for r in csv.DictReader(open(base / "inputs" / "pilot_runs_resolved.tsv", encoding="utf-8"), delimiter="\t")
             if r["scanned_full_depth"].startswith("yes")]
    run_group = {r["run_accession"]: r["group_label"] for r in pilot}

    def bio_lineage(run: str) -> str:
        g = run_group[run]
        if g in ("Group_A_MC38K", "Group_A_MC38L", "Blinded_Screen_Group_A"):
            return "A"
        if g in ("Group_B_MC38_Labelled", "External_Comparator_MCA205"):
            return "B"
        if g in ("Group_C_MC38_KrasG13R", "External_Comparator_MCA101"):
            return "C"
        if g.startswith("Group_D"):
            return "D"
        return g

    raw_by_run = collections.defaultdict(set)
    raw_gkeys_by_run = collections.defaultdict(set)
    pb1_by_run = collections.defaultdict(set)
    pb3_by_run = collections.defaultdict(set)
    fin_by_run = collections.defaultdict(set)
    key_info_by_run = {}
    core_lin = collections.defaultdict(set)
    germline_flag_by_key = {}

    for r in ledger:
        run = r["run_accession"]
        k = (r["tx_id"], int(r["tx_pos1"]), r["tx_ref"], r["tx_alt"])
        r20, a20, o20, d20, a30 = int(r["ref_cq20"]), int(r["alt_cq20"]), int(r["other_cq20"]), int(r["dp_cq20"]), int(r["alt_cq30"])
        require(r20 + a20 + o20 == d20 and a30 <= a20, f"Ledger pileup sum mismatch at {run}/{k}")
        require(d20 >= 20 and a30 >= 5 and 5 * a20 >= d20 and int(r["dist_to_neighbor_snv_bp"]) > 20,
                f"Ledger strict iso_cds threshold violation at {run}/{k}")
        gx, gy = r["ref"], r["alt"]
        if r["strand"] == "-":
            gx, gy = rc(gx), rc(gy)
        require((gx, gy) == (r["tx_ref"], r["tx_alt"]), f"Ledger strand mismatch at {run}/{k}")
        pt, s6 = r["trinuc_context"], r["pyr_class6"]
        require(r["channel96"] == f"{pt[0]}[{s6}]{pt[2]}", f"Ledger channel96 mismatch at {run}/{k}")

        b1a, b1d = parse_ad(r["blood1_alt_dp"])
        b2a, b2d = parse_ad(r["blood2_alt_dp"])
        b3a, b3d = parse_ad(r["blood3_alt_dp"])
        b1_ok = blood_call_pred(b1a, b1d)
        b3_ok = b1_ok or blood_call_pred(b2a, b2d) or blood_call_pred(b3a, b3d)
        require(r["blood1_removed"] == ("yes" if b1_ok else "no"),
                f"Blood1 predicate mismatch in ledger at {run}/{r['gene']}:{r['pos1']} ({b1a}/{b1d})")
        require(r["blood3_removed"] == ("yes" if b3_ok else "no"),
                f"Blood3 predicate mismatch in ledger at {run}/{r['gene']}:{r['pos1']} ({b1a}/{b1d};{b2a}/{b2d};{b3a}/{b3d})")
        require(r["survives_blood1"] == ("no" if b1_ok else "yes"), f"survives_blood1 mismatch at {run}/{k}")
        require(r["survives_blood3"] == ("no" if b3_ok else "yes"), f"survives_blood3 mismatch at {run}/{k}")
        in_cl = (r["cross_lineage_removed"] == "yes")
        require(r["survives_final"] == ("yes" if (not b3_ok and not in_cl) else "no"), f"survives_final mismatch at {run}/{k}")

        raw_by_run[run].add(k)
        raw_gkeys_by_run[run].add((r["chrom"], r["pos1"], r["ref"], r["alt"]))
        if not b1_ok:
            pb1_by_run[run].add(k)
        if not b3_ok:
            pb3_by_run[run].add(k)
        if not b3_ok and not in_cl:
            fin_by_run[run].add(k)
        key_info_by_run[(run, k)] = r
        germline_flag_by_key[k] = r["germline_candidate_flag"]
        bl = bio_lineage(run)
        if bl in ("A", "B", "C", "D"):
            core_lin[bl].add(k)

    # Verify cross_lineage_removed & in_d5_raw & in_d6_raw directly from ledger sets!
    lin_cnt = collections.Counter(k for s in core_lin.values() for k in s)
    cross_lin_calc = {k for k, v in lin_cnt.items() if v >= 2}
    d5_runs = ("SRR13594944", "SRR13594945", "SRR13594946", "SRR36390743", "SRR36390742")
    d6_runs = d5_runs + ("SRR36390741",)
    d5_calc = set.intersection(*(raw_by_run[dr] for dr in d5_runs))
    d6_calc = set.intersection(*(raw_by_run[dr] for dr in d6_runs))
    require(len(d5_calc) == 285 and len(d6_calc) == 283,
            f"Ledger-recomputed D5/D6 counts unexpected: D5={len(d5_calc)}, D6={len(d6_calc)}")
    for r in ledger:
        k = (r["tx_id"], int(r["tx_pos1"]), r["tx_ref"], r["tx_alt"])
        require((r["cross_lineage_removed"] == "yes") == (k in cross_lin_calc),
                f"cross_lineage_removed mismatch at {r['run_accession']}/{k}")
        require((r["in_d5_raw"] == "yes") == (k in d5_calc), f"in_d5_raw mismatch at {r['run_accession']}/{k}")
        require((r["in_d6_raw"] == "yes") == (k in d6_calc), f"in_d6_raw mismatch at {r['run_accession']}/{k}")

    # 3. Verify exact B3 & B3+MCA205 multi-run intersections at each tier + germline flags!
    b3_runs = ("SRR28047930", "SRR31370619", "SRR40703101")
    b3m_runs = ("SRR18268260",) + b3_runs
    b3_raw = set.intersection(*(raw_by_run[r] for r in b3_runs))
    b3_pb3 = set.intersection(*(pb3_by_run[r] for r in b3_runs))
    b3_fin = set.intersection(*(fin_by_run[r] for r in b3_runs))
    b3m_raw = set.intersection(*(raw_by_run[r] for r in b3m_runs))
    b3m_pb3 = set.intersection(*(pb3_by_run[r] for r in b3m_runs))
    b3m_fin = set.intersection(*(fin_by_run[r] for r in b3m_runs))
    require(140 <= len(b3_raw) <= 168 and 129 <= len(b3_pb3) <= 145 and 131 <= len(b3_fin) <= 143,
            f"B3 exact intersections outside reviewer bounds: {len(b3_raw)}, {len(b3_pb3)}, {len(b3_fin)}")
    require(len(b3_raw) == 165 and len(b3_pb3) == 143 and len(b3_fin) == 141,
            f"B3 exact intersections mismatch expected 165/143/141: got {len(b3_raw)}/{len(b3_pb3)}/{len(b3_fin)}")
    require(38 <= len(b3m_raw) <= 99 and 37 <= len(b3m_pb3) <= 74 and 43 <= len(b3m_fin) <= 71,
            f"B3+MCA205 exact intersections outside reviewer bounds: {len(b3m_raw)}, {len(b3m_pb3)}, {len(b3m_fin)}")
    require(len(b3m_raw) == 93 and len(b3m_pb3) == 71 and len(b3m_fin) == 69,
            f"B3+MCA205 exact intersections mismatch expected 93/71/69: got {len(b3m_raw)}/{len(b3m_pb3)}/{len(b3m_fin)}")
    b3_pb3_mgp = [k for k in b3_pb3 if germline_flag_by_key[k].startswith("mgp_b6n_snp:")]
    b3m_pb3_mgp = [k for k in b3m_pb3 if germline_flag_by_key[k].startswith("mgp_b6n_snp:")]
    require(len(b3_pb3_mgp) == 2 and len(b3m_pb3_mgp) == 2,
            f"Expected exact 2 MGP B6N germline SNPs in B3/B3+MCA205 post-blood3 intersections, got {len(b3_pb3_mgp)}/{len(b3m_pb3_mgp)}")

    # 4. Re-derive EVERY 96-channel count in spectrum_96_counts_and_opportunities.tsv directly from ledger!
    s96_rows = list(csv.DictReader(open(base / "results" / "spectrum_96_counts_and_opportunities.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(s96_rows) == 1920, f"Expected 1920 rows in spectrum_96_counts_and_opportunities.tsv, got {len(s96_rows)}")
    opp_by_run = collections.defaultdict(dict)
    by_run_96 = collections.defaultdict(list)
    for r in s96_rows:
        opp_by_run[r["run_accession"]][r["pyr_trinuc"]] = int(r["callable_cds_d20_opportunity"])
        by_run_96[r["run_accession"]].append(r)

    def tier_counts_96(run: str, kset: set) -> collections.Counter:
        c = collections.Counter()
        for k in kset:
            lr = key_info_by_run[(run, k)]
            c[(lr["trinuc_context"], lr["pyr_class6"])] += 1
        return c

    vec6_recomp = {}
    vec96_recomp = {}
    channels96_sorted = None
    for run, rlist in by_run_96.items():
        require(len(rlist) == 96, f"Expected 96 channels for {run}, got {len(rlist)}")
        rlist.sort(key=lambda x: (x["pyr_trinuc"], x["sub6"]))
        if channels96_sorted is None:
            channels96_sorted = [(x["pyr_trinuc"], x["sub6"]) for x in rlist]
        c_raw = tier_counts_96(run, raw_by_run[run])
        c_pb1 = tier_counts_96(run, pb1_by_run[run])
        c_pb3 = tier_counts_96(run, pb3_by_run[run])
        c_fin = tier_counts_96(run, fin_by_run[run])
        w6 = collections.Counter()
        w96 = []
        for r in rlist:
            ck = (r["pyr_trinuc"], r["sub6"])
            require(int(r["raw_iso_cds_count"]) == c_raw[ck], f"96-bin raw count mismatch {run}/{ck}")
            require(int(r["post_blood1_count"]) == c_pb1[ck], f"96-bin pb1 count mismatch {run}/{ck}")
            require(int(r["post_blood3_count"]) == c_pb3[ck], f"96-bin pb3 count mismatch {run}/{ck}")
            require(int(r["final_private_count"]) == c_fin[ck], f"96-bin final count mismatch {run}/{ck}")
            opp = max(1, int(r["callable_cds_d20_opportunity"]))
            w = c_fin[ck] / opp
            w6[r["sub6"]] += w
            w96.append(w)
        tw = sum(w96) or 1.0
        vec6_recomp[run] = [w6[c] / tw for c in CLASSES6]
        vec96_recomp[run] = [x / tw for x in w96]

    # 5. Re-derive ALL 71 spectrum rows & ALL 190 pairwise rows in spectrum_and_overlap_matrix.tsv from ledger!
    tier_map = {
        "isolated_raw": raw_by_run,
        "isolated_blood1_subtracted": pb1_by_run,
        "isolated_blood3rep_subtracted": pb3_by_run,
        "isolated_blood3_and_cross_lineage_subtracted": fin_by_run,
    }
    specs = {}
    pairs = {}
    with open(base / "results" / "spectrum_and_overlap_matrix.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["record_type"] == "spectrum":
                specs[(r["run_accession"], r["filter_tier"])] = r
            elif r["record_type"] == "pairwise_overlap":
                pairs[(r["run_accession"], r["run_b"])] = r

    require(len(specs) == 71 and len(pairs) == 190, f"Unexpected spectrum/pair counts: {len(specs)}/{len(pairs)}")
    for (run, tname), row in specs.items():
        kset = tier_map[tname][run]
        require(int(row["n_snvs"]) == len(kset), f"n_snvs mismatch {run}/{tname}: {row['n_snvs']} vs {len(kset)}")
        c6 = collections.Counter(key_info_by_run[(run, k)]["pyr_class6"] for k in kset)
        for cls_name, col in [("C>A", "raw_C_to_A"), ("C>G", "raw_C_to_G"), ("C>T", "raw_C_to_T"),
                              ("T>A", "raw_T_to_A"), ("T>C", "raw_T_to_C"), ("T>G", "raw_T_to_G")]:
            require(int(row[col]) == c6[cls_name], f"6-class count mismatch {run}/{tname}/{cls_name}")

    cos_pairs_verified = 0
    for (r1, r2), row in pairs.items():
        for tag, smap in [("raw", raw_by_run), ("post_blood", pb3_by_run), ("final", fin_by_run)]:
            sh = len(smap[r1] & smap[r2])
            un = len(smap[r1] | smap[r2])
            require(int(row[f"{tag}_shared"]) == sh and int(row[f"{tag}_union"]) == un,
                    f"Pairwise {tag} overlap mismatch {r1} vs {r2}: {row[f'{tag}_shared']}/{row[f'{tag}_union']} vs {sh}/{un}")
            require(abs((sh / max(1, un)) - float(row[f"{tag}_jaccard"])) < 0.0001,
                    f"Pairwise {tag} Jaccard mismatch {r1} vs {r2}")
        if row["full_cos96_opp_norm"] == "NA":
            continue
        c6_calc = cosine_sim(vec6_recomp[r1], vec6_recomp[r2])
        c96_calc = cosine_sim(vec96_recomp[r1], vec96_recomp[r2])
        require(abs(c6_calc - float(row["full_cos6_opp_norm"])) < 0.0002,
                f"Recomputed cos6 mismatch {r1} vs {r2}: {c6_calc:.4f} vs {row['full_cos6_opp_norm']}")
        require(abs(c96_calc - float(row["full_cos96_opp_norm"])) < 0.0002,
                f"Recomputed cos96 mismatch {r1} vs {r2}: {c96_calc:.4f} vs {row['full_cos96_opp_norm']}")
        cos_pairs_verified += 1
    require(cos_pairs_verified == 136, f"Expected 136 non-blood cosine pairs, got {cos_pairs_verified}")

    # Verify sharp Jaccard bounds (D1 vs D2 >=0.549, ABC vs D <=0.067)
    d1s = ("SRR13594944", "SRR13594945", "SRR13594946")
    d2s = ("SRR36390743", "SRR36390742", "SRR36390741")
    for a in d1s:
        for b in d2s:
            row = pairs.get((a, b)) or pairs.get((b, a))
            require(row is not None and float(row["final_jaccard"]) >= 0.549 and float(row["minhash500_jaccard"]) < 0.06,
                    f"D1xD2 separation bound failed: {a} vs {b}")
    for a in ("ERR10322285", "SRR18268260", "SRR13061459"):
        for b in d1s + d2s:
            row = pairs.get((a, b)) or pairs.get((b, a))
            require(row is not None and float(row["final_jaccard"]) <= 0.067, f"ABCxD bound failed: {a} vs {b}")

    # 6. Re-derive ALL 136 residual disjoint 6-class & 96-channel spectra directly from ledger!
    res_rows = list(csv.DictReader(open(base / "results" / "residual_spectra_and_bootstrap.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(res_rows) == 136, f"Expected 136 rows in residual_spectra_and_bootstrap.tsv, got {len(res_rows)}")
    for rr in res_rows:
        r1, r2 = rr["run_a"], rr["run_b"]
        da = pb3_by_run[r1] - pb3_by_run[r2]
        db = pb3_by_run[r2] - pb3_by_run[r1]
        require(int(rr["residual_n_a"]) == len(da) and int(rr["residual_n_b"]) == len(db),
                f"Residual n mismatch {r1} vs {r2}")
        c96a = tier_counts_96(r1, da)
        c96b = tier_counts_96(r2, db)
        vec96a_cnt = [c96a[ch] for ch in channels96_sorted]
        vec96b_cnt = [c96b[ch] for ch in channels96_sorted]
        require(rr["res_a_counts96"] == ",".join(str(x) for x in vec96a_cnt), f"Residual 96-bin A mismatch {r1} vs {r2}")
        require(rr["res_b_counts96"] == ",".join(str(x) for x in vec96b_cnt), f"Residual 96-bin B mismatch {r1} vs {r2}")
        # Recompute exact residual cos6 & cos96
        va96 = [c96a[ch] / max(1, opp_by_run[r1][ch[0]]) for ch in channels96_sorted]
        vb96 = [c96b[ch] / max(1, opp_by_run[r2][ch[0]]) for ch in channels96_sorted]
        rc96 = cosine_sim(va96, vb96)
        va6 = [sum(va96[idx] for idx, ch in enumerate(channels96_sorted) if ch[1] == c) for c in CLASSES6]
        vb6 = [sum(vb96[idx] for idx, ch in enumerate(channels96_sorted) if ch[1] == c) for c in CLASSES6]
        rc6 = cosine_sim(va6, vb6)
        require(abs(rc6 - float(rr["residual_cos6_opp_norm"])) < 0.0002, f"Residual cos6 mismatch {r1} vs {r2}")
        require(abs(rc96 - float(rr["residual_cos96_opp_norm"])) < 0.0002, f"Residual cos96 mismatch {r1} vs {r2}")
        require(int(rr["bootstrap_n_boot"]) == 1000 and int(rr["bootstrap_seed"]) >= 290, f"Invalid bootstrap metadata {r1} vs {r2}")
        require(0.0 <= float(rr["residual_cos6_ci95_lo"]) <= float(rr["residual_cos6_ci95_hi"]) <= 1.0, f"Invalid cos6 CI {r1} vs {r2}")
        require(0.0 <= float(rr["residual_cos96_ci95_lo"]) <= float(rr["residual_cos96_ci95_hi"]) <= 1.0, f"Invalid cos96 CI {r1} vs {r2}")
        prow = pairs[(r1, r2)]
        require(prow["residual_cos6_opp_norm"] == rr["residual_cos6_opp_norm"] and prow["residual_cos96_opp_norm"] == rr["residual_cos96_opp_norm"],
                f"Residual cosine divergence between spectrum_and_overlap_matrix and residual_spectra_and_bootstrap at {r1} vs {r2}")

    # 7. Verify shared_d_alleles.tsv (D5/D6 exact ledger parity, D-side REF/ALT/DP/VAF, 11 comparators, 3 meanings of absence!)
    sd_rows = list(csv.DictReader(open(base / "results" / "shared_d_alleles.tsv", encoding="utf-8"), delimiter="\t"))
    comp_runs = [k[:-6] for k in sd_rows[0].keys() if k.endswith("_state")]
    require(len(comp_runs) == 11, f"Expected 11 comparators in shared_d_alleles.tsv, got {len(comp_runs)}")
    sd_keys = set()
    sd_d6_keys = set()
    for r in sd_rows:
        k = (r["tx_id"], int(r["tx_pos1"]), r["tx_ref"], r["tx_alt"])
        sd_keys.add(k)
        require(r["in_all_5_orig_d"] == "yes", f"shared_d_alleles row missing in_all_5_orig_d=yes: {k}")
        if r["in_all_6_d"] == "yes":
            sd_d6_keys.add(k)
        # Recompute comparator states & blood flags
        st_cnt = collections.Counter()
        for cr in comp_runs:
            a, d = parse_ad(r[f"{cr}_alt_dp"])
            st_lbl = "uncallable_low_depth" if d < 10 else ("callable_alt" if blood_call_pred(a, d) else "callable_ref")
            require(st_lbl == r[f"{cr}_state"], f"Comparator state mismatch {r['gene']}/{cr}")
            st_cnt[st_lbl] += 1
        require(
            st_cnt["callable_ref"] == int(r["n_comparators_callable_ref"])
            and st_cnt["callable_alt"] == int(r["n_comparators_callable_alt"])
            and st_cnt["uncallable_low_depth"] == int(r["n_comparators_uncallable"]),
            f"Comparator state sum mismatch at {r['gene']}:{r['grcm39_pos1']}",
        )
        require((r["absent_in_all_v2_comparators"] == "yes") == (st_cnt["callable_alt"] == 0),
                f"absent_in_all_v2_comparators mismatch at {r['gene']}")
        b1_ok = blood_call_pred(*parse_ad(r["SRR36390777_alt_dp"]))
        b3_ok = any(blood_call_pred(*parse_ad(r[f"{br}_alt_dp"])) for br in ("SRR36390777", "SRR36390776", "SRR36390775"))
        require((r["in_blood1_any_alt"] == "yes") == b1_ok and (r["in_blood3_any_alt"] == "yes") == b3_ok,
                f"Blood flag mismatch in shared_d_alleles.tsv at {r['gene']}")
        # Verify D-side counts for ALL 6 Group D runs match ledger exactly when present in ledger!
        for dr in d6_runs:
            dr_ref = int(r[f"{dr}_ref_cq20"])
            dr_alt = int(r[f"{dr}_alt_cq20"])
            dr_dp = int(r[f"{dr}_dp_cq20"])
            require(dr_ref + dr_alt <= dr_dp and dr_dp > 0, f"Invalid D-side pileup counts at {r['gene']}/{dr}")
            require(abs((dr_alt / dr_dp) - float(r[f"{dr}_vaf_q20"])) < 0.0002, f"D-side VAF mismatch at {r['gene']}/{dr}")
            if (dr, k) in key_info_by_run:
                lr = key_info_by_run[(dr, k)]
                require(dr_ref == int(lr["ref_cq20"]) and dr_alt == int(lr["alt_cq20"]) and dr_dp == int(lr["dp_cq20"]),
                        f"D-side count mismatch between shared_d_alleles and ledger at {r['gene']}/{dr}")

    require(sd_keys == d5_calc, "shared_d_alleles.tsv D5 key set diverges from strict_raw_keys_ledger.tsv.gz!")
    require(sd_d6_keys == d6_calc, "shared_d_alleles.tsv in_all_6_d bit diverges from strict_raw_keys_ledger.tsv.gz!")

    # Verify exact 3 meanings of "absent" sensitivity counts!
    def all_zero_11(r: dict) -> bool:
        return all(parse_ad(r[f"{cr}_alt_dp"])[0] == 0 for cr in comp_runs)

    def min_dp_11(r: dict) -> int:
        return min(parse_ad(r[f"{cr}_alt_dp"])[1] for cr in comp_runs)

    no_call = [r for r in sd_rows if r["absent_in_all_v2_comparators"] == "yes"]
    no_call_any_low_alt = [r for r in no_call if not all_zero_11(r)]
    no_call_any_lt10 = [r for r in no_call if min_dp_11(r) < 10]
    all_call_no_alt = [r for r in sd_rows if int(r["n_comparators_callable_ref"]) == 11]
    d6_spl_10 = [r for r in sd_rows if r["in_all_6_d"] == "yes" and int(r["dist_to_splice_bp"]) > 20 and r["absent_in_all_v2_comparators"] == "yes" and min_dp_11(r) >= 10]
    d6_spl_20 = [r for r in d6_spl_10 if min_dp_11(r) >= 20]
    d6_spl_103 = [r for r in d6_spl_10 if min_dp_11(r) >= 103]

    require(len(no_call) == 263 and len(no_call_any_low_alt) == 213 and len(no_call_any_lt10) == 95,
            f"3-meanings absence counts mismatch: no_call={len(no_call)}, low_alt={len(no_call_any_low_alt)}, lt10={len(no_call_any_lt10)}")
    require(len(all_call_no_alt) == 168 and sum(all_zero_11(r) for r in all_call_no_alt) == 12,
            f"11-comparator callable_ref counts mismatch: {len(all_call_no_alt)}")
    require(
        len(d6_spl_10) == 120
        and len({r["gene"] for r in d6_spl_10}) == 104
        and len({r["grcm39_chr"] for r in d6_spl_10}) == 19
        and sum(r["sub6"] == "C>T" for r in d6_spl_10) == 106
        and sum(all_zero_11(r) for r in d6_spl_10) == 8,
        f"D6 splice>20 minDP10 counts mismatch: n={len(d6_spl_10)}",
    )
    require(len(d6_spl_20) == 91 and sum(all_zero_11(r) for r in d6_spl_20) == 2,
            f"D6 splice>20 minDP20 counts mismatch: n={len(d6_spl_20)}")
    d6_spl_103_zeros = [r for r in d6_spl_103 if all_zero_11(r)]
    require(
        len(d6_spl_103) == 37 and len(d6_spl_103_zeros) == 1
        and d6_spl_103_zeros[0]["gene"] == "Acly" and d6_spl_103_zeros[0]["aa_change"] == "A280T"
        and min_dp_11(d6_spl_103_zeros[0]) == 120,
        f"D6 splice>20 minDP103 Acly A280T check failed: n={len(d6_spl_103)}, zeros={len(d6_spl_103_zeros)}",
    )

    # Verify exact D5 vs D6 cascade counts & Hjurp/H13 sixth-run drop causes!
    d5_ct = sum(r["sub6"] == "C>T" for r in sd_rows)
    d5_spl = [r for r in sd_rows if int(r["dist_to_splice_bp"]) > 20]
    d5_spl_nocall = [r for r in d5_spl if r["absent_in_all_v2_comparators"] == "yes"]
    d6_rows = [r for r in sd_rows if r["in_all_6_d"] == "yes"]
    d6_ct = sum(r["sub6"] == "C>T" for r in d6_rows)
    d6_spl = [r for r in d6_rows if int(r["dist_to_splice_bp"]) > 20]
    d6_spl_nocall = [r for r in d6_spl if r["absent_in_all_v2_comparators"] == "yes"]
    d6_nocall = [r for r in d6_rows if r["absent_in_all_v2_comparators"] == "yes"]
    require(
        d5_ct == 241 and len(d5_spl) == 209 and len(d5_spl_nocall) == 193,
        f"D5 cascade mismatch: C>T={d5_ct}, spl>20={len(d5_spl)}, spl>20_nocall={len(d5_spl_nocall)}",
    )
    require(
        len(d6_rows) == 283 and d6_ct == 239 and len(d6_spl) == 207
        and len(d6_spl_nocall) == 192 and len(d6_nocall) == 262,
        f"D6 cascade mismatch: raw={len(d6_rows)}, C>T={d6_ct}, spl>20={len(d6_spl)}, spl>20_nocall={len(d6_spl_nocall)}, nocall={len(d6_nocall)}",
    )
    d5_minus_d6 = {r["gene"]: r for r in sd_rows if r["in_all_6_d"] == "no"}
    require(set(d5_minus_d6.keys()) == {"Hjurp", "H13"}, f"Unexpected D5-minus-D6 genes: {sorted(d5_minus_d6.keys())}")
    r_hj, r_h13 = d5_minus_d6["Hjurp"], d5_minus_d6["H13"]
    hj_a, hj_d = int(r_hj["SRR36390741_alt_cq20"]), int(r_hj["SRR36390741_dp_cq20"])
    h13_a, h13_d = int(r_h13["SRR36390741_alt_cq20"]), int(r_h13["SRR36390741_dp_cq20"])
    require(
        (hj_a, hj_d) == (109, 550) and (5 * hj_a < hj_d)
        and (h13_a, h13_d) == (7, 10) and (h13_d < 20),
        f"D5-minus-D6 SRR36390741 drop-cause mismatch: Hjurp={hj_a}/{hj_d}, H13={h13_a}/{h13_d}",
    )

    if cache is not None:
        cache["raw_gkeys_by_run"] = raw_gkeys_by_run

    return {
        "strict_raw_ledger_rows_reverified": len(ledger),
        "cos6_and_cos96_pairs_recomputed": cos_pairs_verified,
        "residual_disjoint_pairs_recomputed": len(res_rows),
        "b3_exact_intersections": {"raw": len(b3_raw), "post_blood3": len(b3_pb3), "final": len(b3_fin), "post_blood3_mgp_b6n": len(b3_pb3_mgp)},
        "b3_plus_mca205_exact_intersections": {"raw": len(b3m_raw), "post_blood3": len(b3m_pb3), "final": len(b3m_fin), "post_blood3_mgp_b6n": len(b3m_pb3_mgp)},
        "shared_d_sensitivity": {
            "D5_raw": 285, "D5_C_to_T": d5_ct, "D5_spl20": len(d5_spl), "D5_spl20_nocall": len(d5_spl_nocall),
            "D6_raw": 283, "D6_C_to_T": d6_ct, "D6_spl20": len(d6_spl), "D6_spl20_nocall": len(d6_spl_nocall),
            "no_comp_call_D5": 263, "no_comp_call_D6": len(d6_nocall), "callable_all11": 168,
            "D6_spl20_minDP10": 120, "D6_spl20_minDP20": 91, "D6_spl20_minDP103": 37,
            "D5_minus_D6_in_SRR36390741": {"Hjurp": "109/550 (<20% VAF)", "H13": "7/10 (<DP20)"},
        },
    }


def check_blinded_panels_and_458_matrix(base: pathlib.Path, cache: dict | None = None) -> dict:
    """Re-derive KL_shared_HC_SOMATIC_CLEANED rows in primary_panel_genotyping.tsv, ALL simultaneous
    callable dropout intersections in empirical_multirun_dropout_and_k_calibration.tsv, AND the exact
    dual-anchor K+L intersection directly from cleaned_kl_shared_458_matrix.tsv.gz."""
    m458 = read_tsv_gz_rows(base / "results" / "cleaned_kl_shared_458_matrix.tsv.gz")
    require(len(m458) == 458 * 20, f"Expected 9160 rows in cleaned_kl_shared_458_matrix.tsv.gz, got {len(m458)}")

    by_run_mid = {}
    ad_by_run_mid = {}
    mid_to_gkey = {}
    all_mids = set()
    for r in m458:
        run, mid = r["run_accession"], r["marker_id"]
        all_mids.add(mid)
        gkey = (r["chrom"], r["pos1"], r["ref"], r["alt"])
        require(mid_to_gkey.setdefault(mid, gkey) == gkey, f"Inconsistent genomic key in 458-matrix for {mid}")
        r20, a20, d20 = int(r["ref_cq20"]), int(r["alt_cq20"]), int(r["dp_cq20"])
        require(d20 == r20 + a20, f"458-matrix depth mismatch {run}/{mid}")
        call10 = (d20 >= 10)
        require(r["callable_d10"] == ("yes" if call10 else "no"),
                f"458-matrix callable_d10 label mismatch at {run}/{mid}: dp={d20}, label={r['callable_d10']}")
        v_ok = call10 and (20 * a20 >= d20)
        require(r["pos_k2"] == ("yes" if (v_ok and a20 >= 2) else "no"), f"458-matrix pos_k2 mismatch {run}/{mid}")
        require(r["pos_k3"] == ("yes" if (v_ok and a20 >= 3) else "no"), f"458-matrix pos_k3 mismatch {run}/{mid}")
        require(r["pos_k5"] == ("yes" if (v_ok and a20 >= 5) else "no"), f"458-matrix pos_k5 mismatch {run}/{mid}")
        by_run_mid[(run, mid)] = (call10, v_ok and a20 >= 2, v_ok and a20 >= 3, v_ok and a20 >= 5)
        ad_by_run_mid[(run, mid)] = (a20, d20)
    require(len(all_mids) == 458, f"Expected 458 unique markers in 458-matrix, got {len(all_mids)}")

    rows = {}
    with open(base / "results" / "primary_panel_genotyping.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows[(r["run_accession"], r["panel_subset"])] = r

    # Reconcile every run's KL_shared_HC_SOMATIC_CLEANED row against 458-matrix!
    all_runs = sorted({run for run, _ in by_run_mid})
    for run in all_runs:
        pr = rows[(run, "KL_shared_HC_SOMATIC_CLEANED")]
        c_d10 = sum(1 for m in all_mids if by_run_mid[(run, m)][0])
        c_k2 = sum(1 for m in all_mids if by_run_mid[(run, m)][1])
        c_k3 = sum(1 for m in all_mids if by_run_mid[(run, m)][2])
        c_k5 = sum(1 for m in all_mids if by_run_mid[(run, m)][3])
        require(
            int(pr["callable_d10_cq20"]) == c_d10 and int(pr["pos_k2_cq20_vaf05"]) == c_k2
            and int(pr["pos_k3_cq20_vaf05"]) == c_k3 and int(pr["pos_k5_cq20_vaf05"]) == c_k5,
            f"primary_panel_genotyping KL_shared_HC_SOMATIC_CLEANED mismatch vs 458-matrix for {run}",
        )

    # Dual MC38-L & MC38-K calibration + 0 non-A somatic sharing across all 15 primary non-A runs
    kl_l = rows[("ERR10322285", "KL_shared_HC_SOMATIC_CLEANED")]
    lp_l = rows[("ERR10322285", "L_private_HC_ALL_AUTOSOMAL")]
    kp_l = rows[("ERR10322285", "K_private_HC_ALL_AUTOSOMAL")]
    require(int(kl_l["pos_k3_cq20_vaf05"]) / int(kl_l["callable_d10_cq20"]) > 0.90, "ERR10322285 KL_shared calibration < 90%")
    require(int(lp_l["pos_k3_cq20_vaf05"]) / int(lp_l["callable_d10_cq20"]) > 0.85, "ERR10322285 L_private calibration < 85%")
    require(int(kp_l["pos_k3_cq20_vaf05"]) == 0, f"ERR10322285 K_private negative control nonzero: {kp_l['pos_k3_cq20_vaf05']}")

    kl_k = rows[("ERR10322281", "KL_shared_HC_SOMATIC_CLEANED")]
    kp_k = rows[("ERR10322281", "K_private_HC_ALL_AUTOSOMAL")]
    lp_k = rows[("ERR10322281", "L_private_HC_ALL_AUTOSOMAL")]
    require(int(kl_k["pos_k3_cq20_vaf05"]) / int(kl_k["callable_d10_cq20"]) > 0.88, "ERR10322281 KL_shared calibration < 88%")
    require(int(kp_k["pos_k3_cq20_vaf05"]) / int(kp_k["callable_d10_cq20"]) > 0.90, "ERR10322281 K_private calibration < 90%")
    lp_k_rate = int(lp_k["pos_k3_cq20_vaf05"]) / int(lp_k["callable_d10_cq20"])
    require(0.05 < lp_k_rate < 0.15, f"ERR10322281 L_private rate out of expected range: {lp_k_rate:.4f}")

    primary_non_a = (
        "SRR18268260", "SRR28047930", "SRR31370619", "SRR40703101", "SRR13061459", "SRR20283776",
        "SRR13594944", "SRR13594945", "SRR13594946", "SRR36390743", "SRR36390742", "SRR36390741",
        "SRR36390777", "SRR36390776", "SRR36390775",
    )
    for run in primary_non_a:
        for subset in ("KL_shared_HC_SOMATIC_CLEANED", "K_private_HC_ALL_AUTOSOMAL", "L_private_HC_ALL_AUTOSOMAL"):
            r = rows[(run, subset)]
            require(int(r["pos_k2_cq20_vaf05"]) == 0, f"Nonzero somatic k>=2 hit in {run}/{subset}: {r['pos_k2_cq20_vaf05']}")

    # Re-derive EVERY simultaneous callable dropout intersection row directly from 458-matrix!
    drop_rows = list(csv.DictReader(open(base / "results" / "empirical_multirun_dropout_and_k_calibration.tsv", encoding="utf-8"), delimiter="\t"))
    d5_sim = d6_sim = 0
    for dr in drop_rows:
        if dr["record_type"] != "empirical_multirun_dropout_intersection":
            continue
        anchor_run = "ERR10322285" if dr["panel_subset"].startswith("MC38L") else "ERR10322281"
        m_c = re.search(r"\(([^)]+)\)", dr["cohort_set"])
        require(m_c is not None, f"Cannot parse cohort runs in {dr['cohort_set']}")
        cruns = m_c.group(1).split(",")
        anchor_pos = [m for m in all_mids if by_run_mid[(anchor_run, m)][2]]
        sim_call = [m for m in anchor_pos if all(by_run_mid[(c, m)][0] for c in cruns)]
        any_k2 = sum(1 for m in sim_call if any(by_run_mid[(c, m)][1] for c in cruns))
        any_k3 = sum(1 for m in sim_call if any(by_run_mid[(c, m)][2] for c in cruns))
        any_k5 = sum(1 for m in sim_call if any(by_run_mid[(c, m)][3] for c in cruns))
        require(
            int(dr["n_anchor_positive_k3"]) == len(anchor_pos)
            and int(dr["n_simultaneously_callable_d10"]) == len(sim_call)
            and int(dr["n_positive_in_any_target_k2"]) == any_k2
            and int(dr["n_positive_in_any_target_k3"]) == any_k3
            and int(dr["n_positive_in_any_target_k5"]) == any_k5,
            f"Simultaneous dropout intersection mismatch vs 458-matrix for {dr['panel_subset']}/{dr['cohort_set']}",
        )
        if dr["panel_subset"] == "MC38L_k3_pos_KL_cleaned" and dr["cohort_set"].startswith("all_5_orig_D_runs"):
            d5_sim = len(sim_call)
        if dr["panel_subset"] == "MC38L_k3_pos_KL_cleaned" and dr["cohort_set"].startswith("all_6_D_runs"):
            d6_sim = len(sim_call)

    # Verify BOTH exact simultaneous callable intersections AND marginal lower bounds!
    d5_runs = ("SRR13594944", "SRR13594945", "SRR13594946", "SRR36390743", "SRR36390742")
    d6_runs = d5_runs + ("SRR36390741",)
    lb_5d = 394 - sum(458 - int(rows[(c, "KL_shared_HC_SOMATIC_CLEANED")]["callable_d10_cq20"]) for c in d5_runs)
    lb_6d = 394 - sum(458 - int(rows[(c, "KL_shared_HC_SOMATIC_CLEANED")]["callable_d10_cq20"]) for c in d6_runs)
    require(d5_sim == 364 and d6_sim == 359 and lb_5d == 234 and lb_6d == 203 and d5_sim >= lb_5d and d6_sim >= lb_6d,
            f"Dropout simultaneous vs marginal bound mismatch: d5={d5_sim} (lb={lb_5d}), d6={d6_sim} (lb={lb_6d})")

    # Dual-anchor K+L intersection check on cleaned_kl_shared_458_matrix.tsv.gz!
    k_pos_k3 = {m for m in all_mids if by_run_mid[("ERR10322281", m)][2]}
    l_pos_k3 = {m for m in all_mids if by_run_mid[("ERR10322285", m)][2]}
    both_kl = k_pos_k3 & l_pos_k3
    require(len(k_pos_k3) == 399 and len(l_pos_k3) == 394 and len(both_kl) == 385,
            f"Dual-anchor K+/L+/both mismatch: {len(k_pos_k3)}/{len(l_pos_k3)}/{len(both_kl)}")
    dual_d6 = {}
    for dp_thr, exp_n, exp_zero in ((10, 351, 295), (20, 324, 268), (103, 144, 103)):
        ids = {m for m in both_kl if all(ad_by_run_mid[(dr, m)][1] >= dp_thr for dr in d6_runs)}
        n_zero = sum(1 for m in ids if all(ad_by_run_mid[(dr, m)][0] == 0 for dr in d6_runs))
        n_qual = sum(1 for m in ids for dr in d6_runs if by_run_mid[(dr, m)][1])
        require(len(ids) == exp_n and n_zero == exp_zero and n_qual == 0,
                f"Dual-anchor D6 DP>={dp_thr} mismatch: n={len(ids)}, zero={n_zero}, qual={n_qual}")
        dual_d6[f"min_D_DP{dp_thr}"] = {"markers": len(ids), "literal_zero_alt": n_zero, "qualifying_d_cells": n_qual, "total_d_cells": len(ids) * 6}
    d6_ids_10 = {m for m in both_kl if all(ad_by_run_mid[(dr, m)][1] >= 10 for dr in d6_runs)}
    min_a_vaf = min(ad_by_run_mid[(ar, m)][0] / ad_by_run_mid[(ar, m)][1] for m in d6_ids_10 for ar in ("ERR10322281", "ERR10322285"))
    max_d_rec = max((ad_by_run_mid[(dr, m)][0] / ad_by_run_mid[(dr, m)][1], ad_by_run_mid[(dr, m)][0], ad_by_run_mid[(dr, m)][1], m, dr)
                    for m in d6_ids_10 for dr in d6_runs)
    require(abs(min_a_vaf - 0.0843373) < 1e-5, f"Dual-anchor min control VAF mismatch: {min_a_vaf:.7f}")
    require(max_d_rec[1:] == (4, 159, "M01263", "SRR36390741") and abs(max_d_rec[0] - 4 / 159) < 1e-9,
            f"Dual-anchor max D VAF mismatch: {max_d_rec}")

    strict_kl_overlap_n = strict_kl_overlap_zero = None
    if cache is not None and "raw_gkeys_by_run" in cache:
        rk_g = cache["raw_gkeys_by_run"]["ERR10322281"]
        rl_g = cache["raw_gkeys_by_run"]["ERR10322285"]
        hard = {m for m in d6_ids_10 if mid_to_gkey[m] in rk_g and mid_to_gkey[m] in rl_g}
        hard_zero = sum(1 for m in hard if all(ad_by_run_mid[(dr, m)][0] == 0 for dr in d6_runs))
        hard_qual = sum(1 for m in hard for dr in d6_runs if by_run_mid[(dr, m)][1])
        require(len(hard) == 67 and hard_zero == 50 and hard_qual == 0,
                f"Dual-anchor strict-coding overlap mismatch: n={len(hard)}, zero={hard_zero}, qual={hard_qual}")
        strict_kl_overlap_n, strict_kl_overlap_zero = len(hard), hard_zero
        cache["panel_458_ad"] = ad_by_run_mid
        cache["panel_458_gkey"] = mid_to_gkey

    return {
        "cleaned_kl_458_matrix_rows_verified": len(m458),
        "mc38l_5d_simultaneous_callable": d5_sim,
        "mc38l_6d_simultaneous_callable": d6_sim,
        "marginal_lower_bounds": {"5D": lb_5d, "6D": lb_6d},
        "dual_anchor_kl": {
            "K_pos": 399, "L_pos": 394, "both_pos": 385,
            "D6_strata": dual_d6,
            "min_control_vaf_pct": round(100.0 * min_a_vaf, 5),
            "max_d_vaf": f"{max_d_rec[1]}/{max_d_rec[2]} ({100.0 * max_d_rec[0]:.2f}%, {max_d_rec[3]} in {max_d_rec[4]})",
            "strict_coding_both_controls": {"markers": strict_kl_overlap_n, "literal_zero_alt": strict_kl_overlap_zero, "qualifying_d_calls": 0},
        },
    }


def check_passengers_and_bc_exceptions(base: pathlib.Path, cache: dict | None = None) -> dict:
    """Re-derive EVERY directional recovery fraction in lineage_disjoint_passenger_validation.tsv
    directly from lineage_disjoint_passenger_keys.tsv.gz and verify the 5 B-C exception 20-run audit."""
    pk_rows = read_tsv_gz_rows(base / "results" / "lineage_disjoint_passenger_keys.tsv.gz")
    require(len(pk_rows) >= 6000, f"Unexpected lineage_disjoint_passenger_keys.tsv.gz row count: {len(pk_rows)}")

    agg = collections.defaultdict(lambda: {
        "ref_strict": 0, "call_strict": 0, "shared_strict": 0, "chrs": set(),
        "excl_g": 0, "excl_p": 0, "excl_e": 0,
    })
    for r in pk_rows:
        r20, a20, o20, d20 = int(r["query_ref_cq20"]), int(r["query_alt_cq20"]), int(r["query_other_cq20"]), int(r["query_dp_cq20"])
        require(r20 + a20 + o20 == d20, f"Passenger key depth sum mismatch at {r['query_run']}/{r['gene']}")
        is_call = (d20 >= 10)
        is_pos = is_call and (a20 >= 3 and 20 * a20 >= d20)
        require(r["query_callable_d10"] == ("yes" if is_call else "no"), f"Passenger callable flag mismatch {r['query_run']}/{r['gene']}")
        require(r["query_called_k3_vaf05"] == ("yes" if is_pos else "no"), f"Passenger call flag mismatch {r['query_run']}/{r['gene']}")
        is_g = (r["excluded_germline_or_dbsnp"] == "yes")
        is_p = (r["excluded_paralog_or_panlineage"] == "yes")
        is_e = (r["excluded_a_to_g_editing"] == "yes")
        in_strict = (not is_g) and (not is_p) and (not is_e)
        require(r["in_strict_ref_set"] == ("yes" if in_strict else "no"), f"in_strict_ref_set mismatch {r['gene']}")

        key = (r["comparison_class"], r["query_run"], r["ref_run"])
        st = agg[key]
        if in_strict:
            st["ref_strict"] += 1
            if is_call:
                st["call_strict"] += 1
                if is_pos:
                    st["shared_strict"] += 1
                    st["chrs"].add(r["chrom"])
        elif is_pos:
            if is_g:
                st["excl_g"] += 1
            elif is_p:
                st["excl_p"] += 1
            elif is_e:
                st["excl_e"] += 1

    pv_rows = list(csv.DictReader(open(base / "results" / "lineage_disjoint_passenger_validation.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(pv_rows) == 73, f"Expected 73 directed rows in lineage_disjoint_passenger_validation.tsv, got {len(pv_rows)}")
    n_recip = 0
    for r in pv_rows:
        key = (r["comparison_class"], r["query_run"], r["ref_run"])
        require(key in agg, f"Missing passenger key ledger group for {key}")
        st = agg[key]
        require(
            int(r["ref_rare_passengers_total"]) == st["ref_strict"]
            and int(r["query_callable_d10_at_ref_sites"]) == st["call_strict"]
            and int(r["shared_rare_passengers_k3_vaf05"]) == st["shared_strict"]
            and int(r["n_distinct_non_driver_chrs_shared"]) == len(st["chrs"])
            and int(r["flagged_germline_or_dbsnp_excluded"]) == st["excl_g"]
            and int(r["flagged_paralog_or_panlineage_excluded"]) == st["excl_p"]
            and int(r["flagged_a_to_g_editing_excluded"]) == st["excl_e"],
            f"Passenger summary vs key-ledger mismatch for {key}: summary={r['shared_rare_passengers_k3_vaf05']}/{r['query_callable_d10_at_ref_sites']} vs ledger={st['shared_strict']}/{st['call_strict']}",
        )
        if st["call_strict"] > 0:
            require(abs((st["shared_strict"] / st["call_strict"]) - float(r["shared_rate"])) < 0.0002,
                    f"Passenger shared_rate mismatch for {key}")
        if r["comparison_class"] == "mca205_vs_mc38_b_reciprocal_validation":
            n_recip += 1
    require(n_recip == 3, f"Expected 3 reciprocal MCA205 -> MC38-B rows, got {n_recip}")

    # Verify all unique b_vs_c_common_trunk_test strict hit keys (5 keys x 20 runs = 100 rows) are dynamically audited!
    bc_hit_keys = {
        (r["gene"], r["tx_id"], int(r["tx_pos1"]), r["tx_ref"], r["tx_alt"])
        for r in pk_rows
        if r["comparison_class"] == "b_vs_c_common_trunk_test"
        and r["in_strict_ref_set"] == "yes"
        and r["query_called_k3_vaf05"] == "yes"
    }
    bc_rows = list(csv.DictReader(open(base / "results" / "bc_passenger_exceptions_20run_audit.tsv", encoding="utf-8"), delimiter="\t"))
    bc_audited_keys = {
        (r["gene"], r["tx_id"], int(r["tx_pos1"]), r["tx_ref"], r["tx_alt"])
        for r in bc_rows
    }
    require(len(bc_rows) == 100, f"Expected 100 rows in bc_passenger_exceptions_20run_audit.tsv, got {len(bc_rows)}")
    require(bc_audited_keys == bc_hit_keys,
            f"bc_passenger_exceptions_20run_audit.tsv key set {bc_audited_keys} != unique B-C strict hit keys {bc_hit_keys}")
    require({r["gene"] for r in bc_rows} == {"Hnrnpl", "Prl2c2", "Cherp", "Mt1", "Ergic3"},
            "Unexpected gene set in bc_passenger_exceptions_20run_audit.tsv")
    mt1_mca101 = next((r for r in bc_rows if r["gene"] == "Mt1" and r["run_accession"] == "SRR20283776"), None)
    require(mt1_mca101 is not None and mt1_mca101["alt_fwd"] == "116" and mt1_mca101["alt_rev"] == "1",
            f"Mt1 MCA101 116+/1- strand-bias record mismatch: {mt1_mca101}")
    ergic3_b1 = next((r for r in bc_rows if r["gene"] == "Ergic3" and r["run_accession"] == "SRR36390777"), None)
    require(ergic3_b1 is not None and int(ergic3_b1["alt_cq20"]) == 8 and int(ergic3_b1["dp_cq20"]) == 8,
            f"Ergic3 Blood1 8/8 (<10x) record mismatch: {ergic3_b1}")

    cross_assay_non_a = None
    if cache is not None and "panel_458_ad" in cache:
        pass_ad = {}
        for r in pk_rows:
            pass_ad[(r["query_run"], (r["chrom"], r["pos1"], r["ref"], r["alt"]))] = (int(r["query_alt_cq20"]), int(r["query_dp_cq20"]))
        a_controls = {"ERR10322281", "ERR10322285", "SRR31642099", "SRR25939993"}
        primary_non_a = {
            "SRR18268260", "SRR28047930", "SRR31370619", "SRR40703101", "SRR13061459", "SRR20283776",
            "SRR13594944", "SRR13594945", "SRR13594946", "SRR36390743", "SRR36390742", "SRR36390741",
            "SRR36390777", "SRR36390776", "SRR36390775",
        }
        overlaps = [
            (run, mid, ad, pass_ad[(run, cache["panel_458_gkey"][mid])])
            for (run, mid), ad in cache["panel_458_ad"].items()
            if run not in a_controls and (run, cache["panel_458_gkey"][mid]) in pass_ad
        ]
        n_prim = sum(1 for run, _, _, _ in overlaps if run in primary_non_a)
        n_panel_k2 = sum(1 for _, _, z, _ in overlaps if blood_call_pred(*z))
        n_pass_k2 = sum(1 for _, _, _, w in overlaps if blood_call_pred(*w))
        require(len(overlaps) == 175 and n_prim == 140 and n_panel_k2 == 0 and n_pass_k2 == 0,
                f"Cross-assay non-A overlap check failed: total={len(overlaps)}, prim={n_prim}, panel_k2={n_panel_k2}, pass_k2={n_pass_k2}")
        cross_assay_non_a = {"primary_non_a_overlaps": n_prim, "all_non_a_overlaps": len(overlaps), "panel_k2_hits": n_panel_k2, "passenger_k2_hits": n_pass_k2}

    return {
        "passenger_key_ledger_rows_verified": len(pk_rows),
        "directed_passenger_pairs_recomputed": len(pv_rows),
        "reciprocal_mca205_to_mc38b_pairs": n_recip,
        "bc_exception_audit_rows": len(bc_rows),
        "cross_assay_non_a_overlap": cross_assay_non_a,
    }


def check_v2_forensics_and_workflows(base: pathlib.Path) -> dict:
    # 1. Apc A217T forensic audit
    apc_rows = list(csv.DictReader(open(base / "results" / "apc_a217t_forensic_audit.tsv", encoding="utf-8"), delimiter="\t"))
    mca_sum = next((r for r in apc_rows if r["record_type"] == "run_summary" and r["run_accession"] == "SRR18268260"), None)
    require(mca_sum is not None and int(mca_sum["alt_cq20_fragments"]) == 2 and int(mca_sum["alt_unique_fragments"]) == 1,
            f"SRR18268260 Apc A217T single-template audit mismatch: {mca_sum}")
    d2_r3 = next((r for r in apc_rows if r["record_type"] == "run_summary" and r["run_accession"] == "SRR36390741"), None)
    require(d2_r3 is not None and int(d2_r3["alt_cq20_fragments"]) == 1 and int(d2_r3["gapped_rescued_alt_cq20"]) == 1,
            f"SRR36390741 Apc A217T ungapped=1/gapped-rescued=1 reconciliation mismatch: {d2_r3}")
    # Verify only 1/3 MC38-B runs has DP >= 10 at Apc A217T (depths 1, 24, 6)
    b_apc_dps = {r["run_accession"]: int(r["dp_cq20_fragments"]) for r in apc_rows
                 if r["record_type"] == "run_summary" and r["run_accession"] in ("SRR28047930", "SRR31370619", "SRR40703101")}
    require(b_apc_dps == {"SRR28047930": 1, "SRR31370619": 24, "SRR40703101": 6}, f"MC38-B Apc A217T depths mismatch: {b_apc_dps}")

    # 2. Driver vs spectrum join + Q186* circApc reconciliation
    dj_rows = list(csv.DictReader(open(base / "results" / "driver_spectrum_join_and_q186_reconciliation.tsv", encoding="utf-8"), delimiter="\t"))
    core_iso_7 = {(r["gene"], r["locus_label"]) for r in dj_rows if r["audit_block"] == "driver_vs_spectrum_join" and r["in_5d_iso_cds_core"] == "yes"}
    core_spl_5 = {(r["gene"], r["locus_label"]) for r in dj_rows if r["audit_block"] == "driver_vs_spectrum_join" and r["in_5d_iso_cds_plus_splice_gt20"] == "yes"}
    require(len(core_iso_7) == 7 and len(core_spl_5) == 5, f"Focal D core counts mismatch: iso={len(core_iso_7)}, spl={len(core_spl_5)}")
    q186_d2 = next((r for r in dj_rows if r["audit_block"] == "q186x_fragment_reconciliation" and r["run_accession"] == "SRR36390743"), None)
    require(q186_d2 is not None and "circApc_backsplice_tx1335_to_tx843_excluded=2" in q186_d2["exclusion_or_reconciliation_detail"],
            f"Missing SRR36390743 circApc 2-fragment reconciliation: {q186_d2}")

    # 3. Workflow crosswalk & 44 variant.compare_callsets outcomes + conservative second_evidence_mask (38/44 vs 6/44)!
    cw_rows = list(csv.DictReader(open(base / "results" / "workflow_crosswalk_audit.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(cw_rows) >= 1300, f"Unexpected crosswalk row count: {len(cw_rows)}")
    vc_rows = list(csv.DictReader(open(base / "results" / "variant_compare_24_outcomes.tsv", encoding="utf-8"), delimiter="\t"))
    core24 = [r for r in vc_rows if r["pair_tier"] == "core_24"]
    require(len(core24) == 24 and len(vc_rows) == 44 and all(r["execution_status"] == "executed_live" for r in vc_rows),
            f"Expected 24 core / 44 total outcomes all executed_live, got core={len(core24)}, total={len(vc_rows)}")
    n_full_mask = n_low_mask = 0
    for r in vc_rows:
        depths = [int(s) for side in ("left", "right") for s in re.findall(r"/(\d+)\(", r[side + "_locus_depths_and_states"])]
        require(bool(depths), f"Missing depth annotations in variant_compare {r['pair_id']}/{r['block_id']}")
        min_dp = min(depths)
        require(int(r["min_locus_dp_across_pair"]) == min_dp,
                f"min_locus_dp_across_pair mismatch in {r['pair_id']}/{r['block_id']}: {r['min_locus_dp_across_pair']} vs {min_dp}")
        exp_mask = "fully_callable_both_d10" if min_dp >= 10 else "insufficient_depth_below_d10"
        require(r["second_evidence_mask"] == exp_mask,
                f"Conservative depth mask violation in {r['pair_id']}/{r['block_id']} (min_dp={min_dp}): got {r['second_evidence_mask']}, expected {exp_mask}")
        if exp_mask == "fully_callable_both_d10":
            n_full_mask += 1
        else:
            n_low_mask += 1
        if r["pair_id"] == "D1_rep1_vs_D2_rep1" and r["block_id"] in ("Apc_Q186X_A217T", "Apc_S841N"):
            require(r["missingness_audit_flag"] == "low_depth_alt_present_left_D1_rep1",
                    f"Missing low_depth_alt_present flag on {r['pair_id']}/{r['block_id']}")
    require(n_full_mask == 38 and n_low_mask == 6, f"Expected 38/44 fully callable & 6/44 low-depth, got {n_full_mask}/{n_low_mask}")

    # 4. ALL_TX audit: honest descriptive K-WES statuses + 13 uncertain_unannotated + SRR27318396 M05674 anomaly!
    atx_rows = list(csv.DictReader(open(base / "results" / "all_tx_residual_hits_audit.tsv", encoding="utf-8"), delimiter="\t"))
    m2054 = next((r for r in atx_rows if r["record_type"] == "marker_detail" and r["marker_id"] == "M02054"), None)
    require(m2054 is not None and m2054["blastn_offtarget_le2_genes"] == "1:Tmem267" and m2054["root_cause_class"] == "repeat_or_paralog_nearmatch_artifact",
            f"BLASTn join failed on M02054 Gm7120: {m2054}")
    det_rows = [r for r in atx_rows if r["record_type"] == "marker_detail"]
    require(len(det_rows) == 114, f"Expected 114 marker_detail rows in all_tx_residual_hits_audit.tsv, got {len(det_rows)}")
    require(not any("missed_in_single_wes" in r["root_cause_class"] or "WES_miss" in r["root_cause_class"] for r in det_rows),
            "Unconfirmed WES_miss label remains in all_tx_residual_hits_audit.tsv")
    n_k_unconf = sum(1 for r in det_rows if r["root_cause_class"] == "absent_from_published_k_wes_list_dna_unconfirmed")
    n_l_unconf = sum(1 for r in det_rows if r["root_cause_class"] == "absent_from_published_l_wes_list_dna_unconfirmed")
    n_uncert = sum(1 for r in det_rows if r["root_cause_class"].startswith("uncertain_unannotated"))
    require(n_k_unconf == 64 and n_l_unconf == 2 and n_uncert == 13,
            f"ALL_TX class counts mismatch: k_unconf={n_k_unconf}, l_unconf={n_l_unconf}, uncertain_unannotated={n_uncert}")
    m5674 = next((r for r in atx_rows if r["record_type"] == "blinded_screen_hc_anomaly" and r["marker_id"] == "M05674"), None)
    require(m5674 is not None and m5674["gene"] == "Spp1" and "SRR27318396(Blinded_Screen_Other_MC38):15/57" in m5674["positive_runs_detail"],
            f"Missing SRR27318396 M05674 blinded_screen_hc_anomaly record: {m5674}")

    # 5. Double-ALT consistency + explicit SRR28047930 1/984 record
    da_rows = list(csv.DictReader(open(base / "results" / "double_alt_and_phasing_audit.tsv", encoding="utf-8"), delimiter="\t"))
    srr280_da = None
    for r in da_rows:
        if int(r["aa_cq20"]) == 0:
            require(int(r["unique_aa_templates_cq20"]) == 0,
                    f"Nonzero unique_aa_templates_cq20 when aa_cq20==0 in {r['run_accession']}/{r['locus_pair']}")
        if r["audit_block"] == "unselected_double_alt_rescan" and r["run_accession"] == "SRR28047930" and r["locus_pair"] == "Trp53_G242V_R245L":
            srr280_da = r
    require(srr280_da is not None and int(srr280_da["aa_cq20"]) == 1 and int(srr280_da["spanning_fragments_q0"]) == 984,
            f"Missing SRR28047930 Trp53 double-ALT 1/984 record: {srr280_da}")

    # 6. Lixiviant workflows summary & alignment benchmark
    wf_rows = list(csv.DictReader(open(base / "results" / "lixiviant_workflows_summary.tsv", encoding="utf-8"), delimiter="\t"))
    live_wf = [r for r in wf_rows if r["execution_status"] == "executed_live"]
    require(len(live_wf) >= 8 and all(r["execution_status"] == r["execution_status"].lower() for r in wf_rows),
            "Workflow summary status hygiene failed")
    al_rows = list(csv.DictReader(open(base / "results" / "independent_alignment_benchmark.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(al_rows) == 180, f"Expected 180 independent_alignment_benchmark rows, got {len(al_rows)}")

    return {
        "iso_cds_5d_focal_drivers": len(core_iso_7),
        "splice_gt20_5d_focal_drivers": len(core_spl_5),
        "variant_compare_callable_mask": {"fully_callable_both_d10": n_full_mask, "insufficient_depth_below_d10": n_low_mask},
        "all_tx_uncertain_unannotated": n_uncert,
        "srr27318396_hc_anomaly_audited": "M05674:Spp1:15/57",
        "lixiviant_workflows_live": len(live_wf),
    }


def check_build_and_published_arithmetic(base: pathlib.Path) -> dict:
    j = json.loads((base / "results" / "build_audit_and_published_checks.json").read_text(encoding="utf-8"))
    pa = j["published_arithmetic_checks"]
    require(sum(pa["assigned_counts"].values()) == 126, "126-study sum mismatch")
    require(pa["census_assignable"] + pa["census_unassigned"] == 734, "734-census sum mismatch")
    lo_b, hi_b = pa["fourth_tumor_census_bounds_fraction"]
    require(abs(lo_b - 2 / 734) < 1e-5 and abs(hi_b - 189 / 734) < 1e-5, "2/734..189/734 bound mismatch")
    tt = pa["group_d_n2_outcomes_rule_n_gt_0_and_2p_ge_n"]
    for c1 in ("P", "N", "U"):
        for c2 in ("P", "N", "U"):
            p_cnt = (1 if c1 == "P" else 0) + (1 if c2 == "P" else 0)
            n_cnt = (1 if c1 != "U" else 0) + (1 if c2 != "U" else 0)
            expected = ["UNTESTED"] if n_cnt == 0 else (["HIT"] if (2 * p_cnt >= n_cnt and p_cnt > 0) else ["MISS"])
            require(tt[f"{c1}_{c2}"] == expected, f"Group D n=2 rule mismatch for {c1}_{c2}")
    ba = j["gencode_m23_vs_m36_build_audit"]
    require(ba["shared_base_transcript_ids"] == 65505 and ba["exact_full_mrna_identical"] == 65005, "M23 vs M36 build audit count mismatch")
    return {"m23_m36_exact_frac": round(ba["exact_full_mrna_identical"] / ba["shared_base_transcript_ids"], 4)}


def check_comparative_integration(base: pathlib.Path) -> dict:
    """Independently verify ALL 5 comparative TSVs + analytical Binomial KL (d>=180) and Beta-Binomial
    conditional Markov (0.89947933 < 0.95) power bounds from first principles."""
    panel_genes = list(csv.DictReader(open(base / "inputs" / "independent_intestinal_expression_panel.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(panel_genes) == 42 and all(g["panel_origin"] == "literature_curated_fixed_panel" for g in panel_genes), "Expression panel check failed")

    expr_rows = list(csv.DictReader(open(base / "results" / "intestinal_expression_scores.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(expr_rows) == 49, f"Expected 49 expression rows, got {len(expr_rows)}")
    n_ind = sum(1 for r in expr_rows if r["row_granularity"] == "individual_run")
    n_agg = sum(1 for r in expr_rows if r["row_granularity"] == "cohort_aggregate")
    require(n_ind == 47 and n_agg == 2, f"Expected 47 individual + 2 cohort_aggregate, got {n_ind}/{n_agg}")
    d1_vals = [float(r["core_epi6_mean_pctHK"]) for r in expr_rows if r["cohort_group"] == "GroupD_GSE165889_NTC_Tumor"]
    d2_vals = [float(r["core_epi6_mean_pctHK"]) for r in expr_rows if r["cohort_group"] == "GroupD_GSE313112_Vehicle_Tumor"]
    nond_vals = [float(r["core_epi6_mean_pctHK"]) for r in expr_rows if r["cohort_group"] == "NonD_MC38_GSE93017_InVivo_Tumor"]
    require(25.0 <= sum(d1_vals) / len(d1_vals) <= 31.0 and 24.0 <= sum(d2_vals) / len(d2_vals) <= 31.0 and sum(nond_vals) / len(nond_vals) < 0.2,
            "Core epithelial %HK separation failed")

    ab_rows = {r["contrast_or_locus"]: r for r in csv.DictReader(open(base / "results" / "ab_mouse_of_origin_audit.tsv", encoding="utf-8"), delimiter="\t")}
    require(len(ab_rows) == 28, f"Expected 28 ab_mouse_of_origin_audit rows, got {len(ab_rows)}")
    r_all = ab_rows["MC38_K_vs_MC38_L_all_autosomal_SNVs"]
    require(r_all["schrors_estimated_ploidy_k"] == "~2" and r_all["schrors_estimated_ploidy_l"] == "~5" and r_all["pct_k_cn_eq1"] == "54.8",
            "Ploidy/CN=1 split mismatch in ab_mouse_of_origin_audit.tsv")
    require("0.595166" in ab_rows["A_Kerafast_vs_A_Leiden_coding_germline"]["key_audit_interpretation"], "Missing Fisher p=0.595166")

    # DNA mixture + 144-row grid + 16 BB limits + 5 analytical/example power bounds (total 210 rows)!
    mix_rows = list(csv.DictReader(open(base / "results" / "dna_mixture_and_power_bounds.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(mix_rows) == 210, f"Expected 210 dna_mixture_and_power_bounds rows, got {len(mix_rows)}")
    grid_checked = bb_checked = ana_checked = 0
    for r in mix_rows:
        blk = r["analysis_block"]
        q_val = float(r["true_vaf_q"])
        if blk == "dna_mixture_identifiability":
            f_v, c_v, a_v, b_v = float(r["tumor_purity_f"]), float(r["tumor_total_cn_C"]), float(r["tumor_alt_copies_a"]), float(r["host_diploid_alt_b"])
            q_calc = (f_v * a_v + (1.0 - f_v) * b_v) / (f_v * c_v + 2.0 * (1.0 - f_v))
            require(abs(q_calc - q_val) < 1e-5, f"DNA mixture mismatch in {r['scenario_id']}")
        elif blk == "rna_equation_breakdown":
            f_v, c_v, a_v, b_v = float(r["tumor_purity_f"]), float(r["tumor_total_cn_C"]), float(r["tumor_alt_copies_a"]), float(r["host_diploid_alt_b"])
            rr = float(r["rna_host_to_tumor_expr_ratio"])
            q_calc = (f_v * a_v + (1.0 - f_v) * rr * b_v) / (f_v * c_v + (1.0 - f_v) * rr * 2.0)
            require(abs(q_calc - q_val) < 1e-5, f"RNA mixture mismatch in {r['scenario_id']}")
        elif blk == "combined_rule_power_grid":
            d = int(r["depth_d"])
            k = int(r["min_alt_k"])
            rho = float(r["overdispersion_rho"])
            eff_k = max(k, math.ceil(d / 20))
            require(eff_k == int(r["effective_min_alt_5pct_rule"]), f"Effective k mismatch in {r['scenario_id']}")
            p_cnt = betabinom_tail_ge(d, q_val, rho, k)
            p_comb = betabinom_tail_ge(d, q_val, rho, eff_k)
            require(abs(p_cnt - float(r["power_count_only"])) < 1e-4, f"Count-only power mismatch in {r['scenario_id']}")
            require(abs(p_comb - float(r["power_combined_5pct_rule"])) < 1e-4, f"Combined power mismatch in {r['scenario_id']}")
            lim_calc = beta_sf_at_005(q_val, rho)
            require(abs(lim_calc - float(r["asymptotic_power_limit_5pct_rule"])) < 2e-4,
                    f"Asymptotic limit mismatch in {r['scenario_id']}")
            grid_checked += 1
        elif blk == "overdispersed_betabinom_sensitivity":
            rho = float(r["overdispersion_rho"])
            lim_calc = beta_sf_at_005(q_val, rho)
            require(abs(lim_calc - float(r["asymptotic_power_limit_5pct_rule"])) < 2e-4,
                    f"BB asymptotic limit mismatch in {r['scenario_id']}")
            bb_checked += 1
        elif blk == "analytical_power_bounds":
            if r["scenario_id"] == "binomial_q0.10_k2_vaf05_kl_tail_bound":
                kl = 0.05 * math.log(0.5) + 0.95 * math.log(0.95 / 0.90)
                stop_d = math.ceil(math.log(20.0) / kl)
                require(stop_d == 180 and int(r["depth_d"]) == 180 and math.exp(-stop_d * kl) <= 0.05,
                        "Binomial KL lower-tail stop_d=180 check failed")
                pows = {d: binom_tail_ge(d, 0.10, max(2, (d + 19) // 20)) for d in range(1, stop_d)}
                first_pass = min(d for d, x in pows.items() if x >= 0.95)
                sustained_pass = max(d for d, x in pows.items() if x < 0.95) + 1
                require(first_pass == 76 and sustained_pass == 103
                        and int(r["min_d_95pct_combined_5pct_first"]) == 76
                        and int(r["min_d_95pct_combined_5pct_sustained"]) == 103,
                        f"Binomial enumerated crossing check failed: first={first_pass}, sustained={sustained_pass}")
                ana_checked += 1
            elif r["scenario_id"] == "betabinom_q0.10_rho0.05_all_depth_markov_bound":
                lim = 1.0 - ibeta_small(1.9, 17.1, 0.05)
                markov = lim + 2.0 * ibeta_small(2.9, 17.1, 0.05)
                require(markov < 0.95 and abs(lim - 0.74557752) < 1e-6 and abs(markov - 0.89947933) < 1e-6,
                        f"Beta-Binomial Markov bound failed: lim={lim:.8f}, markov={markov:.8f}")
                require(abs(lim - float(r["asymptotic_power_limit_5pct_rule"])) < 1e-6
                        and abs(markov - float(r["power_combined_5pct_rule"])) < 1e-6,
                        "Beta-Binomial Markov table values mismatch")
                ana_checked += 1
            elif r["scenario_id"] == "betabinom_q0.10_rho0.05_k2_d40_finite_peak":
                p40 = betabinom_tail_ge(40, 0.10, 0.05, 2)
                lim = 1.0 - ibeta_small(1.9, 17.1, 0.05)
                require(abs(p40 - 0.753557266) < 1e-7 and p40 > lim and abs(p40 - float(r["power_combined_5pct_rule"])) < 1e-6,
                        f"Beta-Binomial d=40 finite peak check failed: p40={p40:.9f}")
                ana_checked += 1
            elif r["scenario_id"] == "binomial_q0.10_k2_d120_nonmonotone_step_pre":
                p120 = binom_tail_ge(120, 0.10, 6)
                require(abs(p120 - 0.983959666) < 1e-7 and abs(p120 - float(r["power_combined_5pct_rule"])) < 1e-6,
                        f"Binomial d=120 non-monotonic pre-step check failed: p120={p120:.9f}")
                ana_checked += 1
            elif r["scenario_id"] == "binomial_q0.10_k2_d121_nonmonotone_step_dip":
                p120 = binom_tail_ge(120, 0.10, 6)
                p121 = binom_tail_ge(121, 0.10, 7)
                require(abs(p121 - 0.963983690) < 1e-7 and 0.95 <= p121 < p120 and abs(p121 - float(r["power_combined_5pct_rule"])) < 1e-6,
                        f"Binomial d=121 non-monotonic dip check failed: p120={p120:.9f}, p121={p121:.9f}")
                ana_checked += 1
    require(grid_checked == 144 and bb_checked == 16 and ana_checked == 5,
            f"Power counts mismatch: grid={grid_checked}, bb={bb_checked}, ana={ana_checked}")

    # Literature pooling & B-arm sum rule even when added_B == 0
    lit_rows = list(csv.DictReader(open(base / "results" / "literature_pooling_and_provenance_audit.tsv", encoding="utf-8"), delimiter="\t"))
    require(len(lit_rows) == 41, f"Expected 41 literature_pooling_and_provenance_audit rows, got {len(lit_rows)}")
    t90_df61 = 1.670219484
    tost_checked = infeas_checked = feas_checked = 0
    for r in lit_rows:
        sec = r["audit_section"]
        if sec == "tost_hypothetical_variance_sensitivity":
            n_a, n_b = int(r["n_labs_or_items_A"]), int(r["n_labs_or_items_B"])
            diff = float(r["diff_A_minus_B"])
            sd_tok = [tok for tok in r["param_assumption"].split(",") if "pooled_SD=" in tok][0]
            sd_val = float(sd_tok.split("=")[1].replace("pp", "").strip())
            se = sd_val * math.sqrt(1.0 / n_a + 1.0 / n_b)
            lo90, hi90 = diff - t90_df61 * se, diff + t90_df61 * se
            require(abs(lo90 - float(r["ci90_low"])) < 0.03 and abs(hi90 - float(r["ci90_high"])) < 0.03,
                    f"TOST 90% CI mismatch in {r['record_id']}")
            tost_checked += 1
        elif sec in ("nested_set_feasibility_audit", "nested_set_feasible_splits"):
            n_a_add, n_b_add = int(r["n_labs_or_items_A"]), int(r["n_labs_or_items_B"])
            require(n_a_add + n_b_add == 82, f"82-lab sum mismatch in {r['record_id']}")
            n_a_main, n_b_main = 107 - n_a_add, 38 - n_b_add
            require(n_a_main + n_b_main == 63, f"Main 63-lab sum mismatch in {r['record_id']}")
            res_a = (107.0 * 55.0) - (n_a_main * 57.0 + n_a_add * float(r["mean_or_rate_A"]))
            require(abs(res_a - float(r["residual_sum_A"])) < 0.5, f"A-arm sum residual mismatch in {r['record_id']}")
            if n_b_add == 0:
                res_b_calc = (38.0 * 50.0) - (n_b_main * 52.0)
                require(abs(res_b_calc - float(r["residual_sum_B"])) < 1e-6 and abs(res_b_calc - (-76.0)) < 1e-6,
                        f"B-arm sum residual mismatch when added_B==0 in {r['record_id']}")
                require("50.4%" in r["param_assumption"] and abs(((37.0 * 51.6 + 6.0) / 38.0) - 50.4) < 1e-9,
                        f"Missing whole-percent rounding qualification in {r['record_id']}")
                infeas_checked += 1
            else:
                res_b_calc = (38.0 * 50.0) - (n_b_main * 52.0 + n_b_add * float(r["mean_or_rate_B"]))
                require(abs(res_b_calc - float(r["residual_sum_B"])) < 0.5 and abs(float(r["residual_sum_B"])) < 1e-6,
                        f"Feasible B-arm sum residual nonzero in {r['record_id']}")
                feas_checked += 1
    require(tost_checked == 15 and infeas_checked == 1 and feas_checked == 5,
            f"Literature audit counts mismatch: tost={tost_checked}, infeas={infeas_checked}, feas={feas_checked}")

    cits = json.loads((base / "results" / "citations_verified.json").read_text(encoding="utf-8"))
    records = cits.get("citations", cits if isinstance(cits, list) else [])
    require(len(records) == 23, f"Expected 23 live-verified citations, got {len(records)}")

    return {
        "combined_power_grid_verified": grid_checked,
        "betabinom_limits_verified": bb_checked,
        "analytical_kl_peak_step_markov_verified": ana_checked,
        "tost_rows_verified": tost_checked,
        "b_arm_infeasible_zero_added_checked": infeas_checked,
        "nested_feasible_splits_verified": feas_checked,
    }


def run_all_checks(base: pathlib.Path) -> dict:
    t0 = time.perf_counter()
    cache = {}
    m = check_manifest(base)
    r_reads = check_primary_read_slices_and_drivers(base)
    r_ledger = check_strict_raw_ledger_spectra_and_shared_d(base, cache)
    r_panel = check_blinded_panels_and_458_matrix(base, cache)
    r_pass = check_passengers_and_bc_exceptions(base, cache)
    r_for = check_v2_forensics_and_workflows(base)
    r_pub = check_build_and_published_arithmetic(base)
    r_comp = check_comparative_integration(base)
    dt = round(time.perf_counter() - t0, 3)
    return {
        "status": "pass",
        "conjecture": 290,
        "version": "v2_closeout",
        "elapsed_seconds": dt,
        "manifest_files": len(m["files"]),
        "primary_reads_and_drivers": r_reads,
        "strict_raw_ledger_and_spectra": r_ledger,
        "blinded_panels_and_458_matrix": r_panel,
        "passengers_and_bc_exceptions": r_pass,
        "forensics_and_workflows": r_for,
        "build_and_published": r_pub,
        "comparative_integration": r_comp,
    }


def _rehash_file_in_temp(td: pathlib.Path, rel: str) -> None:
    fp = td / rel
    dig, sz, _ = sha256_file(fp)
    mpath = td / "sha256_manifest.json"
    man = json.loads(mpath.read_text(encoding="utf-8"))
    man["files"][rel]["sha256"] = dig
    man["files"][rel]["bytes"] = sz
    mpath.write_bytes((json.dumps(man, indent=2) + "\n").encode("utf-8"))
    tpath = td / "manifest.tsv"
    trows = list(csv.DictReader(open(tpath, encoding="utf-8"), delimiter="\t"))
    for tr in trows:
        if tr["relative_path"] == rel:
            tr["sha256"] = dig
            tr["bytes"] = str(sz)
    with open(tpath, "w", encoding="utf-8", newline="\n") as out:
        w = csv.DictWriter(out, fieldnames=list(trows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(trows)


def _rewrite_tsv(fp: pathlib.Path, rows: list[dict], fnames: list[str]) -> None:
    with open(fp, "w", encoding="utf-8", newline="\n") as out:
        w = csv.DictWriter(out, fieldnames=fnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _rewrite_tsv_gz(fp: pathlib.Path, rows: list[dict], fnames: list[str]) -> None:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fnames, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    fp.write_bytes(gzip.compress(buf.getvalue().encode("utf-8"), compresslevel=9, mtime=0))


def run_self_test(base: pathlib.Path) -> None:
    """12-mutation negative test suite (7 integrity + 5 rehashed disposable-fixture semantic faults)
    ensuring every invariant deterministically rejects corruption under python -I -O."""
    mutations = [
        ("missing_manifest_file", False),
        ("extra_untracked_file", False),
        ("corrupted_sha256", False),
        ("crlf_contamination", False),
        ("mutated_read_quality_and_allele", True),
        ("global_read_id_collision_injection", True),
        ("b_arm_sum_corruption_when_added_b_zero", True),
        ("semantic_changed_d_membership_bit", True),
        ("semantic_swapped_callability_label", True),
        ("semantic_blood_threshold_boundary", True),
        ("semantic_missing_passenger_query_hit", True),
        ("semantic_low_depth_0_of_9_mislabeled_callable", True),
    ]
    passed = 0
    for name, expect_non_hash in mutations:
        with tempfile.TemporaryDirectory() as tmp:
            td = pathlib.Path(tmp) / "sanitized"
            shutil.copytree(base, td)
            if name == "missing_manifest_file":
                (td / "inputs" / "mgp_b6n_crossgroup_snps.tsv").unlink()
            elif name == "extra_untracked_file":
                (td / "results" / "rogue_extra.tsv").write_text("x\n", encoding="utf-8")
            elif name == "corrupted_sha256":
                fp = td / "inputs" / "blinded_marker_panel_summary.tsv"
                fp.write_bytes(fp.read_bytes() + b" ")
            elif name == "crlf_contamination":
                fp = td / "results" / "lixiviant_workflows_summary.tsv"
                fp.write_bytes(fp.read_bytes().replace(b"\n", b"\r\n"))
            elif name == "mutated_read_quality_and_allele":
                fp = td / "inputs" / "frozen_locus_reads.tsv"
                rows = list(csv.DictReader(open(fp, encoding="utf-8"), delimiter="\t"))
                for r in rows:
                    if r["locus_id"] == "Apc_W551X" and r["run_accession"] == "SRR13594944":
                        r["qual"] = "+" * len(r["qual"])
                _rewrite_tsv(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "inputs/frozen_locus_reads.tsv")
            elif name == "global_read_id_collision_injection":
                fp = td / "inputs" / "frozen_locus_reads.tsv"
                rows = list(csv.DictReader(open(fp, encoding="utf-8"), delimiter="\t"))
                r0 = rows[0]
                for r in rows[1:]:
                    if r["run_accession"] == r0["run_accession"] and r["locus_id"] != r0["locus_id"] and r["seq"] != r0["seq"]:
                        r["read_id"] = r0["read_id"]
                        r["mate"] = r0["mate"]
                        break
                _rewrite_tsv(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "inputs/frozen_locus_reads.tsv")
            elif name == "b_arm_sum_corruption_when_added_b_zero":
                fp = td / "results" / "literature_pooling_and_provenance_audit.tsv"
                rows = list(csv.DictReader(open(fp, encoding="utf-8"), delimiter="\t"))
                for r in rows:
                    if r["record_id"] == "infeasible_boundary_main_25A_38B":
                        r["residual_sum_B"] = "0.0"
                _rewrite_tsv(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "results/literature_pooling_and_provenance_audit.tsv")
            elif name == "semantic_changed_d_membership_bit":
                fp = td / "results" / "shared_d_alleles.tsv"
                rows = list(csv.DictReader(open(fp, encoding="utf-8"), delimiter="\t"))
                for r in rows:
                    if r["in_all_6_d"] == "yes":
                        r["in_all_6_d"] = "no"
                        break
                _rewrite_tsv(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "results/shared_d_alleles.tsv")
            elif name == "semantic_swapped_callability_label":
                fp = td / "results" / "cleaned_kl_shared_458_matrix.tsv.gz"
                rows = read_tsv_gz_rows(fp)
                rows[0]["callable_d10"] = "no" if rows[0]["callable_d10"] == "yes" else "yes"
                _rewrite_tsv_gz(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "results/cleaned_kl_shared_458_matrix.tsv.gz")
            elif name == "semantic_blood_threshold_boundary":
                fp = td / "results" / "strict_raw_keys_ledger.tsv.gz"
                rows = read_tsv_gz_rows(fp)
                # Inject a 2/41 (4.88% FAIL) boundary blood1 record marked removed='yes'
                rows[0]["blood1_alt_dp"] = "2/41"
                rows[0]["blood1_removed"] = "yes"
                rows[0]["survives_blood1"] = "no"
                _rewrite_tsv_gz(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "results/strict_raw_keys_ledger.tsv.gz")
            elif name == "semantic_missing_passenger_query_hit":
                fp = td / "results" / "lineage_disjoint_passenger_keys.tsv.gz"
                rows = read_tsv_gz_rows(fp)
                for r in rows:
                    if r["in_strict_ref_set"] == "yes" and r["query_called_k3_vaf05"] == "yes":
                        r["query_ref_cq20"] = str(int(r["query_ref_cq20"]) + int(r["query_alt_cq20"]))
                        r["query_alt_cq20"] = "0"
                        r["query_called_k3_vaf05"] = "no"
                        break
                _rewrite_tsv_gz(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "results/lineage_disjoint_passenger_keys.tsv.gz")
            elif name == "semantic_low_depth_0_of_9_mislabeled_callable":
                fp = td / "results" / "variant_compare_24_outcomes.tsv"
                rows = list(csv.DictReader(open(fp, encoding="utf-8"), delimiter="\t"))
                for r in rows:
                    if r["pair_id"] == "C_MC38_vs_D2_3rep_pool" and r["block_id"] == "Apc_S841N":
                        r["second_evidence_mask"] = "fully_callable_both_d10"
                        break
                _rewrite_tsv(fp, rows, list(rows[0].keys()))
                _rehash_file_in_temp(td, "results/variant_compare_24_outcomes.tsv")

            rejected = False
            reason = ""
            try:
                run_all_checks(td)
            except SystemExit as exc:
                rejected = True
                reason = str(exc)
            require(rejected, f"SELF-TEST FAILURE: mutation '{name}' was NOT rejected!")
            if expect_non_hash:
                require(
                    ("SHA-256 mismatch" not in reason) and ("Byte-size mismatch" not in reason),
                    f"SELF-TEST FAILURE: semantic mutation '{name}' was caught by hash instead of semantic check: {reason}",
                )
            passed += 1
            print(f"[SELF-TEST PASS {passed}/{len(mutations)}] {name} -> rejected: {reason}")
    print(json.dumps({"self_test_status": "pass", "mutations_rejected": passed, "total_mutations": len(mutations)}, indent=2))


def main() -> None:
    base = pathlib.Path(__file__).resolve().parent
    if "--self-test" in sys.argv[1:]:
        run_self_test(base)
        return
    summary = run_all_checks(base)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
