#!/usr/bin/env python3
"""Standalone zero-dependency verifier for Claude Conjecture #24 (strain BEAP0071-10D).

Pure Python standard library only (zero third-party packages, zero network calls,
zero bare assert statements so every check executes identically under `python -I -O`).

Usage:
  python -I -O verify_conjecture_24.py [sanitized_dir]
  python -I -O verify_conjecture_24.py --self-test [--temp-dir PATH] [sanitized_dir]
"""
from collections import Counter
import csv
from difflib import SequenceMatcher
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

J = os.path.join
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CODE4_TABLE = dict(zip(map("".join, itertools.product("TCAG", repeat=3)), "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
CODE1_TABLE = {**CODE4_TABLE, "TGA": "*"}
LEFT_FLANK, RIGHT_FLANK = "ACATCGACGCTCTTCC", "TCGTTCGGGGGG"
LEADER_12, TAIL_17 = "CACATTTTTAAA", "TTTGAATACTTGATATT"
CANONICAL_9 = ["10D_cox1", "10D_cob_5p", "10D_cob_3p", "10D_nad7_5p", "10D_nad7_3p", "10D_nad5_5p", "10D_nad5_mid", "10D_nad1_5p", "10D_nad4"]
MITO_10_CTRL = ["10D_cox2", "10D_cox3", "10D_atp6_a", "10D_atp6_b", "10D_nad3", "10D_nad8", "10D_rps12", "10D_cr4_a", "10D_cr4_cox1tail", "10D_murf1_or_orf"]
ALL_20_MITO = CANONICAL_9[:1] + ["10D_cox1_alt5p"] + CANONICAL_9[1:] + MITO_10_CTRL
CLASS1_12 = {"10D_cox1", "10D_cox1_alt5p", "10D_cob_5p", "10D_cob_3p", "10D_nad7_5p", "10D_nad7_3p", "10D_nad5_5p", "10D_nad5_mid", "10D_nad1_5p", "10D_atp6_b", "10D_rps12", "10D_cr4_cox1tail"}
CLASS2_8 = {"10D_nad4", "10D_cox2", "10D_cox3", "10D_atp6_a", "10D_nad3", "10D_nad8", "10D_cr4_a", "10D_murf1_or_orf"}
GENE_TO_PID = {"cox1": "10D_cox1", "cob": "10D_cob_stitched_5p_3p", "nad4": "10D_nad4", "nad7_5p": "10D_nad7_5p", "rps12": "10D_rps12", "cr4_cox1tail": "10D_cr4_cox1tail"}


def check(cond, msg):
    if not cond:
        raise SystemExit(f"VERIFY_FAIL: {msg}")


def revcomp(s):
    return s.translate(RC_TABLE)[::-1]


def read_fasta(path):
    recs, cur, buf = {}, None, []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    recs[cur] = "".join(buf).upper()
                cur, buf = line[1:], []
            else:
                buf.append(line)
    if cur is not None:
        recs[cur] = "".join(buf).upper()
    return recs


def lj(d, n):
    with open(J(d, n), "r", encoding="utf-8") as fh:
        return json.load(fh)


def rt(d, n, sep=","):
    with open(J(d, n), "r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter=sep))


def rf(d, n):
    return read_fasta(J(d, n))


def kmers(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1)} if len(s) >= k else set()


def hamming_min_window(seq, motif):
    m, best = len(motif), len(motif)
    for s in (seq, revcomp(seq)):
        for i in range(max(0, len(s) - m + 1)):
            d = 0
            for j in range(m):
                if s[i + j] != motif[j]:
                    d += 1
                    if d >= best:
                        break
            if d < best:
                best = d
    return best


def best_ungapped_overlap(query, ref, min_ovl=30, seed_k=10):
    best, idx = None, {}
    for i in range(len(ref) - seed_k + 1):
        idx.setdefault(ref[i:i + seed_k], []).append(i)
    for strand, q in (("+", query), ("-", revcomp(query))):
        offs = {i - j for j in range(len(q) - seed_k + 1) for i in idx.get(q[j:j + seed_k], ())}
        for off in offs:
            qs, rs = max(0, -off), max(0, off)
            ovl = min(len(q) - qs, len(ref) - rs)
            if ovl < min(min_ovl, len(q)):
                continue
            mm = cur = mx = 0
            for k in range(ovl):
                if q[qs + k] == ref[rs + k]:
                    cur += 1
                    if cur > mx:
                        mx = cur
                else:
                    mm += 1
                    cur = 0
            cand = (mm / ovl, -ovl, mm, ovl, mx, strand)
            if best is None or cand < best:
                best = cand
    return best


def max_window_match_stats(query, ref):
    max_ex, min45, min60, idx = 0, 999, 999, {}
    for i in range(len(ref) - 14):
        idx.setdefault(ref[i:i + 15], []).append(i)
    for q in (query, revcomp(query)):
        offs = {i - j for j in range(len(q) - 14) for i in idx.get(q[j:j + 15], ())}
        for off in offs:
            qs, rs = max(0, -off), max(0, off)
            ovl = min(len(q) - qs, len(ref) - rs)
            if ovl < 15:
                continue
            diffs = [0 if q[qs + k] == ref[rs + k] else 1 for k in range(ovl)]
            cur = 0
            for d in diffs:
                cur = cur + 1 if d == 0 else 0
                if cur > max_ex:
                    max_ex = cur
            for w, cur_min in ((45, min45), (60, min60)):
                if ovl >= w:
                    s = sum(diffs[:w])
                    cur_min = min(cur_min, s)
                    for k in range(w, ovl):
                        s += diffs[k] - diffs[k - w]
                        if s < cur_min:
                            cur_min = s
                    if w == 45:
                        min45 = cur_min
                    else:
                        min60 = cur_min
    return max_ex, min45, min60


def dp_align(q, s, mode):
    """Exact local SW (gap 5+L), global Gotoh (gap 4+L, open=5 ext=1), or unit edit."""
    loc, ed = (mode == "local"), (mode == "edit")
    gap, flr = (6 if loc else 5), -10 ** 8
    row = [0] + [0 if loc else (-i if ed else 1 - gap - i) for i in range(1, len(s) + 1)]
    col, best = [flr] * len(row), 0
    for i, x in enumerate(q, 1):
        now, left = [0 if loc else (-i if ed else 1 - gap - i)], flr
        for n, y in enumerate(s, 1):
            if ed:
                now.append(max(row[n - 1] - (x != y), now[-1] - 1, row[n] - 1))
                continue
            col[n] = max(col[n] - 1, row[n] - gap)
            left = max(left - 1, now[-1] - gap)
            now.append(max(row[n - 1] + (2 if x == y else -3), left, col[n], 0 if loc else flr))
        if loc:
            m = max(now)
            if m > best:
                best = m
        row = now
    return best if loc else (-row[-1] if ed else row[-1])


def longest_stop_free_code4(seq):
    best = 0
    for fr in range(3):
        cur = 0
        for i in range(fr, len(seq) - 2, 3):
            if CODE4_TABLE.get(seq[i:i + 3], "*") == "*":
                best, cur = max(best, cur), 0
            else:
                cur += 3
        best = max(best, cur)
    return best


def longest_span_ge97(a, b):
    n, pref, best, win = len(a), [0], 0, (0, 0, 0)
    for x, y in zip(a, b):
        pref.append(pref[-1] + (x == y))
    for s in range(n):
        if n - s <= best:
            break
        for e in range(n, s + best, -1):
            m = pref[e] - pref[s]
            if m * 100 >= 97 * (e - s):
                best, win = e - s, (s, e, m)
                break
    return best, win, pref


def pooled_fisher_tail(ha, na, ho, no):
    N, K = na + no, ha + ho
    return sum(math.comb(K, i) * math.comb(N - K, na - i) for i in range(ha, min(na, K) + 1)) / math.comb(N, na)


def conv_hypergeom_tail(strata, obs, pooled_urn=False):
    pmf = {0: 1.0}
    for na, ha, no, ho in strata:
        N, K, n = (na + no, ha + ho, na) if pooled_urn else (no, ho, na)
        nxt = {}
        for s, p0 in pmf.items():
            for k in range(max(0, n - (N - K)), min(n, K) + 1):
                pk = math.comb(K, k) * math.comb(N - K, n - k) / math.comb(N, n)
                nxt[s + k] = nxt.get(s + k, 0.0) + p0 * pk
        pmf = nxt
    return sum(p for k, p in pmf.items() if k >= obs)


def verify_manifest(root):
    mpath = J(root, "results", "sha256_manifest.json")
    check(os.path.exists(mpath), "missing results/sha256_manifest.json")
    mraw = open(mpath, "rb").read()
    check(b"\r" not in mraw and mraw.endswith(b"\n"), "manifest LF failed")
    mf = json.loads(mraw.decode("utf-8"))
    entries = mf.get("files", [])
    check(isinstance(entries, list) and len(entries) == mf.get("file_count"), "manifest file_count mismatch")
    exp = {}
    for e in entries:
        rel = e["path"]
        check(rel not in exp, f"dup manifest {rel}")
        exp[rel] = (int(e["bytes"]), e["sha256"])
    act = set()
    for sub in ("inputs", "results", "baselines"):
        sdir = J(root, sub)
        check(os.path.isdir(sdir), f"missing {sub}/")
        for rdir, _, files in os.walk(sdir):
            for fn in files:
                rel = os.path.relpath(J(rdir, fn), root).replace(os.sep, "/")
                if rel != "results/sha256_manifest.json":
                    act.add(rel)
    check(set(exp) == act, f"manifest set mismatch: missing={sorted(set(exp) - act)} extra={sorted(act - set(exp))}")
    for rel, (esz, esha) in sorted(exp.items()):
        raw = open(J(root, rel.replace("/", os.sep)), "rb").read()
        check(b"\r" not in raw and raw.endswith(b"\n"), f"LF failed {rel}")
        check(len(raw) < 65536, f"file >= 64 KiB: {rel} ({len(raw)})")
        check(len(raw) == esz and hashlib.sha256(raw).hexdigest() == esha, f"size/sha256 mismatch {rel}")
    return len(exp)


def verify_suite_a(rd):
    rows = rt(rd, "dna_5run_sequencing_inventory.csv")
    check(len(rows) == 5, f"expected 5 runs, got {len(rows)}")
    tp = tm = tb = tg = em = 0
    err_rl = None
    for r in rows:
        p, m, b = int(r["pairs"]), int(r["mates"]), int(r["total_bases"])
        rl = b / m
        u = r["ena_metadata_unit"]
        check(m == 2 * p and abs(rl - float(r["mean_read_len_bp"])) < 1e-4 and ((u == "pairs" and int(r["ena_metadata_count"]) == p) or (u == "mates" and int(r["ena_metadata_count"]) == m)), f"run {r['run_id']}")
        tp, tm, tb, tg, em = tp + p, tm + m, tb + b, tg + int(r["guides_harvested_total"]), em + int(r["ena_metadata_count"])
        if r["run_id"] == "ERR13319468":
            err_rl = rl
    check((tp, tm, tb, tg, em) == (470510278, 941020556, 190845696308, 19778, 816389759), "5-run totals mismatch")
    return tb / tm, err_rl


def verify_suite_b(id_, rd, rl_pool, rl_err, probes):
    run_rows, pool_rows = rt(rd, "dna_5run_6track_attrition.tsv", "\t"), rt(rd, "dna_pooled_attrition_by_gene.tsv", "\t")
    check(len(run_rows) == 290 and len(pool_rows) == 58, "attrition dims")
    tcols = ["t1_24", "t1_30", "t1_35", "t1_40", "t2_uless16", "t2_uless17", "t2_uless18", "t2_uless20", "t3_p16", "t3_p18", "t3_p20", "t3_p22", "t3_p24", "t3_p1mm28", "t4_mod22", "t5_p30_1mm", "t5_p36_1mm", "t5_p45_2mm", "t5_p60_3mm", "t6_aa_exact9", "t6_aa12_1mm", "t6_aa14_2mm"]
    summed = {}
    for r in run_rows:
        acc = summed.setdefault(r["probe"], {c: 0 for c in tcols})
        for c in tcols:
            acc[c] += int(r[c])
    pooled = {r["probe"]: r for r in pool_rows}
    for p, r in pooled.items():
        check(p in summed and all(summed[p][c] == int(r[c]) for c in tcols), f"run-sum {p}")
    for p in CANONICAL_9 + ["10D_cox1_alt5p", "10D_cob_stitched_5p_3p", "10D_nad5_stitched_5p_mid"] + MITO_10_CTRL:
        for zc in ("t1_35", "t1_40", "t5_p45_2mm", "t5_p60_3mm"):
            check(int(pooled[p][zc]) == 0, f"non-zero {p}.{zc}")
    check(tuple(sum(int(pooled[pf + p]["t4_mod22"]) for p in CANONICAL_9) for pf in ("", "rev_", "decoy_")) == (8923, 576, 3537), "Track 4 raw")

    t1_disp = rt(rd, "dna_t1_30_full_disposition.tsv", "\t")
    n7_rows, c1_rows = [r for r in t1_disp if r["probe"] == "10D_nad7_5p"], [r for r in t1_disp if r["probe"] == "10D_cox1"]
    check(len(t1_disp) == 58 and len(n7_rows) == 3 and len(c1_rows) == 55 and all(r["final_disposition"] == "wild10d_guide_cassette_exact_table" for r in n7_rows) and all(r["in_guide_table"] == "False" and float(r["local_blastn_comp_bits"]) > float(r["local_blastn_10d_bits"]) for r in c1_rows), "t1_30 split/disp")
    n7_fa, c1_fa = rf(id_, "dna_nad7_5p_t1_30_all3.fa"), rf(id_, "dna_t1_30_nonguide_records.fa")
    check(len(n7_fa) == 6 and len(c1_fa) == 110, "t1_30 FASTA")
    t1_seq = {}
    for hdr, s in list(c1_fa.items()) + list(n7_fa.items()):
        tk = dict(t.split("=", 1) for t in hdr.split("|")[1:] if "=" in t)
        k = (tk["spot"], tk["mate"])
        check(t1_seq.get(k, s) == s, f"conflict t1_30 {k}")
        t1_seq[k] = s
    for r in t1_disp:
        k, ok_ = (r["spot_id"], r["mate"]), (r["spot_id"], str(3 - int(r["mate"])))
        check(k in t1_seq and ok_ in t1_seq, f"t1_30 pair {k}")
        q = revcomp(t1_seq[k]) if r["strand"] == "-" else t1_seq[k]
        ps, pe, rs, re_ = int(r["probe_start"]), int(r["probe_end"]), int(r["read_start"]), int(r["read_end"])
        check(q[rs:re_] == probes[r["probe"]][ps:pe] and (re_ - rs) == int(r["exact_len"]) >= 30 and len(q) == int(r["hit_mate_len"]) and len(t1_seq[ok_]) == int(r["other_mate_len"]) and t1_seq[ok_].count("N") < len(t1_seq[ok_]) // 2, f"t1_30 span {k}")
        if r["probe"] == "10D_nad7_5p":
            ins, m1 = r["guide_inserts_detail"].rsplit(":", 1)[-1], t1_seq[(r["spot_id"], "1")]
            check(any(sum(a != b for a, b in zip(sd[i - 16:i], LEFT_FLANK)) == 0 and sum(a != b for a, b in zip(sd[i + len(ins):i + len(ins) + 12], RIGHT_FLANK)) == 1 for sd in (m1, revcomp(m1)) for i in (sd.find(ins),) if i >= 16 and i + len(ins) + 12 <= len(sd)), f"nad7_5p cassette {k}")
    for gn, gr in (("10D_cox1", c1_rows), ("10D_nad7_5p", n7_rows)):
        for rr in run_rows:
            if rr["probe"] == gn:
                check(sum(1 for x in gr if x["run_id"] == rr["run_id"]) == int(rr["t1_30"]), f"t1_30 run {gn}")

    bs, bs_fa = lj(rd, "dna_black_sea_cox1_tstripped_audit.json"), {k.split("|")[0]: v for k, v in rf(id_, "dna_black_sea_cox1_top20_loci.fa").items()}
    bres, brs, top20 = bs["live_ncbi_nt_blastn_resolution"], bs["refined_high_spec_guide_summary"], bs["top_20_exact_loci_compact"]
    b13 = [x for x in top20 if x.get("blastn_nt_top_acc")]
    check(len(bs_fa) == 20 and bs["err133_total_p24_hits"] == 2816 and bs["err133_unique_spots"] == 2369 and bres["n_confirmed_environmental_prokaryote_loci_E_le_1e5"] == 13 and bres["confirmed_prokaryote_hits_explained"] == 2116 and bs["residual_open_boundary"]["hits_after_removing_13_confirmed_bacterial_loci"] == 700 < 932 and brs["err133_by_class_hits"].get("wild10d_guide_cassette", 0) == 0, "BS totals")
    check(len(top20) == 20 and len(b13) == 13 and sum(int(x["n_hits_err133"]) for x in b13) == 2116 and sum(int(x["n_hits_err133"]) for x in top20) == brs["top_20_loci_cumulative_hits"] == 2337, "BS sums")
    o4w = {}
    for x in top20:
        s_bs, r_bs, sp_bs = bs_fa[x["locus_id"]], probes["10D_cox1"][x["probe_start"]:x["probe_end"]], x["read_span"]
        check((sp_bs in s_bs or sp_bs in revcomp(s_bs)) and sp_bs.replace("T", "") == r_bs.replace("T", "") and r_bs.replace("T", "")[:24] == x["p24_word"], f"BS p24 {x['locus_id']}")
        o4w[x["p24_word"]] = int(x["other4_hits_for_projected_word"])
    cw = brs["bs_l02_and_class_crosswalk"]
    check(sum(o4w.values()) == bs["other4_hits_dedup_by_projected_word"] == 295 and all(x["probe_start"] is not None and x["read_gc_pct"] is not None and x["blastn_nt_bits"] is not None for x in b13), "BS other4/meta")
    check(top20[1]["locus_id"] == "BS_L02" and top20[1]["dominant_class"] == "high_gc_or_complex_environmental_dna" and top20[1]["n_hits_err133"] == 449 <= brs["err133_by_class_hits"][top20[1]["dominant_class"]] and sum(cw["read_level_pre_blast_hits_sum_2816"].values()) == sum(cw["locus_level_post_blast_hits_sum_2816"].values()) == 2816 and cw["bs_l02_read_split"]["reclassified_to_high_gc_from_r_mm2"] + cw["bs_l02_read_split"]["pre_blast_low_complexity_reads"] == 449, "BS_L02")

    t4 = lj(rd, "dna_track4_guide_decomposition.json")
    dec, bl, sym = t4["non_table_decomposition"], t4["baselines"], t4["symmetric_filter_ladder_s0_to_s6"]
    st = sym["pooled_stages"]
    s0, s3, s6 = st["S0_raw_unfiltered"], next(v for k, v in st.items() if k.startswith("S3_")), next(v for k, v in st.items() if k.startswith("S6_"))
    check(t4["raw_uncapped_22mer_hits"] == 8923 and t4["exact_two_flank_guide_hits"] == 5566 and (dec["hidden_partial_or_relaxed_guide"], dec["conserved_motif_or_tail"], dec["true_nonguide_nonmotif"]) == (1839, 1201, 317) and (bl["target_s6_hits"], bl["reversed_s6_hits"], bl["decoy_s6_hits"]) == (287, 433, 216), "T4 decomp/bl")
    check((s0["target"]["hits"], s0["rev"]["hits"], s0["decoy"]["hits"]) == (8923, 576, 3537) and (s3["target"]["hits"], s3["rev"]["hits"], s3["decoy"]["hits"]) == (1374, 464, 216) and (s6["target"]["hits"], s6["rev"]["hits"], s6["decoy"]["hits"]) == (287, 433, 216) and (s6["target"]["distinct_fragments"], s6["rev"]["distinct_fragments"], s6["decoy"]["distinct_fragments"]) == (259, 394, 205), "T4 S0/S3/S6")
    for stg in ("S3", "S6"):
        step = lambda d: next(v for k, v in d.items() if k.startswith(stg))
        for k in ("hits", "distinct_fragments"):
            check([sum(step(d)[c][k] for d in sym["per_run_s3_and_s6"].values()) for c in ("target", "rev", "decoy")] == [step(st)[c][k] for c in ("target", "rev", "decoy")], f"T4 {stg}.{k}")
    check(sym["low_complexity_22mers_removed_post_guide"]["decoy"] == 3230 and abs(sym["decoy_homopolymer_removed_pct"] - 93.73) < 0.05, "T4 decoy LC")

    l_c1 = sum(len(probes[g]) for g in ("10D_cox1", "10D_cob_stitched_5p_3p", "10D_nad7_5p", "10D_nad7_3p", "10D_nad5_stitched_5p_mid", "10D_nad1_5p"))
    l_c2 = sum(len(probes[g]) for g in ("10D_nad4", "10D_cox2", "10D_cox3", "10D_atp6_a", "10D_nad3", "10D_nad8", "10D_cr4_a", "10D_murf1_or_orf"))
    l_c2_7, l_all6 = l_c2 - len(probes["10D_nad4"]), l_c1 + len(probes["10D_nad4"])
    check((l_c1, l_c2, l_c2_7, l_all6) == (4990, 4711, 3827, 5874), "probe lengths")
    cal, nln05 = lj(rd, "dna_calibration_and_poisson_bounds.json"), -math.log(0.05)

    def chk_bnd(obj, ec, lbl):
        ef = math.floor(ec * 100.0) / 100.0
        qc = math.ceil((nln05 / ef) * 10000.0) / 10000.0
        check(abs(obj["e_exact"] - ec) < 1e-3 and abs(obj["e_floor_2dp"] - ef) < 1e-9 and abs(obj["q95_ceil_4dp"] - qc) < 1e-9 and obj["q95_ceil_4dp"] >= nln05 / ec, f"Poisson {lbl}")

    prun = cal["per_run_marker_counts"]
    for mn, md in cal["pooled_nuclear_and_18s_bounds"].items():
        n60s, n60e, pl = sum(prun[r][mn]["n60"] for r in prun), prun["ERR13319468"][mn]["n60"], md["probe_len"]
        check(n60s == md["n60_pool"] == int(pooled[mn]["t5_p60_3mm"]) and pl == int(pooled[mn]["probe_len"]), f"marker {mn}")
        for k, L, nv in (("cox1_err133", 1672, n60e), ("cox1_pooled", 1672, n60s), ("class1_5targets_err133", l_c1, n60e), ("class1_5targets_pooled", l_c1, n60s), ("class2_8mito_err133", l_c2, n60e), ("class2_8mito_pooled", l_c2, n60s), ("class2_7controls_err133", l_c2_7, n60e), ("class2_7controls_pooled", l_c2_7, n60s), ("all6_err133", l_all6, n60e), ("all6_pooled", l_all6, n60s)):
            chk_bnd(md[k], nv * L / pl, f"{mn}.{k}")
    rded = cal["rpb1_deduplication_and_conditional_bounds"]
    check(sum(rded["rpb1_per_run_mates"].values()) == rded["rpb1_total_mate_hits"] == 25 and sum(rded["rpb1_per_run_distinct_fragments"].values()) == rded["rpb1_total_distinct_fragments"] == 14, "RPB1 sums")
    for bk, ne in (("mate_hits_n25", 25), ("distinct_fragments_n14", 14)):
        for row in rded["bounds_by_n_marker"][bk]:
            L = row["length_nt"]
            check(row["n_marker"] == ne and abs(row["fixed_exposure_poisson_q95"] - (1800.0 / L) * (nln05 / ne)) < 1e-5 and abs(row["exact_conditional_binomial_q95"] - (1800.0 / L) * (0.05 ** (-1.0 / ne) - 1.0)) < 1e-5, f"cond {bk}.{row['target']}")
    for gb in cal["guide_array_depth_bounds"]:
        chk_bnd(gb, gb["guide_reads"] * gb["effective_homol_bp_per_guide"] / (rl_err if "err133" in gb["benchmark"] else rl_pool), gb["benchmark"])


def verify_suite_c(id_, rd, probes):
    cfa, dfa, brows = rf(id_, "dna_standout_candidates_23.fa"), rf(id_, "dna_blast_top_decoys.fa"), rt(rd, "dna_standout_blast_23.tsv", "\t")
    by_lbl = {}
    for hdr, seq in cfa.items():
        p0, p1 = hdr.split("|")[:2]
        by_lbl.setdefault(p0, {})[p1] = seq
    check(len(brows) == 23 and len(by_lbl) == 23, "standout 23")
    mseqs, tcnt = [probes[p] for p in ALL_20_MITO], Counter()
    for row in brows:
        lbl, rnk = row["label"], int(row["rank"])
        check(lbl in by_lbl, f"missing {lbl}")
        tcnt[row["rev2_tier"]] += 1
        seqs = [by_lbl[lbl]["R1"], by_lbl[lbl]["R2"]] + ([by_lbl[lbl]["CONTIG"]] if "CONTIG" in by_lbl[lbl] else [])
        check(not (min(hamming_min_window(s, LEFT_FLANK) for s in seqs) <= 1 and min(hamming_min_window(s, RIGHT_FLANK) for s in seqs) <= 1) and any(LEADER_12 in s or LEADER_12 in revcomp(s) for s in seqs) == (rnk == 21) and any(TAIL_17 in s or TAIL_17 in revcomp(s) for s in seqs) == (rnk in (19, 20)), f"flank/leader/tail {lbl}")
        if rnk != 23:
            for s in seqs:
                for pseq in mseqs:
                    mx, m45, m60 = max_window_match_stats(s, pseq)
                    check(mx < 35 and m45 > 2 and m60 > 3, f"long-match {lbl}")
    check((tcnt["strong_competing_non_kinetoplastid_homolog"], tcnt["weak_nt_downgraded__structural_wild10d_guide_cassette"], tcnt["weak_short_or_repeat_hit__unresolved_origin"], tcnt["wild10d_nuclear_positive_control"]) == (14, 1, 7, 1), f"4-tier {tcnt}")
    b05 = best_ungapped_overlap(by_lbl["05_PE_SPAN_cox1_ERR115"]["R1"], dfa["HM067004_Karenia_cox1"], 200)
    b06 = best_ungapped_overlap(by_lbl["06_PE_SPAN_cox1_SRR1191"]["R1"], dfa["GQ501828_Dinoflagellate_cox1"], 150)
    b23 = best_ungapped_overlap(by_lbl["23_POSCTRL_nuc_RPB1"]["R1"], probes["10D_nuc_RPB1_GLMS01002459.1"], 150)
    bm = lj(rd, "dna_benchmark_comparison.json")
    pairs = bm["model_comparison_pairs"]
    check(b05[2:4] == (2, 250) and b06[2:4] == (0, 151) and b23 is not None and b23[2:5] == (6, 167, 68) and len(pairs) == 19 and bm["exact_bioalign_match_local"] is True and bm["exact_bioalign_match_unit_edit"] is True, "decoy/bm flags")
    for p in pairs:
        q, r = p["query_string"], p["competitor_window"]
        check(dp_align(q, r, "local") == p["model_local_score"] == p["bioalign_local_score"] and dp_align(q, r, "edit") == p["model_unit_edit_dist"] == p["bioalign_unit_edit_dist"], f"align {p['case_id']}")


def verify_suite_d(rd, probes):
    gcls = lj(rd, "dna_guide_class_split_and_runs.json")
    pr, runs5 = gcls["per_run_and_pooled_audit"], ["SRR36361191", "SRR36361187", "SRR36361188", "ERR11547895", "ERR13319468"]
    pg = pr["POOLED_ALL"]
    check(gcls["total_acgt_clean_reads"] + gcls["total_n_containing_reads"] == gcls["total_harvested_reads_incl_n"] == 19778 and sum(pr[r]["total_guide_reads"] for r in runs5) == pg["total_guide_reads"] == 19298 and all(pr[r]["targets_pos3_18_rc"] == 0 and pr[r]["all12mito_pos3_18_rc"] == 0 for r in runs5 + ["POOLED_ALL"]) and (pg["distinct_inserts"], pg["targets_pos3_18_sense"], pg["all12mito_pos3_18_sense"], pg["rev_targets_pos3_18"], pg["decoy_targets_pos3_18"]) == (11624, 5207, 6059, 13, 1), "guide totals")
    ovs, r60 = gcls["four_literal_probe_overlaps"], gcls["reconciliation_6059_vs_5940_and_5207"]
    check(len(ovs) == 4 and all(probes[o["probe_a"]][o["span_a"][0]:o["span_a"][1]] == probes[o["probe_b"]][o["span_b"][0]:o["span_b"][1]] and o["span_a"][1] - o["span_a"][0] == o["length_nt"] for o in ovs), "4 overlaps")
    check(r60["total_pooled_matched_all_mito"] - r60["total_in_core_profile"] == r60["total_excluded_from_profile"] == 119 == sum(r60["excluded_119_by_reason"].values()) == sum(r60["excluded_119_by_role"].values()) and r60["target_only_distinct"] + r60["both_target_and_control_distinct"] == r60["total_target_set_distinct"] == 5207 and 5207 + r60["control_only_distinct"] == 6059, "6059/5940/5207")
    c1s, c2s = set(), set()
    for row in gcls["class1_vs_class2_binary_split"]["probes"]:
        p, seq = row["probe"], probes[row["probe"]]
        ap, tp = round(100.0 * seq.count("A") / len(seq), 2), round(100.0 * seq.count("T") / len(seq), 2)
        check(len(seq) == row["length_nt"] and abs(ap - row["a_pct"]) < 0.02 and abs(tp - row["t_pct"]) < 0.02, f"A/T {p}")
        if row["compositional_class"] == "class1_t_skewed_a_depleted":
            c1s.add(p)
            check(ap <= 16.5 and tp >= 49.5 and row["pooled_unique_best_guides_pos3_18"] > 0, f"Class1 {p}")
        else:
            c2s.add(p)
            check(ap >= 22.0 and row["pooled_unique_best_guides_pos3_18"] == 0 and row["homol29_tiling_cov_pct"] == 0.0, f"Class2 {p}")
    prows = rt(rd, "dna_guide_pairing_profile_by_pos.tsv", "\t")
    sub21 = [r for r in prows if 21 <= int(r["pos_1based"]) <= 29]
    ex21 = 100.0 * sum(int(r["exact"]) for r in sub21) / sum(int(r["n_distinct"]) for r in sub21)
    gu21 = 100.0 * sum(int(r["gu_wobble"]) for r in sub21) / sum(int(r["gu_denom"]) for r in sub21)
    ac21 = 100.0 * sum(int(r["ac_mismatch"]) for r in sub21) / sum(int(r["ac_denom"]) for r in sub21)
    check(c1s == CLASS1_12 and c2s == CLASS2_8 and len(prows) == 39 and abs(ex21 - 57.32) < 0.05 and abs(gu21 - 39.11) < 0.05 and abs(ac21 - 3.18) < 0.05 and abs((gu21 / ac21) - 12.2863) < 0.01, "Class1/2 or wobble")

    cc = lj(rd, "dna_guide_chaining_and_code4.json")
    for coh, cv in cc["cox1_rna_informed_tiling"].items():
        for m in ("exact_core16", "relaxed_1mm_core"):
            for w in ("core20", "homol29"):
                rw = cv[m][w]
                check(0.0 < rw["pct_1603"] <= 100.0 and 0.0 < rw["pct_1566"] <= 100.0 and 0.0 < rw["pct_1602_orf"] <= 100.0, f"unclipped {coh}.{m}.{w}")
    h29 = cc["cox1_rna_informed_tiling"]["POOLED_all_flank<=1mm"]["relaxed_1mm_core"]["homol29"]
    check(h29["pct_1603"] == 99.75 and h29["pct_1566"] == 99.94, "clipped cox1")

    orf_bg = cc["code4_purifying_selection_audit"]["by_gene"]
    exp_gc = {"10D_cox1": (23, 2, 21), "10D_cob_stitched_5p_3p": (17, 5, 12), "10D_nad7_5p": (5, 0, 5), "10D_nad7_3p": (3, 0, 3), "10D_nad5_stitched_5p_mid": (12, 6, 6), "10D_nad1_5p": (2, 2, 0), "10D_nad4": (0, 0, 0)}
    tot_d = tot_ns = tot_s = 0
    ps_u, ps_c, saw_426 = [], [], False
    for gene, (et, ens, es) in exp_gc.items():
        gd, seq = orf_bg[gene], probes[gene]
        os0, oe0, diffs = gd["orf_bounds_0based"][0], gd["orf_bounds_0based"][1], gd["core_pos1_20_non_gu_diffs"]
        check(len(diffs) == et, f"Code4 {gene}")
        gns = gs = 0
        for d in diffs:
            p0 = d["pos0"]
            cs, of = os0 + 3 * ((p0 - os0) // 3), (p0 - os0) % 3
            rcod, acod = seq[cs:cs + 3], seq[cs:cs + of] + d["alt"] + seq[cs + of + 1:cs + 3]
            e4 = "synonymous" if CODE4_TABLE[rcod] == CODE4_TABLE[acod] else "nonsynonymous"
            e1 = "synonymous" if CODE1_TABLE[rcod] == CODE1_TABLE[acod] else "nonsynonymous"
            check(d["pos1"] == p0 + 1 and seq[p0] == d["ref"] and d["alt_guides"] >= 2 and d["alt_guides"] > d["ref_guides"] and os0 <= p0 < oe0 and (rcod, acod, e4, e1) == (d["ref_codon"], d["alt_codon"], d["effect_code4"], d["effect_code1"]), f"Code4/1 {gene}:{p0}")
            gns, gs = gns + int(e4 == "nonsynonymous"), gs + int(e4 == "synonymous")
            if gene == "10D_cob_stitched_5p_3p" and d["pos1"] == 426:
                check((rcod, acod, e4, e1) == ("TGA", "TGG", "synonymous", "nonsynonymous"), "cob:426")
                saw_426 = True
            for ph, lst in ((False, ps_u), (True, ps_c)):
                vals = [int(CODE4_TABLE[seq[c:c + 3]] != CODE4_TABLE[seq[c:p] + d["alt"] + seq[p + 1:c + 3]]) for p in range(os0, oe0) if seq[p] == d["ref"] and (not ph or (p - p0) % 3 == 0) for c in (os0 + 3 * ((p - os0) // 3),)]
                lst.append(sum(vals) / len(vals))
        check((gns, gs) == (ens, es), f"NS/S {gene}")
        tot_d, tot_ns, tot_s = tot_d + len(diffs), tot_ns + gns, tot_s + gs
    check(saw_426 and (tot_d, tot_ns, tot_s) == (62, 15, 47), "Code4 totals")

    def pb_le(probs, k):
        pmf = [1.0]
        for pr_i in probs:
            pmf = [x * (1.0 - pr_i) + y * pr_i for x, y in zip(pmf + [0.0], [0.0] + pmf)]
        return sum(pmf[:k + 1])

    gr2 = lj(rd, "dna_guides_rev2_orthology_chaining_and_nulls.json")
    n4, d52, nm = gr2["nad4_orthology_and_124916_contig_screen"], gr2["cox1_pos1_29_52_diffs_accounting"], gr2["code4_62_core_diffs_callable_nulls_and_bootstrap"]["null_models_poisson_binomial"]
    check(n4["total_10d_contigs_scanned"] == 124916 and n4["exhaustive_wild_guide_scan_124916_contigs"]["glms_known_class1_count"] == 12 and n4["exhaustive_wild_guide_scan_124916_contigs"]["alternative_guide_tiled_nad4_found"] == 0 and (d52["total"], d52["nonsynonymous_code4"], d52["synonymous_code4"], d52["remaining_noncoding"], len(d52["remaining_9_details"])) == (52, 16, 27, 9, 9), "124916/52")
    check(abs(nm["null1_uniform_same_base_full_orf"]["expected_ns"] - sum(ps_u)) < 0.01 and abs(nm["null1_uniform_same_base_full_orf"]["exact_pb_p_le_obs"] - pb_le(ps_u, 15)) < 1e-13 and abs(nm["null2_codon_pos_same_base_full_orf"]["expected_ns"] - sum(ps_c)) < 0.01 and abs(nm["null2_codon_pos_same_base_full_orf"]["exact_pb_p_le_obs"] - pb_le(ps_c, 15)) < 1e-8, "Code4 nulls")

    # Verify 4 unseeded + 2 first-guide-seeded paths (360 cores), local spans, frames & nad7 dissection
    cpaths = lj(rd, "dna_chaining_paths_exact.json")
    vpaths, all_cores = {}, {}
    for rec in cpaths["paths"]:
        rows, pid = rec["transitions_pipe_rows"], rec["path_id"]
        check(len(rows) == rec["n_guides"] >= 2, f"guides {pid}")
        rebuilt, starts, seen = "", [], set()
        for idx, rstr in enumerate(rows):
            pos_s, ins, ori, trm, dp_s, ov_s, mm_s = rstr.split("|")
            pos0, dp, ovl, mm = int(pos_s), int(dp_s), int(ov_s), int(mm_s)
            s0, s1 = map(int, trm.split(":"))
            core = ins[s0:s1]
            check(set(ins) <= set("ACGT") and len(ins) >= 29 and ori == "+" and s1 - s0 == 20 and dp >= 1 and core not in seen and all_cores.setdefault(core, (ins, dp)) == (ins, dp), f"row {pid}:{idx}")
            seen.add(core)
            starts.append(pos0)
            if idx == 0:
                check(pos0 == 0 and ovl == 0 and mm == 0, f"start {pid}")
                rebuilt = core
            else:
                check(ovl == len(rebuilt) - pos0 and rec["min_ovl"] <= ovl <= 19 and sum(a != b for a, b in zip(rebuilt[-ovl:], core[:ovl])) == mm == 0, f"ovl {pid}:{idx}")
                rebuilt += core[ovl:]
        rs, re_ = rec["ref_interval_0based"]
        cs, ce = rec["chain_interval_0based"]
        rsub, csub = probes[rec["target_probe_id"]][rs:re_], rebuilt[cs:ce]
        mat = sum(a == b for a, b in zip(csub, rsub))
        sp97, (ws, we, wm), pref = longest_span_ge97(csub, rsub)
        gb = max((j - i, pref[j] - pref[i], i, j) for i in starts for j in (s0 + 20 for s0 in starts) if j > i and 100 * (pref[j] - pref[i]) >= 97 * (j - i))
        f150 = max((pref[i + 150] - pref[i], -i) for i in range(len(csub) - 149))
        delta = (orf_bg[rec["target_probe_id"]]["orf_bounds_0based"][0] - rs) % 3
        comp_nt = ((len(rebuilt) - delta) // 3) * 3
        astops = sum(1 for i in range(delta, len(rebuilt) - 2, 3) if CODE4_TABLE.get(rebuilt[i:i + 3], "*") == "*")
        check(rebuilt == rec["assembled_consensus"] and len(rebuilt) == rec["chain_len_nt"] and longest_stop_free_code4(rebuilt) == rec["stop_free_code4_nt"] and len(rsub) == len(csub) == rec["best_ovl_nt"] and mat == rec["best_matches_nt"] and abs(round(100.0 * mat / len(csub), 2) - rec["best_pct_id"]) < 0.005, f"path {pid}")
        check(sp97 == rec["longest_span_ge97pct_nt"] and (sp97 >= 150) == rec["clears_150nt_97pct"] and rec["full_chain_ge97pct"] == (100 * mat >= 97 * len(csub)) and rec["longest_span_ge97pct_chain_0based"] == [ws, we] and rec["longest_span_ge97pct_ref_0based"] == [rs + ws, rs + we] and rec["longest_span_ge97pct_matches_nt"] == wm, f"win97 {pid}")
        check(rec["guide_boundary_span_ge97pct_chain_0based"] == [gb[2], gb[3]] and rec["guide_boundary_span_ge97pct_matches_nt"] == gb[1] and rec["best_fixed_150nt_matches"] == f150[0] and rec["best_fixed_150nt_chain_start0"] == -f150[1] and (rec["aligned_ref_frame_offset"], rec["aligned_ref_frame_complete_codons_nt"], rec["aligned_ref_frame_internal_stops"], astops) == (delta, comp_nt, 0, 0), f"gb/f150/frame {pid}")
        if pid == "unseeded_beam32_ovl12_cox1":
            check((rec["stop_free_code4_nt"], comp_nt) == (192, 189), "ovl12 cox1 frame")
        if pid == "unseeded_beam32_ovl10_nad7_5p":
            nb = rec["nad7_branch_dissection"]
            m3p = sum(a == b for a, b in zip(rebuilt[369:437], probes["10D_nad7_3p"][:68]))
            s3p = (rebuilt[417:437] == rec["seed_core20"] == probes["10D_nad7_3p"][48:68])
            check((pref[301], pref[321] - pref[301], pref[-1] - pref[321], m3p, s3p) == (300, 12, 39, 64, True) == (nb["prefix_0_301_vs_5p_matches"], nb["next_301_321_vs_5p_matches"], nb["remaining_321_437_same_diag_matches"], nb["suffix_369_437_vs_nad7_3p_0_68_matches"], nb["seed_417_437_exact_match_nad7_3p_48_68"]), "nad7 branch")
        vpaths[pid] = rec
    check(len(all_cores) == 360 and sum(1 for r in vpaths.values() if r["category"].startswith("unseeded_")) == 4 and sum(1 for r in vpaths.values() if r["category"] == "first_guide_seeded") == 2 and set(vpaths) == {"unseeded_beam32_ovl12_cox1", "unseeded_beam32_ovl10_cox1", "unseeded_beam32_ovl10_cob", "unseeded_beam32_ovl10_nad7_5p", "seeded_beam32_ovl10_cob", "seeded_beam32_ovl12_nad7_5p"}, "chaining set")

    chb = gr2["rna_blind_chaining_benchmark"]
    check(max(r["max_unitig_nt"] for r in chb["i_strict_nonbranching_unitigs"]) == 45 and max(r["longest_blind_chain_nt"] for r in chb["ii_unseeded_rna_blind_search"]) == 780, "unitig/beam")
    for drow in chb["ii_unseeded_rna_blind_search"]:
        z = drow["best_vs_cox1"]["eval"]
        check(abs(100.0 * z["best_matches_nt"] / z["best_ovl_nt"] - z["best_pct_id"]) < 0.005 and ("cox1" in drow["genes_clearing_150nt_97pct"]) == z["clears_150nt_97pct"], f"chain {drow['method']}")
        if drow["method"] == "unseeded_wobble21_29_beam32_ovl12":
            vp = vpaths["unseeded_beam32_ovl12_cox1"]
            check(z["best_matches_nt"] == vp["best_matches_nt"] == 190 and z["best_ovl_nt"] == vp["best_ovl_nt"] == 192 and drow["genes_clearing_150nt_97pct"] == ["cox1"], "ovl12")
        if drow["method"] == "unseeded_wobble21_29_beam32_ovl10":
            for gk, pid in (("cox1", "unseeded_beam32_ovl10_cox1"), ("cob", "unseeded_beam32_ovl10_cob"), ("nad7_5p", "unseeded_beam32_ovl10_nad7_5p")):
                zv, vp = drow["best_vs_" + gk]["eval"], vpaths[pid]
                check(zv["best_matches_nt"] == vp["best_matches_nt"] and zv["best_ovl_nt"] == vp["best_ovl_nt"] and abs(zv["best_pct_id"] - vp["best_pct_id"]) < 0.005 and zv["clears_150nt_97pct"] == vp["clears_150nt_97pct"], f"ovl10 {gk}")
            check(drow["genes_clearing_150nt_97pct"] == ["cob", "cox1", "nad7_5p"], "ovl10 genes")
    for srow in chb["iii_first_guide_seeded_summary"]:
        for gn, meth, pid, ln in (("10D_cob_stitched", "seeded_wobble21_29_beam32_ovl10", "seeded_beam32_ovl10_cob", 356), ("10D_nad7_5p", "seeded_wobble21_29_beam32_ovl12", "seeded_beam32_ovl12_nad7_5p", 213)):
            if srow["gene"] == gn and srow["method"] == meth:
                check(srow["chain_len_nt"] == vpaths[pid]["chain_len_nt"] == ln and abs(srow["best_pct_id"] - vpaths[pid]["best_pct_id"]) < 0.005, f"seeded {gn}")
    sc_p, sc_c = chb["iv_scrambled_guide_negative_control"], chb["iv_b_core_multiplicity_preserving_scrambles"]
    check(len(sc_p) == 5 and all(t["beam32_wobble_ovl12_15seeds_max_chain_nt"] == 20 and t["beam32_wobble_ovl10_15seeds_max_chain_nt"] == 20 and t["full_9method_sweep_max_chain_nt"] <= 28 and not t["genes_clearing_150nt_97pct"] for t in sc_p) and len(sc_c) == 5 and all(t["ovl12_beam32_max_chain_nt"] == 20 and t["ovl10_beam32_max_chain_nt"] <= 30 and t["full_9method_sweep_max_chain_nt"] <= 36 and not t["genes_clearing_150nt_97pct"] for t in sc_c), "scrambles")


def verify_suite_e(id_, rd, probes):
    m48 = probes["10D_nad7_5p"][513:561]
    s36 = m48[12:]
    check(m48 == "TTCGGTTTTGGTGTTTTCGCTTGTTGTCGTTGAGTCTGGTCTCGTTGG", "nad7_5p[513:561]")
    k24_36, k22_36, kt16_36 = kmers(s36, 24), kmers(s36, 22), kmers(s36.replace("T", ""), 16)
    s36_a = s36[:20] + "C" + s36[21:]
    check(not (kmers(s36_a, 24) & k24_36) and not (kmers(s36_a, 22) & k22_36) and not (kmers(s36_a.replace("T", ""), 16) & kt16_36), "A21C")
    miss36 = sum(1 for i in range(36) for b in "ACGT" if b != s36[i] and not (kmers(s36[:i] + b + s36[i + 1:], 24) & k24_36) and not (kmers(s36[:i] + b + s36[i + 1:], 22) & k22_36) and not (kmers((s36[:i] + b + s36[i + 1:]).replace("T", ""), 16) & kt16_36))
    k24_48, k22_48, kt16_48 = kmers(m48, 24), kmers(m48, 22), kmers(m48.replace("T", ""), 16)
    miss48 = sum(1 for i, j in itertools.combinations(range(48), 2) for bi in "ACGT" if bi != m48[i] for bj in "ACGT" if bj != m48[j] if not (kmers(m48[:i] + bi + m48[i + 1:j] + bj + m48[j + 1:], 24) & k24_48) and not (kmers(m48[:i] + bi + m48[i + 1:j] + bj + m48[j + 1:], 22) & k22_48) and not (kmers((m48[:i] + bi + m48[i + 1:j] + bj + m48[j + 1:]).replace("T", ""), 16) & kt16_48))
    check(miss36 == 24 and miss48 == 1517, f"s9f {miss36}/{miss48}")

    jrows, jfa = rt(rd, "rna_10d_blind_leader_junctions.csv"), rf(id_, "rna_10d_leader_junction_spots.fa")
    check(len(jrows) == 14 and sum(1 for r in jrows if r["role"] == "target" and r["is_canonical_5p"] == "False") == 9 and sum(1 for r in jrows if r["role"] == "control" and r["is_canonical_5p"] == "False") == 2 and sum(1 for r in jrows if r["microhomology_tie_s0"] == "True") == 2 and probes["10D_nad4"][646] == "A" and probes["10D_cr4_a"][0] == "A" and probes["10D_nad7_5p"][525] == "G", "10D junctions")
    jvals, jid = list(jfa.values()), {k.split()[0]: v for k, v in jfa.items()}
    for r in jrows:
        pat = r["leader_obs_clean"] + probes[r["pid"]][int(r["ps0"]):int(r["ps0"]) + 18]
        check(any(pat in s or pat in revcomp(s) for s in jvals), f"junc {r['pid']}:{r['ps0']}")

    wmap = lj(rd, "rna_10d_wild_guide_end_map_and_alt5p.json")
    fam = wmap["nad7_5p_525_fragment_family"]
    f1, f2, ibc = fam["297314"], fam["297954"], fam["insert_boundary_check"]
    d125 = [sum(a != b for a, b in zip(revcomp(x["r1_seq"][:125]), x["r2_seq"][:125])) for x in (f1, f2)]
    d126 = [sum(a != b for a, b in zip(revcomp(x["r1_seq"][:126]), x["r2_seq"][:126])) for x in (f1, f2)]
    r2d = [(i, ord(f1["r2_qual"][i]) - 33, ord(f2["r2_qual"][i]) - 33) for i in range(151) if f1["r2_seq"][i] != f2["r2_seq"][i]]
    check(f1["r1_seq"] == f2["r1_seq"] == jid["SRR35609890.sra.297314_R1"] == jid["SRR35609890.sra.297954_R1"] and len(f1["r1_seq"]) == 151 and f1["r2_seq"] == jid["SRR35609890.sra.297314_R2"] and f2["r2_seq"] == jid["SRR35609890.sra.297954_R2"] and f1["r1_seq"].index("AGATCGGAAGAGC") == 125 == f1["r1_adapter_offset"] == f2["r1_adapter_offset"] == ibc["r1_adapter_offset_0based"] == ibc["preceding_insert_nt"] and ibc["r1_adapter_start_base_1based"] == 126, "125-nt adapter")
    check(d125 == [5, 5] and d126 == [85, 86] and ibc["rc_first_125_vs_r2_diffs"] == {"297314": 5, "297954": 5} and ibc["rc_first_126_vs_r2_diffs"] == {"297314": 85, "297954": 86} and r2d == [(96, 11, 11), (107, 11, 11), (111, 11, 11), (116, 11, 11), (146, 11, 25)] and ibc["pre_adapter_r2_diff_offsets_0based"] == [96, 107, 111, 116] and "126-nt" not in fam["fragment_family_verdict"], "R2 Q11/adapter")

    n4j = [j for j in wmap["wild_dna_guide_end_map"]["junctions"] if j["pid"] == "10D_nad4"]
    check(len(n4j) == 3 and all(j["wild_dna_exact16_match_start"]["nearest_end"] == 429 and j["wild_dna_exact16_insert0_end"]["nearest_end"] == 418 and j["wild_dna_exact16_match_start"]["dist_bp"] > 0 for j in n4j), "nad4 end map")
    j525 = next(j for j in wmap["wild_dna_guide_end_map"]["junctions"] if j["pid"] == "10D_nad7_5p" and j["ps0"] == 525)
    check(j525["wild_dna_exact16_match_start"]["dist_bp"] == 0 and j525["sparse_culture_guide_map"]["dist_bp"] == 6, "nad7_5p:525 dist")
    wg525, p525, ex525 = j525["wild_guides_exact_0bp_at_525"], probes["10D_nad7_5p"][525:], []
    for row in wg525:
        q = row["insert_seq"]
        cex = sum(a == b for a, b in zip(p525[2:18], q[2:18]))
        cgu = sum((a == "T" and b == "C") or (a == "G" and b == "A") for a, b in zip(p525[2:18], q[2:18]))
        cmm = 16 - cex - cgu
        pref = next((i for i, (a, b) in enumerate(zip(p525, q)) if a != b), min(len(p525), len(q)))
        check(set(q) <= set("ACGT") and len(q) >= 29 and (cex, cgu, cmm) == (row["core_exact"], row["core_gu"], row["core_non_gu_mm"]), "nad7_5p:525 core")
        if q[:16] == p525[:16]:
            check(pref == 21 and cex == 16, "525 exact")
            ex525.append(row)
        else:
            check(pref == 5 and cex == 15 and cmm == 1, "525 relaxed")
    dcm = {m["min_end_reads"]: m["class1_6sites_exact_tol0"]["exact_circular_shift_p"] for m in wmap["wild_dna_guide_end_map"]["class1_circular_shift_and_depth_ladder"] if m["map_name"] == "wild_dna_exact16_match_start"}
    check(len(ex525) == 5 and sum(g["depth_reads"] for g in ex525) == 11 and len({rn for g in ex525 for rn in g["runs"]}) == 4 and len(wg525) == 6 and sum(g["depth_reads"] for g in wg525) == 12 and abs(dcm[1] - 0.079138) < 1e-6 and abs(dcm[2] - 0.039737) < 1e-6 and abs(dcm[5] - 0.008427) < 1e-6, "525/stored 10D tails")
    alt = wmap["cox1_alt5p_pair_audit"]
    hsr, hpb = alt["per_pair_boundary_span_hist"]["single_read_spans_count_dist"], alt["per_pair_boundary_span_hist"]["paired_bridges_count_dist"]
    check(alt["distinct_r1_r2_fragments"] == 28 == sum(hsr.values()) == sum(hpb.values()) and sum(int(k) * v for k, v in hsr.items()) == sum(v["single_read_spans"] for v in alt["boundary_support_all_spots"].values()) == 51 and sum(int(k) * v for k, v in hpb.items()) == sum(v["paired_bridges"] for v in alt["boundary_support_all_spots"].values()) == 56 and hsr["4"] == alt["single_read_pairs_spanning_all_four"] == 0 and hpb["4"] == alt["paired_bridge_pairs_spanning_all_four"] == 2 and alt["pairs_bridging_all_four"] == ["SRR35609890.sra.5055809", "SRR35609890.sra.5303481"], "cox1_alt5p")

    eg, g80 = lj(rd, "rna_10d_expressed_guides.json"), rf(id_, "rna_10d_expressed_guides_top80.fa")
    check((eg["total_flank_positive_spots"], eg["rf_strand_called_spots"], eg["guide_sense_spots"], eg["antisense_spots"], eg["orientation_ambiguous_spots"]) == (879, 847, 840, 7, 32) and sum(eg["rf_strand_counts"].values()) == 879 and len(g80) == 80, "expressed guides")
    m80, saw19 = 0, False
    for hdr, seq in g80.items():
        check(set(seq) <= set("ACGT") and len(seq) >= 20, f"guide {hdr}")
        m = dict(t.split("=", 1) for t in hdr.split()[1:] if "=" in t)["match"]
        if m != "none":
            m80 += 1
            pid, rest = m.split(":")
            span, lp = rest.split("(len=")
            a, b = map(int, span.split(".."))
            check(b - a == int(lp.rstrip(")")) and probes[pid][a:b] in seq, f"gmatch {hdr}")
        if hdr.startswith("10D_gRNA_019 "):
            saw19 = True
            t17 = "CTGGTCTTTGTCGTTTT"
            check(t17 in seq and probes["10D_cox1_alt5p"][321:338] == t17 and probes["10D_nad5_5p"][17:34] == t17 and probes["10D_nad5_stitched_5p_mid"][17:34] == t17, "g019")
    check(m80 == 45 and saw19, f"top80={m80}")

    # Selected frozen U-del examples & exported count checks; Saanich crosswalk & motif check (full scans upstream)
    uaud, urows, ufa = lj(rd, "rna_10d_u_deficient_audit.json"), rt(rd, "rna_10d_u_deficient_clean_candidates.csv"), rf(id_, "rna_10d_clean_udel_spots.fa")
    tsum = sum(v for k, v in uaud["mapped_fragments_by_gene"].items() if k.startswith("target:"))
    csum = sum(v for k, v in uaud["mapped_fragments_by_gene"].items() if k.startswith("control:"))
    check(uaud["target_total_spots"] == tsum == 706 and uaud["control_total_spots"] == csum == 232 and uaud["target_class1_tskew_spots"] == tsum - uaud["mapped_fragments_by_gene"]["target:nad4"] == 437 and uaud["sibling_bleed_25mer_matches_in_13G_16Ckin_D44"] == 0 and len(urows) == 19 and len(ufa) == 38 and sum(1 for r in urows if r["classification"] in ("compatible_editing_intermediate", "strongly_supported_transition")) == 0, "U-del totals")
    upairs, iso = {}, {"target": set(), "control": set()}
    for hdr, seq in ufa.items():
        check(set(seq) <= set("ACGT") and len(seq) >= 50, f"U-del {hdr}")
        sp, mate = hdr.split()[0].rsplit("_", 1)
        upairs.setdefault(sp, {})[mate] = seq
    for r in urows:
        sp = r["spot_id"]
        check(sp in upairs and "R1" in upairs[sp] and "R2" in upairs[sp], f"U-del pair {sp}")
        pnot, r1, r2 = probes[GENE_TO_PID[r["gene"]]].replace("T", ""), upairs[sp]["R1"], upairs[sp]["R2"]
        check(max(SequenceMatcher(None, ss.replace("T", ""), pnot, autojunk=False).find_longest_match().size for q in (r1, r2) for ss in (q, revcomp(q))) >= 20, f"U-del align {sp}")
        if r["classification"] == "mature_isolated_error":
            iso[r["role"]].add((r1, r2))
    cded = uaud["consistent_deduplication_rev2"]
    rec = lj(rd, "rna_finite_controls_and_denominators.json")["published_denominator_reconciliation"]
    cwr, sfa = rt(rd, "rna_saanich_prjna247822_crosswalk.csv"), rf(id_, "rna_saanich_sister_reads.fa")
    check(len(iso["target"]) == 13 and len(iso["control"]) == 2 and cded["rule_a_spot_level_mapped_counts"]["target_clean_isolated_udel"] == "14/706" and cded["rule_a_spot_level_mapped_counts"]["control_clean_isolated_udel"] == "3/232" and cded["rule_b_exact_distinct_r1_r2_dedup"]["target_clean_isolated_udel"] == "13/681" and cded["rule_b_exact_distinct_r1_r2_dedup"]["control_clean_isolated_udel"] == "2/224", "U-del dedup")
    check(rec["pooled_10d_junction_total"] + rec["excluded_contrary_ends"] == 25 < rec["pooled_10d_preset_minimum"] == 30 and rec["u_deficient_10d_fragments"] + rec["excluded_contrary_ends"] == rec["yoon_paper_excluded_inconsistent_fragments"] == 43 and len(cwr) == 62 and len({r["unique_sample_id"] for r in cwr}) == 46 and sum(1 for r in cwr if r["is_replicate"] == "1") == 16 and sum(1 for r in cwr if r["is_hiseq2500_paired_18"] == "1") == 18 and len(sfa) == 16 and any("CATTTGTTTTGGTTTTTCGGTCATCCTGAGGTGTATGTGATTATT" in s for s in sfa.values()), "denom/Saanich")

    # Coral Fig 6: locally recomputed shift/stratified/LOO tails, 1bp vs 1A, R1+R2 & 22 global Gotoh scores
    cmrna = {k.split()[0]: v for k, v in rf(id_, "rna_coral_assembled_mrnas.fa").items()}
    cgd, car, caud = rf(id_, "rna_coral_mapped_guides.fa"), rf(id_, "rna_coral_arun_extra_reads.fa"), lj(rd, "rna_coral_fig6_audit.json")
    check(cmrna["CORAL_CLEAN_cox1_5_3"][8:] == cmrna["CORAL_CLEAN_cox1_5_4"][1:] and len(cmrna["CORAL_CLEAN_cox1_5_3"][8:]) == 679, "coral 679")
    ebg, c53g, sbg = {}, 0, {}
    for hdr, seq in cgd.items():
        tk = dict(t.split("=", 1) for t in hdr.split()[1:] if "=" in t)
        g, (a, b), L = tk["gene"], map(int, tk["m0"].split("..")), int(tk["len"])
        mt = SequenceMatcher(None, seq, cmrna[g], autojunk=False).find_longest_match()
        check((a, b - a) == (mt.b, mt.size) and b - a == L, f"coral guide {hdr}")
        ebg.setdefault(g, set()).add(a)
        c53g += int(g == "CORAL_CLEAN_cox1_5_3" and a >= 8)
    for hdr in car:
        tk = dict(t.split("=", 1) for t in hdr.split()[1:] if "=" in t)
        sbg.setdefault(tk["gene"], set()).add(int(tk["m0"]))
    check(len(cgd) == 169 and c53g == 45 and len(car) == 40 and sum(len(s) for s in sbg.values()) == 21, "coral counts")
    uexp = sum(len(s) * len(ebg.get(g, set())) / len(cmrna[g]) for g, s in sbg.items())
    obs_ex, cnts = sum(len(s & ebg.get(g, set())) for g, s in sbg.items()), Counter({0: 1})
    for g, sites in sbg.items():
        Lg, E = len(cmrna[g]), ebg.get(g, set())
        sh = Counter((m - e) % Lg for m in sites for e in E)
        dist = Counter(sh.values())
        dist[0] += Lg - len(sh)
        nxt = Counter()
        for x, c1 in cnts.items():
            for y, c2 in dist.items():
                nxt[x + y] += c1 * c2
        cnts = nxt
    cp, ssa = sum(v for k, v in cnts.items() if k >= obs_ex) / sum(cnts.values()), caud["start_site_alignment"]
    check(obs_ex == ssa["exact_guide_3p_end_matches"] == 8 and ssa["total_unique_arun_sites"] == 21 and abs(uexp - 1.123481) < 1e-5 and abs(ssa["expected_by_guide_density"] - uexp) < 1e-4 and abs(cp - 0.00001807) < 1e-7 and abs(ssa["exact_circular_shift_p"] - cp) < 1e-7, "coral shift/unif")

    r2c = caud["rev2_coral_audits"]
    fm, mctrl = r2c["five_denominator_multibase_matrix"], r2c["matched_ordinary_read_start_control"]
    check((fm["all_multi_base_loci"]["fraction_str"], fm["testable_loci_ge1_match"]["fraction_str"], fm["testable_allele_rows"]["fraction_str"], fm["testable_loci_matching_every_observed_allele"]["fraction_str"], fm["all_allele_rows"]["fraction_str"]) == ("2/5", "2/2", "2/3", "1/2", "2/6"), "coral 5 denoms")
    for pool in ("all_ordinary_interior_dedup_1bp", "all_ordinary_full_dedup_1bp", "matched_run_mate_strand_dedup_1bp", "matched_readlen_ge120_dedup_1bp", "ordinary_ge2_reads_dedup_1bp"):
        for flt in ("k16_r1", "k16_r2"):
            rec = mctrl[pool][flt]
            pg = rec["per_gene_strata"]
            st_l = [(v["n_arun"], v["arun_exact"], v["ord_starts"], v["ord_exact"]) for v in pg.values()]
            tna, tha, tno, tho, top1 = sum(x[0] for x in st_l), sum(x[1] for x in st_l), sum(x[2] for x in st_l), sum(x[3] for x in st_l), sum(v["ord_pm1"] for v in pg.values())
            pf, rr, se = pooled_fisher_tail(tha, tna, tho, tno), (tha / tna) / (tho / tno), sum(na * ho / no for na, ha, no, ho in st_l)
            po, pc = conv_hypergeom_tail(st_l, tha, False), conv_hypergeom_tail(st_l, tha, True)
            p1 = conv_hypergeom_tail([(v["n_arun"], 0, v["ord_starts"], v["ord_pm1"]) for v in pg.values()], int(rec["arun_observed_pm1"].split("/")[0]), False)
            check(set(pg) == {"CORAL_CLEAN_cob_1_2", "CORAL_CLEAN_cox1_2_1", "CORAL_CLEAN_cox1_5_3"} and (f"{tha}/{tna}", f"{tho}/{tno}", f"{top1}/{tno}") == (rec["arun_observed_exact"], rec["ordinary_observed_exact"], rec["ordinary_observed_pm1"]) and abs(pf - rec["pooled_fisher_one_sided_p"]) < 1e-12 and abs(rr - rec["pooled_raw_rate_ratio"]) < 1e-3 and abs(se - rec["stratified_expected_out_of_21_exact"]) < 1e-5 and abs(tha / se - rec["fold_enrichment_vs_ordinary_exact"]) < 1e-3 and abs(po - rec["exact_stratified_hypergeom_p_exact"]) < 1e-12 and abs(pc - rec["exact_stratified_cmh_fisher_p_exact"]) < 1e-12 and abs(po - float(rec["exact_stratified_hypergeom_p_exact_fmt"])) <= 5.01e-9 and abs(p1 - rec["exact_stratified_hypergeom_p_pm1"]) < 1e-6, f"coral strata {pool}.{flt}")
    mr1 = mctrl["matched_run_mate_strand_dedup_1bp"]["k16_r1"]
    pg_m, obc = mr1["per_gene_strata"], r2c["one_base_site_ladder_and_control_shifts"]["control_matched_shift_comparison"]
    check(mr1["ordinary_observed_exact"] == "11/207" and abs(mr1["pooled_fisher_one_sided_p"] - 5.2558596e-5) < 1e-9 and abs(mr1["exact_stratified_hypergeom_p_exact"] - 2.058469e-7) < 1e-11 and abs(mr1["exact_stratified_cmh_fisher_p_exact"] - 5.74198e-5) < 1e-9 and abs(obc["p_ge4_of_5_exact_1bp"] - 0.042666) < 1e-5 and abs(obc["p_ge4_of_5_ge1A_expansion"] - 0.002009) < 1e-5, "coral headline/1bp")
    for g_om in ("CORAL_CLEAN_cob_1_2", "CORAL_CLEAN_cox1_2_1", "CORAL_CLEAN_cox1_5_3"):
        sub_s = [(v["n_arun"], v["arun_exact"], v["ord_starts"], v["ord_exact"]) for k, v in pg_m.items() if k != g_om]
        check(abs(conv_hypergeom_tail(sub_s, sum(x[1] for x in sub_s), True) - mr1["leave_one_transcript_out_cmh_fisher"][f"omit_{g_om}"]) < 1e-10, f"coral LOO {g_om}")

    k4 = {k.split()[0]: v for k, v in rf(id_, "rna_coral_4key_spots_full_r1_r2.fa").items()}
    cgd_id = {k.split()[0]: v for k, v in cgd.items()}
    r580, r558, c570 = [v for k, v in car.items() if "SRR31061518.sra.580543" in k][0], [v for k, v in car.items() if "SRR31061517.sra.5589309" in k][0], cmrna["CORAL_CLEAN_cox1_5_3"][570:598]
    check(len(k4) == 8 and k4["SRR31061517.5589309_R1"] == k4["SRR31061517.5589631_R1"] and k4["SRR31061517.5589309_R2"] == k4["SRR31061517.5589631_R2"] and k4["SRR31061518.580543_R1"] != k4["SRR31061518.4312400_R1"] and ("TCATA" + c570) in cgd_id["CORAL_gRNA_163"] and ("AAAAAAAATCATA" + c570) in r580 and "GTTGGTTAGTCACATCCACCGCACTCAAACTAACCAACTGGA" in cgd_id["CORAL_gRNA_083"] and "GTTTCAAAAAACATCCATCGCACTCAAACTAACCAACTGGACGC" in r558, "coral 570/353")

    ccond = lj(rd, "rna_coral_conditional_scoring_exact.json")
    check(all(d["status"].islower() for va in ccond["adjudicate_locus_fixed_endpoint_decisions"].values() for d in va["decisions"]), "coral lowercase")
    cg_cnts = []
    for lk, lval in ccond.items():
        if not lk.startswith("locus_"):
            continue
        for k, v in lval.items():
            if k.startswith("query_"):
                a, b = v["read_offset_0based"]
                for sp in v.get("spots", [v.get("spot")]):
                    check(k4[sp.replace(".sra.", ".")][a:b] == v["seq"], f"query {sp}")
            if k.startswith("conditional_global"):
                cg_cnts.append(len(v))
                for row in v:
                    check(dp_align(row["query_seq"], row["competitor_seq"], "global") == row["model_global_score"] == row["python_gotoh_verified_score"], f"Gotoh {lk}.{row['competitor']}")
                    if row["competitor"] in ("guide_163_exact", "guide_083_literal_356C"):
                        a, b = row["offset_0based"]
                        check(cgd_id[row["source"].split()[0]][a:b] == row["competitor_seq"], f"guide off {row['competitor']}")
    s570 = {r["competitor"]: r["model_global_score"] for r in ccond["locus_570_cox1_5_3"]["conditional_global_results_580543_TCATA"]}
    s353 = {r["competitor"]: r["model_global_score"] for r in ccond["locus_353_cox1_2_1"]["conditional_global_results_CAT"]}
    cits = lj(rd, "citations_verified.json")
    check(cg_cnts == [7, 7, 8] and sum(cg_cnts) == ccond["verification_summary"]["total_global_score_comparisons"] == 22 and (s570["guide_163_exact"], s570["sibling_4312400_CCATA"], s570["foldback_anchored_best_3nt_stem_for_TCATA"], s570["mature_cox1_5_3"]) == (66, 61, 54, 51) and (s353["guide_083_literal_356C"], s353["mature_cox1_2_1_literal_356C"]) == (55, 45) and cits["total"] == cits["verified_count"] == len(cits["citations"]) == 31 and all(c.get("verified") is True and bool(c.get("doi")) for c in cits["citations"]) and {"yoon_2026", "zavadska_2025_phylogenomics", "zavadska_2026_kdna", "hawley_2017", "camacho_2009_blastplus", "katoh_2013_mafft7"} <= {c["key"] for c in cits["citations"]}, "coral scores/citations")


def verify_all(root):
    t0 = time.monotonic()
    nf = verify_manifest(root)
    id_, rd = J(root, "inputs"), J(root, "results")
    probes = {k.split("|")[0]: v for k, v in read_fasta(J(id_, "dna_10d_probes_and_controls.fa")).items()}
    check(len(probes) == 31, f"probes={len(probes)} != 31")
    rl_p, rl_e = verify_suite_a(rd)
    verify_suite_b(id_, rd, rl_p, rl_e, probes)
    verify_suite_c(id_, rd, probes)
    verify_suite_d(rd, probes)
    verify_suite_e(id_, rd, probes)
    print(f"PASS: Conjecture #24 verified ({nf} manifest files, 5 primary-data suites, 31/31 citations) in {time.monotonic() - t0:.2f}s")


def rehash_manifest(root):
    mp = J(root, "results", "sha256_manifest.json")
    mf = json.loads(open(mp, "rb").read().decode("utf-8"))
    for e in mf["files"]:
        raw = open(J(root, e["path"].replace("/", os.sep)), "rb").read()
        e["bytes"], e["sha256"] = len(raw), hashlib.sha256(raw).hexdigest()
    open(mp, "wb").write((json.dumps(mf, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))


def run_self_test(root, temp_parent=None):
    tp = temp_parent or os.path.dirname(os.path.abspath(root))
    os.makedirs(tp, exist_ok=True)
    work, sp = tempfile.mkdtemp(prefix="cc24_selftest_", dir=tp), os.path.abspath(__file__)
    mask_fa = lambda s: "".join(x if x.startswith(">") else re.sub("[ACGT]", "N", x) for x in s.splitlines(keepends=True))
    c_mr1 = lambda j: j["rev2_coral_audits"]["matched_ordinary_read_start_control"]["matched_run_mate_strand_dedup_1bp"]["k16_r1"]

    def ed_txt(d, rel, fn, rehash=True):
        p = J(d, rel.replace("/", os.sep))
        old = open(p, "r", encoding="utf-8").read()
        new = fn(old)
        check(new != old, f"no-op {rel}")
        open(p, "wb").write(new.encode("utf-8"))
        if rehash:
            rehash_manifest(d)

    def ed_js(d, rel, fn):
        p = J(d, rel.replace("/", os.sep))
        obj = json.loads(open(p, "r", encoding="utf-8").read())
        fn(obj)
        open(p, "wb").write((json.dumps(obj, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
        rehash_manifest(d)

    def mut_t1_35(d):
        for fn in ("dna_5run_6track_attrition.tsv", "dna_pooled_attrition_by_gene.tsv"):
            p = J(d, "results", fn)
            lines = open(p, "r", encoding="utf-8").read().splitlines()
            i35 = lines[0].split("\t").index("t1_35")
            for idx in range(1, len(lines)):
                cols = lines[idx].split("\t")
                if "10D_cox1" in cols[:2]:
                    cols[i35] = "1"
                    lines[idx] = "\t".join(cols)
                    break
            open(p, "wb").write(("\n".join(lines) + "\n").encode("utf-8"))
        rehash_manifest(d)

    def mut_chain(j):
        r = j["rna_blind_chaining_benchmark"]["ii_unseeded_rna_blind_search"][-1]
        r["best_vs_cox1"]["eval"]["best_matches_nt"], r["genes_clearing_150nt_97pct"] = 1, []

    h06 = ">06_PE_SPAN_cox1_SRR1191|R1|run=SRR36361191|spot=SRR36361191.sra.15097294.1|hit_mate=1|mean_q=36.35\n"
    muts = [
        ("01_missing_file", "fn", "", lambda d: os.remove(J(d, "inputs", "dna_blast_top_decoys.fa"))),
        ("02_extra_untracked_file", "fn", "", lambda d: open(J(d, "inputs", "rogue_extra.txt"), "wb").write(b"x\n")),
        ("03_crlf_injection", "fn", "", lambda d: (open(J(d, "results", "rna_s9f_sensitivity_controls.csv"), "wb").write(open(J(d, "results", "rna_s9f_sensitivity_controls.csv"), "rb").read().replace(b"\n", b"\r\n")), rehash_manifest(d))),
        ("04_sha256_tamper_unrehashed", "fn", "", lambda d: ed_txt(d, "results/rna_s9f_sensitivity_controls.csv", lambda s: s.replace("suffix36", "suffix37", 1), False)),
        ("05_tampered_pair_count", "tx", "results/dna_5run_sequencing_inventory.csv", lambda s: s.replace("39062029", "39062030", 1)),
        ("06_counterexample_t1_35", "fn", "", mut_t1_35),
        ("07_track4_s6_tampered", "js", "results/dna_track4_guide_decomposition.json", lambda j: j["symmetric_filter_ladder_s0_to_s6"]["pooled_stages"]["S6_S3_plus_rev1_motif_tail_mask_mirrored"]["target"].__setitem__("hits", 600)),
        ("08_conditional_bound_tampered", "js", "results/dna_calibration_and_poisson_bounds.json", lambda j: j["rpb1_deduplication_and_conditional_bounds"]["bounds_by_n_marker"]["distinct_fragments_n14"][0].__setitem__("exact_conditional_binomial_q95", 0.01)),
        ("09_standout_fasta_base", "tx", "inputs/dna_standout_candidates_23.fa", lambda s: s.replace(h06, h06 + "G", 1)),
        ("10_guide_rc_strand_flip", "js", "results/dna_guide_class_split_and_runs.json", lambda j: j["per_run_and_pooled_audit"]["POOLED_ALL"].__setitem__("targets_pos3_18_rc", 1)),
        ("11_wobble_pos25_altered", "tx", "results/dna_guide_pairing_profile_by_pos.tsv", lambda s: s.replace("\n25\twobble_21_29\t5940\t2989\t50.32\t2256\t", "\n25\twobble_21_29\t5940\t2989\t50.32\t200\t", 1)),
        ("12_code4_cob426_miscalled", "js", "results/dna_guide_chaining_and_code4.json", lambda j: [df.__setitem__("effect_code4", "nonsynonymous") for df in j["code4_purifying_selection_audit"]["by_gene"]["10D_cob_stitched_5p_3p"]["core_pos1_20_non_gu_diffs"] if df["pos1"] == 426]),
        ("13_unclipped_gt100_cox1", "js", "results/dna_guide_chaining_and_code4.json", lambda j: j["cox1_rna_informed_tiling"]["POOLED_all_flank<=1mm"]["relaxed_1mm_core"]["homol29"].__setitem__("pct_1603", 101.31)),
        ("14_s9f_probe_tampered", "tx", "inputs/dna_10d_probes_and_controls.fa", lambda s: s.replace("TTCGGTTTTGGTGTTTTCGCT", "TTGGGTTTTGGTGTTTTCGCT", 1)),
        ("15_class2_nad4_composition", "tx", "inputs/dna_10d_probes_and_controls.fa", lambda s: s.replace("TTTAAATGTTTAGACTTTTCAGTACTTATGTTGGTTGTAT", "TTTTTTTGTTTAGACTTTTCAGTACTTATGTTGGTTGTAT", 1)),
        ("16_coral_tcata_tampered", "tx", "inputs/rna_coral_arun_extra_reads.fa", lambda s: s.replace("AAAAAAAATCATA", "AAAAAAAAGGGGG", 1)),
        ("17_coral_global_gotoh_tampered", "js", "results/rna_coral_conditional_scoring_exact.json", lambda j: j["locus_570_cox1_5_3"]["conditional_global_results_580543_TCATA"][1].__setitem__("model_global_score", 64)),
        ("18_black_sea_residual_tampered", "js", "results/dna_black_sea_cox1_tstripped_audit.json", lambda j: j["residual_open_boundary"].__setitem__("hits_after_removing_13_confirmed_bacterial_loci", 100)),
        ("19_loophole1_shift_coral_g010", "tx", "inputs/rna_coral_mapped_guides.fa", lambda s: s.replace("m0=231..263 ", "m0=232..264 ")),
        ("20_loophole2_move_nad7_525_to_526", "tx", "results/rna_10d_blind_leader_junctions.csv", lambda s: s.replace("10D_nad7_5p,525,False,", "10D_nad7_5p,526,False,")),
        ("21_loophole3_set_udel_ntarget_999", "js", "results/rna_10d_u_deficient_audit.json", lambda j: j.__setitem__("target_total_spots", 999)),
        ("22_loophole4_mask_clean_udel_fa", "tx", "inputs/rna_10d_clean_udel_spots.fa", mask_fa),
        ("23_loophole5_mask_top80_guides_fa", "tx", "inputs/rna_10d_expressed_guides_top80.fa", mask_fa),
        ("24_loophole6_coral_density_0_01", "js", "results/rna_coral_fig6_audit.json", lambda j: j["start_site_alignment"].__setitem__("expected_by_guide_density", 0.01)),
        ("25_rev3_mask_55_cox1_t1_30", "tx", "inputs/dna_t1_30_nonguide_records.fa", mask_fa),
        ("26_rev3_polyA_nad7_525_wild_inserts", "js", "results/rna_10d_wild_guide_end_map_and_alt5p.json", lambda j: [x.__setitem__("insert_seq", "A" * len(x["insert_seq"])) for x in next(q for q in j["wild_dna_guide_end_map"]["junctions"] if q["ps0"] == 525)["wild_guides_exact_0bp_at_525"]]),
        ("27_rev3_bs_l01_count_to_1", "js", "results/dna_black_sea_cox1_tstripped_audit.json", lambda j: j["top_20_exact_loci_compact"][0].__setitem__("n_hits_err133", 1)),
        ("28_rev3_chain_572_to_1_clear_genes", "js", "results/dna_guides_rev2_orthology_chaining_and_nulls.json", mut_chain),
        ("29_rev3_coral_stratified_p_0_9", "js", "results/rna_coral_fig6_audit.json", lambda j: c_mr1(j).__setitem__("exact_stratified_hypergeom_p_exact", 0.9)),
        ("30_rev3_chain_path_base_tampered", "js", "results/dna_chaining_paths_exact.json", lambda j: j["paths"][1].__setitem__("assembled_consensus", "A" + j["paths"][1]["assembled_consensus"][1:])),
        ("31_rev3_coral_stratum_ord_tampered", "js", "results/rna_coral_fig6_audit.json", lambda j: c_mr1(j)["per_gene_strata"]["CORAL_CLEAN_cob_1_2"].__setitem__("ord_exact", 1)),
        ("32_rev4_adapter_offset_126", "js", "results/rna_10d_wild_guide_end_map_and_alt5p.json", lambda j: j["nad7_5p_525_fragment_family"]["insert_boundary_check"].__setitem__("preceding_insert_nt", 126)),
        ("33_rev4_coral_loo_tampered", "js", "results/rna_coral_fig6_audit.json", lambda j: c_mr1(j)["leave_one_transcript_out_cmh_fisher"].__setitem__("omit_CORAL_CLEAN_cox1_5_3", 0.5)),
        ("34_rev4_alt5p_bridge4_tampered", "js", "results/rna_10d_wild_guide_end_map_and_alt5p.json", lambda j: j["cox1_alt5p_pair_audit"]["per_pair_boundary_span_hist"]["paired_bridges_count_dist"].__setitem__("4", 1)),
        ("35_rev4_nad7_3p_suffix_tampered", "js", "results/dna_chaining_paths_exact.json", lambda j: j["paths"][3]["nad7_branch_dissection"].__setitem__("suffix_369_437_vs_nad7_3p_0_68_matches", 10)),
    ]

    try:
        ok = 0
        for name, kind, rel, fn in muts:
            dst = J(work, name)
            shutil.copytree(root, dst, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
            ed_js(dst, rel, fn) if kind == "js" else (ed_txt(dst, rel, fn) if kind == "tx" else fn(dst))
            proc = subprocess.run([sys.executable, "-I", "-O", sp, dst], capture_output=True, text=True)
            check(proc.returncode != 0, f"mutation {name} unexpectedly PASSED!")
            print(f"  [REJECTED rc={proc.returncode}] {name}: {(proc.stderr or proc.stdout).strip().splitlines()[-1]}")
            ok += 1
        print(f"SELF-TEST PASS: {ok}/{len(muts)} negative mutations properly rejected under `python -I -O`!")
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    args, st, td, pos, i = sys.argv[1:], False, None, [], 0
    while i < len(args):
        if args[i] == "--self-test":
            st, i = True, i + 1
        elif args[i] == "--temp-dir" and i + 1 < len(args):
            td, i = args[i + 1], i + 2
        else:
            pos.append(args[i])
            i += 1
    root = pos[0] if pos else os.path.dirname(os.path.abspath(__file__))
    run_self_test(root, temp_parent=td) if st else verify_all(root)


if __name__ == "__main__":
    main()
