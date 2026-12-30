#!/usr/bin/env python3
"""Standalone offline verifier for Claude Conjecture #322 (MITD1 mRNA deletions, Rev 3).

Pure Python 3.10+ standard library. Zero external dependencies, zero network calls,
and zero bare assert statements (safe under `python -I -O`).
"""

import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import shutil
import tempfile
import time

MAX_FILE_BYTES = 65536


class VerificationError(RuntimeError):
    """Raised whenever any primary-data, manifest, or arithmetic invariant fails."""


def ok(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def near(actual: float, expected: float, tol: float, msg: str) -> None:
    if abs(actual - expected) > tol:
        raise VerificationError(f"{msg}: actual={actual} expected={expected} tol={tol}")


def dna(seq: str, label: str) -> str:
    ok(isinstance(seq, str) and len(seq) > 0 and set(seq) <= set("ACGT"), f"bad DNA {label}")
    return seq


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def orient(row: dict, key: str = "read") -> str:
    s, st = dna(row[key], f"{row.get('case', '?')}.{key}"), row[key + "_strand"]
    ok(st in ("+", "-"), f"bad strand {row.get('case', '?')}.{key}")
    return s if st == "+" else revcomp(s)


def gt_ac(a: str, b: str) -> bool:
    return a in "GT" and b in "AC"


def ac_gt(a: str, b: str) -> bool:
    return a in "AC" and b in "GT"


def enum_dels(window: str, prod: str) -> list[dict]:
    dna(window, "window")
    dna(prod, "product")
    dlen = len(window) - len(prod)
    ok(dlen > 0, "window <= product")
    hits = []
    for i in range(len(prod) + 1):
        j = i + dlen
        if window[:i] + window[j:] != prod:
            continue
        if i == 0 or j == len(window):
            hits.append({"i": i, "j": j, "motif": None, "ac_gt": None})
        else:
            hits.append({
                "i": i, "j": j,
                "motif": gt_ac(window[i - 1], window[i]) and gt_ac(window[j - 1], window[j]),
                "ac_gt": ac_gt(window[i - 1], window[i]) and ac_gt(window[j - 1], window[j]),
            })
    return hits


def comb_null(h: int) -> tuple[int, int, Fraction, Fraction]:
    freq = Counter()
    for w in itertools.product("ACGT", repeat=4 + h):
        a, b, c, d = w[0], w[1], w[-2], w[-1]
        if a == b or c == d:
            continue
        sh = list(w[2:-2])
        lt, rt = [a] + sh + [c], [b] + sh + [d]
        freq[sum(gt_ac(lt[i], lt[i + 1]) and gt_ac(rt[i], rt[i + 1]) for i in range(h + 1))] += 1
    tot = sum(freq.values())
    return tot - freq[0], tot, Fraction(tot - freq[0], tot), Fraction(freq[h + 1], tot)


def r_tsv(p: Path) -> list[dict]:
    with p.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def r_json(p: Path):
    return json.loads(p.read_text(encoding="utf-8"))


def r_jsonl(p: Path) -> list[dict]:
    return [json.loads(ln) for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]


def pois_le(k: int, lam: float) -> float:
    return math.exp(-lam) * sum((lam**j) / math.factorial(j) for j in range(k + 1))


def nb_ge(k: int, mu: float, phi: float) -> float:
    if phi == 0.0:
        return 1.0 - pois_le(k - 1, mu)
    r = 1.0 / phi
    p = r / (r + mu)
    return 1.0 - sum(math.exp(math.lgamma(x + r) - math.lgamma(r) - math.lgamma(x + 1) + r * math.log(p) + x * math.log(1.0 - p)) for x in range(k))


def _fin_bounds(runs: dict, items: list[tuple[set[str], int, int, int]]) -> dict[str, dict]:
    out = {}
    for k, (kk, dk, lk, uk) in runs.items():
        if kk != "K":
            continue
        for c, (kc, dc, lc, uc) in runs.items():
            if kc != "C":
                continue
            ost = "strictly_lower" if uk * dc < lc * dk else ("cannot_be_lower" if lk * dc >= uc * dk else "undecided")
            olo, ohi = Fraction(10**6) * (Fraction(lc, dc) - Fraction(uk, dk)), Fraction(10**6) * (Fraction(uc, dc) - Fraction(lk, dk))
            low = high = 0
            for rset, lo, hi, mult in items:
                w = dk * (c in rset) - dc * (k in rset)
                low += mult * min(lo * w, hi * w)
                high += mult * max(lo * w, hi * w)
            sst = "strictly_lower" if low > 0 else ("cannot_be_lower" if high <= 0 else "undecided")
            out[f"{k}_vs_{c}"] = {
                "c_l_u_d": [lc, uc, dc], "k_l_u_d": [lk, uk, dk],
                "outer": ost, "outer_exact_per_M": [str(olo), str(ohi)],
                "shared": sst, "shared_exact_per_M": [str(Fraction(10**6 * low, dc * dk)), str(Fraction(10**6 * high, dc * dk))],
            }
    return out


def site_bounds(design: list[dict], rows: list[dict], dcol: str) -> dict[str, dict]:
    runs = {}
    for r in design:
        nm, den = r["run"], int(r[dcol])
        ok(nm not in runs and den > 0 and r["kind"] in ("C", "K"), f"bad design {r}")
        runs[nm] = [r["kind"], den, 0, 0]
    seen, flags, by_sid = set(), {}, {}
    for s in rows:
        run, sid, lo, hi = s["run"], s["site_id"], int(s["lo"]), int(s["hi"])
        ok(run in runs and (run, sid) not in seen and 0 <= lo <= hi <= 1, f"bad site {s}")
        seen.add((run, sid))
        runs[run][2] += lo
        runs[run][3] += hi
        if sid in flags:
            ok(flags[sid] == (lo, hi), f"inconsistent shared {sid}")
        else:
            flags[sid] = (lo, hi)
        by_sid.setdefault(sid, set()).add(run)
    return _fin_bounds(runs, [(rs, flags[sid][0], flags[sid][1], 1) for sid, rs in by_sid.items()])


def pat_bounds(design: list[dict], rows: list[dict], mc: str, dcol: str) -> dict[str, dict]:
    runs = {r["run"]: [r["kind"], int(r[dcol]), 0, 0] for r in design}
    sub = [p for p in rows if p["model_cohort"] == mc]
    ok(len(sub) > 0, f"missing patterns {mc}")
    items = []
    for p in sub:
        rset, lo, hi, m = set(p["runs_present"].split(",")), int(p["lo"]), int(p["hi"]), int(p["site_multiplicity"])
        ok(0 <= lo <= hi <= 1 and m > 0, f"bad pattern {p}")
        for r in rset:
            ok(r in runs, f"unknown run {r}")
            runs[r][2] += lo * m
            runs[r][3] += hi * m
        items.append((rset, lo, hi, m))
    return _fin_bounds(runs, items)


def bird_perms(birds: list[dict], t_col: str, r_col: str, excl: set[str] | None = None) -> dict:
    ex = excl or set()
    ga = [b for b in birds if b["group"] == "Asp" and b["run_id"] not in ex]
    gn = [b for b in birds if b["group"] == "Asn" and b["run_id"] not in ex]
    pool, na = ga + gn, len(ga)
    ok(na == len(gn) and na >= 5, f"bad perm sizes {na},{len(gn)}")
    tt, tr = sum(x[t_col] for x in pool), sum(x[r_col] for x in pool)
    arrs = (
        [Fraction(x[t_col], x[r_col]) for x in pool],
        [Fraction(x[t_col] * 10**6, x["ord_mapped_reads"]) for x in pool],
        [Fraction(x["h0_any_t"] * 10**6, x["ord_mapped_reads"]) for x in pool],
        [Fraction(x["afterA"], x["afterAC"]) for x in pool],
        [Fraction(x[t_col], x["h02_total"]) for x in pool],
    )
    sums = [sum(a) for a in arrs]

    def stats(ix):
        u, z = sum(pool[i][t_col] for i in ix), sum(pool[i][r_col] for i in ix)
        pr = Fraction(u * (tr - z), z * (tt - u))
        return (max(pr, 1 / pr),) + tuple(abs(2 * sum(a[i] for i in ix) - sm) / na for a, sm in zip(arrs, sums))

    obs, ext = stats(range(na)), [0] * 6
    for other in itertools.combinations(range(1, 2 * na), na - 1):
        val = stats((0,) + other)
        for j in range(6):
            if val[j] >= obs[j]:
                ext[j] += 2
    tot = math.comb(2 * na, na)
    return {"total": tot, "pr": ext[0], "mr": ext[1], "mh": ext[2], "m0": ext[3], "ma": ext[4], "ms": ext[5]}


# --- Suite A: Manifest, LF/Size, Provenance & T24 QC ---
def verify_suite_a(root: Path) -> dict:
    mp = root / "results" / "sha256_manifest.json"
    ok(mp.is_file(), "missing sha256_manifest.json")
    mb = mp.read_bytes()
    ok(b"\r" not in mb and len(mb) < MAX_FILE_BYTES, "manifest LF/size error")
    man = json.loads(mb.decode("utf-8"))
    ok(man.get("newline_policy") == "lf_only", "manifest newline_policy != lf_only")

    exp_map = {}
    for e in man.get("files", []):
        rel = e["path"]
        ok(rel not in exp_map, f"dup manifest {rel}")
        exp_map[rel] = (int(e["bytes"]), e["sha256"])
    ok(len(exp_map) == man.get("file_count"), "manifest file_count mismatch")

    actual = set()
    for sub in ("inputs", "results", "baselines"):
        sd = root / sub
        ok(sd.is_dir(), f"missing {sub}")
        for p in sorted(sd.rglob("*")):
            if p.is_dir() or "__pycache__" in p.parts:
                continue
            rel = str(p.relative_to(root)).replace("\\", "/")
            if rel != "results/sha256_manifest.json":
                actual.add(rel)
    ok(actual == set(exp_map.keys()), f"manifest set mismatch: miss={sorted(set(exp_map)-actual)} extra={sorted(actual-set(exp_map))}")

    for rel, (eb, es) in sorted(exp_map.items()):
        raw = (root / rel).read_bytes()
        ok(b"\r" not in raw and len(raw) < MAX_FILE_BYTES, f"LF/size error {rel}")
        ok(len(raw) == eb and hashlib.sha256(raw).hexdigest() == es, f"bytes/sha mismatch {rel}")

    prov = r_tsv(root / "inputs" / "runs_provenance.tsv")
    t24_rows = [r for r in prov if r["dataset"] == "t24_primary"]
    t24_map = {
        "BLANK": ("SRX8996157", "SRR12504982", 20623758), "NC": ("SRX8996158", "SRR12504981", 19895280),
        "MITD1si1": ("SRX8996159", "SRR12504980", 23992782), "MITD1si2": ("SRX8996160", "SRR12504979", 20425719),
        "MITD1si3": ("SRX8996161", "SRR12504978", 23119620),
    }
    ok(len(t24_rows) == 5, "expected 5 T24 rows")
    spots = 0
    for r in t24_rows:
        c = r["condition_or_stratum"]
        ok(c in t24_map and (r["experiment_accession"], r["run_accession"], int(r["read_or_spot_count"])) == t24_map[c], f"T24 prov {c}")
        spots += int(r["read_or_spot_count"])
    ok(spots == 108057159, "T24 spot total")

    sg = {r["run_accession"]: r for r in prov if r["dataset"] == "sgnex_k562"}
    ok(len(sg) == 9 and "s3_minus_ena=+405115" in sg["ERR6053088"]["notes"] and sg["ERR6053088"]["ena_url"].startswith("https://ftp.sra.ebi.ac.uk/"), "SG-NEx prov")
    ok(sum(1 for r in prov if r["dataset"] == "ercc92_spikein") == 4, "ERCC92 prov")
    chk = [r for r in prov if r["dataset"] == "chicken_mitd1"]
    r441 = next(r for r in chk if r["run_accession"] == "SRR27998441")
    ok(len(chk) == 22 and int(r441["read_or_spot_count"]) == 2814047 and "ord_mapped=945671" in r441["notes"] and all("adult_female_duodenum" in r["notes"] for r in chk if r["study_accession"] == "SRP490144") and all("Ross_308_male_broiler" in r["notes"] for r in chk if r["study_accession"] == "SRP529646"), "chicken prov")

    qc = r_json(root / "results" / "t24_qc_exposure_and_confounders.json")
    fc = qc["frozen_cohorts"]
    ok(qc["total_paired_spots"] == 108057159 and qc["total_reads"] == 216114318 and fc["cohort1_high_support_protein_coding_genes"] == 3752 and fc["cohort2_all_common_genes"] == 23058, "T24 QC totals")
    ok(fc["gencode_v47_transcripts_total"] == 385659 and fc["added_non_gencode_rrna_decoy_records"] == 2 and fc["added_non_gencode_rrna_decoy_ids"] == ["NR_145819.1", "U13369.1"] and fc["combined_transcript_plus_rrna_index_records"] == 385661, "GENCODE 385659+2 mismatch")
    pfs = qc["platform_forensics_summary"]
    ok("HiSeq X Ten" in pfs["ena_metadata_instrument_model"] and "NovaSeq" in pfs["phred_binning_scope_note"], "Phred scope note")
    rbc = {r["condition"]: r for r in qc["runs"]}
    for c, r in rbc.items():
        ok(r["phred_alphabet_nonzero_bins"] == [2, 11, 25, 37] and r["read_length_bp"] == 150 and r["mate_sync_mismatches"] == 0 and r["adapter_truseq_reads"] > 100000 and r["primer_smartseq2_ispcr_reads"] <= 1, f"QC {c}")
    ok(max(rbc.items(), key=lambda kv: kv[1]["mycoplasma_hyorhinis"]["pair_rpm"])[0] == "MITD1si3", "Mycoplasma peak")
    ifit = {c: r["confounder_marker_rpm"]["IFIT1"] for c, r in rbc.items()}
    ok(max(ifit, key=ifit.get) == "NC" and abs(ifit["NC"] - 64.16) < 1e-3, "IFIT1 overall")
    ok(max(("MITD1si1", "MITD1si2", "MITD1si3"), key=ifit.get) == "MITD1si3" and abs(ifit["MITD1si3"] - 59.73) < 1e-3, "IFIT1 KD")
    ok(qc["ifit1_ranking_summary"]["overall_leader"]["condition"] == "NC" and qc["ifit1_ranking_summary"]["knockdown_leader"]["condition"] == "MITD1si3", "IFIT1 summary")
    ok(rbc["MITD1si2"]["mitd1_expression"]["spliced_exons_residual_pct_vs_nc"] < rbc["MITD1si1"]["mitd1_expression"]["spliced_exons_residual_pct_vs_nc"] < rbc["MITD1si3"]["mitd1_expression"]["spliced_exons_residual_pct_vs_nc"] < 45.0, "MITD1 KD order")
    return {"tracked_files": len(exp_map), "t24_spots": spots}


# --- Suite B: Combinatorial Null & Frozen T24 Read Pairs ---
def verify_suite_b(root: Path) -> dict:
    pri = r_json(root / "results" / "t24_primary_census_and_specificity.json")
    nd = pri["combinatorial_uniform_null"]
    for h, k in ((0, "h0"), (1, "h1"), (2, "h2")):
        am, tot, pa, pl = comb_null(h)
        rec = nd[k]
        ok(rec["motif_words"] == am and rec["total_words"] == tot and Fraction(rec["p_any"]) == pa and Fraction(rec["p_all"]) == pl and (h == 0 or pl == 0), f"null h={h}")
    ok(Fraction(nd["h2"]["p_any"]) / Fraction(nd["h0"]["p_any"]) == Fraction(59, 4), "h2/h0 != 14.75")

    cases = r_jsonl(root / "inputs" / "t24_frozen_read_cases.jsonl")
    ok(len(cases) >= 34, "too few T24 cases")
    seen, c_multi, c_single = set(), set(), set()
    n_mix = n_ord = n_pdx = n_1nt = n_syn = n_ed12 = n_mxo = n_mxo_h12 = n_mpjf = 0

    for r in cases:
        cid = r["case"]
        ok(cid not in seen, f"dup case {cid}")
        seen.add(cid)
        q, mate = orient(r, "read"), orient(r, "mate")
        ok(len(r["read_qual"]) == len(r["read"]) and len(r["mate_qual"]) == len(r["mate"]), f"qual len {cid}")
        win = dna(r["window"], cid)
        rows = enum_dels(win, q)
        ok(len(rows) > 0 and all(a["motif"] is not None for a in rows), f"del enum {cid}")
        h = rows[-1]["i"] - rows[0]["i"]
        ok(h + 1 == len(rows), f"non-contiguous {cid}")
        mh = sum(1 for a in rows if a["motif"])
        all_a = all(min(a["i"], len(q) - a["i"]) >= int(r["min_anchor"]) for a in rows)
        st = "outside_h_0_2" if h > 2 else ("insufficient_anchor_for_some_shifts" if not all_a else ("all_motif" if mh == len(rows) else ("mixed" if mh > 0 else "none_motif")))
        ok(h == int(r["expected_h"]) and mh == int(r["expected_motif_placements"]) and st == r["expected_status"], f"status {cid}")

        if "alternative" in r:
            alt = r["alternative"]
            aseq, rs, ms = dna(alt["sequence"], cid), int(alt["read_start0"]), int(alt["mate_start0"])
            ok(aseq[rs:rs + len(q)] == q and aseq[ms:ms + len(mate)] == mate and r["read_strand"] != r["mate_strand"], f"alt {cid}")
            ok((rs <= ms) if r["read_strand"] == "+" else (ms <= rs), f"alt order {cid}")
            span = max(rs + len(q), ms + len(mate)) - min(rs, ms)
            ok(int(r["span_bounds"][0]) <= span <= int(r["span_bounds"][1]) and r["expected_ordinary_fit"] == "both_reads_in_supplied_alternative", f"alt span {cid}")
            n_ord += 1
            if r["gene_name"] == "PDXDC1" and alt["gene_name"] == "PDXDC2P-NPIPB14P":
                ok(r.get("rev2_site_audit", {}).get("n_spots_joint_strict_ed2") == 0, f"PDXDC1 {cid}")
                n_pdx += 1
        else:
            ok(r["expected_ordinary_fit"] == "none", f"missing alt {cid}")

        cat, aud = r["category"], r.get("rev2_site_audit")
        if cat.startswith("synthetic"):
            n_syn += 1
        elif cat in ("decisive_positive_h0", "r2_clean_multi_spot_h0"):
            ok(h == 0 and st == "all_motif", f"multi h0 {cid}")
            c_multi.add(r["condition"])
        elif cat == "r2_clean_single_spot_h0":
            ok(h == 0 and st == "all_motif" and aud["n_spots_total"] == 1 and aud["n_spots_joint_strict_ed2"] == 1, f"single h0 {cid}")
            c_single.add(r["condition"])
        elif cat == "r2_ordinary_paralog_1_2edit_only":
            ok(aud["n_spots_any_ord_exact"] == 0 and aud["n_spots_any_ord_1_2mm"] >= 1 and aud["n_spots_joint_strict_ed2"] == 0, f"ed12 {cid}")
            n_ed12 += 1
        elif cat == "r2_mixed_clean_and_ordinary_spots":
            ok(aud["n_spots_any_ord_exact"] >= 1 and aud["n_spots_total"] > aud["n_spots_any_ord_exact"], f"mxo {cid}")
            n_mxo += 1
            n_mxo_h12 += int(h in (1, 2))
        elif cat == "r2_marginal_pass_joint_fail":
            ok(h in (1, 2) and (aud["marginal_pass_joint_fail_exact"] == 1 or aud["marginal_pass_joint_fail_ed2"] == 1) and aud["n_spots_joint_strict_ed2"] == 0, f"mpjf {cid}")
            n_mpjf += 1
        elif st == "mixed":
            n_mix += 1
        if len(win) - len(q) == 1:
            ok(mh == 0, f"1-nt {cid}")
            n_1nt += 1

    all5 = {"BLANK", "NC", "MITD1si1", "MITD1si2", "MITD1si3"}
    ok(c_multi == all5 and c_single == all5 and n_mix >= 4 and n_ord >= 3 and n_pdx == 2 and n_1nt >= 2 and n_syn >= 2 and n_ed12 >= 3 and n_mxo >= 3 and n_mxo_h12 >= 2 and n_mpjf >= 4, "incomplete T24 cases")
    return {"frozen_t24_cases_verified": len(cases), "pdxdc_paralog_exhibits": n_pdx, "r2_mixed_ord": n_mxo, "r2_mpjf": n_mpjf}


# --- Suite C: T24 Primary, 549->348, Bounds, 4-Rule, Sensitivity & L3C ---
def verify_suite_c(root: Path) -> dict:
    pri = r_json(root / "results" / "t24_primary_census_and_specificity.json")
    bdoc = r_json(root / "results" / "t24_bounds_rarefaction_and_sensitivity.json")
    arms = ["NC", "BLANK", "MITD1si1", "MITD1si2", "MITD1si3"]
    cmap = {"NC": "nc", "BLANK": "bl", "MITD1si1": "s1", "MITD1si2": "s2", "MITD1si3": "s3"}

    opp = pri["empirical_transcriptome_opportunity_cohort1_buf5"]
    ps = [opp[k]["target_any_classes"] / opp[k]["total_classes"] for k in ("h0", "h1", "h2", "h_gt2")]
    ok(ps[0] < ps[1] < ps[2] < ps[3], "opportunity not monotonic")
    near(ps[2] / ps[0], opp["h2_over_h0_any_opportunity_jump"], 1e-3, "opportunity jump")

    pt1 = pri["primary_table_cohort1"]
    ok(len(pt1) == 30, "expected 30 C1 rows")
    h0_r, h0_tot = {}, 0
    for row in pt1:
        near(1e6 * row["target_any_clean_sites"] / row["eligible_frags"], row["target_any_clean_per_M_frags"], 2e-4, "frag rate")
        near(1e6 * row["target_any_clean_sites"] / row["eligible_reads"], row["target_any_clean_per_M_reads"], 2e-4, "read rate")
        if row["h_group"] == "0":
            c = row["target_any_clean_sites"]
            ok(c == row["target_left_clean_sites"] == row["target_right_clean_sites"] == row["target_unif_clean_sites"] == row["unambig_motif_sites"], "h0 policy")
            h0_r[row["condition"]] = row["target_any_clean_per_M_frags"]
            h0_tot += c
        elif row["h_group"] in ("1", "2", ">2"):
            ok(row["target_unif_clean_sites"] == 0, "uniform != 0")
    ok(h0_tot == 548 and h0_r["MITD1si2"] < h0_r["MITD1si1"] < h0_r["MITD1si3"] < h0_r["BLANK"] < h0_r["NC"], "h0 total/order")

    qc = 0
    for strat, pmap in pri["specificity_q_kc"].items():
        for pk, e in pmap.items():
            qr = (e["m_k"] * e["b_c"]) / (e["m_c"] * e["b_k"])
            near(qr, e["q_raw"], 5e-4, f"Q_raw {strat}:{pk}")
            near(qr * e["opp_ratio"], e["q_opp_norm"], 5e-4, f"Q_opp {strat}:{pk}")
            qc += 1
    ok(qc == 78, "expected 78 Q_KC")

    # Per-site reconciliation of all 549 h=0 sites (549 -> 348, 201 excluded, 2x2 BLAST+, AHNAK)
    recon = r_tsv(root / "inputs" / "t24_r2_h0_site_reconciliation.tsv")
    ok(len(recon) == 549 and len({(r["cond"], r["site_id"]) for r in recon}) == 549, "h0 recon != 549")
    rc_m, rc_je, rc_j2, rc_s1, rc_ji, rc_jm = [Counter() for _ in range(6)]
    ct22, ovl, wf, bl_arm = Counter(), Counter(), Counter(), {a: Counter() for a in arms}
    ah_rows = []
    r2_iv = {k: {a: [0, 0] for a in arms} for k in ("all", "10_200", "10_200_xs0")}
    for r in recon:
        a, dlen, xs = r["cond"], int(r["dlen"]), int(r["xs"])
        j_ex, j_ed2, j_iso, j_mop = int(r["j_ex"]) > 0, int(r["j_ed2"]) > 0, int(r["j_iso2"]) > 0, int(r["j_mop2"]) > 0
        rc_m[a] += 1
        rc_je[a] += int(j_ex)
        rc_j2[a] += int(j_ed2)
        rc_s1[a] += int(j_ed2 and int(r["n_sp"]) == 1)
        rc_ji[a] += int(j_iso)
        rc_jm[a] += int(j_mop)
        ok(int(r["mpjf_ex"]) == 0 and int(r["mpjf_ed2"]) == 0, f"h0 mpjf {r['site_id']}")
        bcls = r["blast_cls"]
        bl_arm[a][bcls] += 1
        ct22[(j_ed2, bcls == "retained")] += 1
        for rk, cond_r in (("all", True), ("10_200", 10 <= dlen <= 200), ("10_200_xs0", 10 <= dlen <= 200 and xs == 0)):
            if cond_r:
                r2_iv[rk][a][0] += int(j_ed2)
                r2_iv[rk][a][1] += 1
        if a == "MITD1si1" and r["gene"] == "AHNAK" and bcls == "ordinary_better":
            ah_rows.append(r)
        if not j_ed2:
            no_u = int(r["uniq"]) == 0
            iso, mloc = no_u and r["ambig"] == "iso", no_u and r["ambig"] != "iso"
            nmop, ord12 = int(r["mop_ex"]) == 0, int(r["ord_r2"]) == 0 or int(r["ord_p2"]) == 0
            ovl["no_unique_spot"] += int(no_u)
            ovl["isoform_only_ambiguity"] += int(iso)
            ovl["multi_locus_ambiguity"] += int(mloc)
            ovl["no_exact_mate_on_product"] += int(nmop)
            ovl["failed_1_2_edit_ordinary_competition"] += int(ord12)
            step = "1a_multi_locus_ambiguity" if mloc else ("1b_isoform_only_ambiguity" if iso else ("2_exact_mate_on_product_only" if nmop else ("3_ordinary_1_2_edit_competition_only" if ord12 else "other")))
            wf[step] += 1

    r2c1 = pri["rev2_same_spot_joint_cohort1"]
    rp = r2c1["rules"]
    for ctr, rkey in ((rc_m, "legacy_marginal_clean_pair_exact"), (rc_je, "joint_strict_exact"), (rc_j2, "joint_strict_ed2"), (rc_ji, "joint_allow_iso_ed2"), (rc_jm, "joint_mate_ed2_ed2")):
        ok([ctr[a] for a in arms] == rp[rkey]["h0_counts_nc_bl_s1_s2_s3"], f"h0 mismatch {rkey}")
    ok([rc_j2[a] for a in arms] == [196, 105, 13, 10, 24] and [rc_s1[a] for a in arms] == rp["joint_strict_ed2"]["h0_single_spot_nc_bl_s1_s2_s3"] == [155, 86, 11, 7, 21], "Rev 2 joint counts mismatch")
    near(rp["joint_strict_ed2"]["min_ctrl_over_max_kd_h0"], 4.9152, 1e-3, "Rev 2 joint minF")

    aud = r2c1["h0_same_spot_failure_and_ambiguity_audit"]
    ahnak = aud["ahnak_mitd1si1_1edit_repeat_catch"]
    ah_sp = {r["rep_spot"] for r in ah_rows}
    ok(len(ah_rows) == 8 and len(ah_sp) == 1 and ahnak["spot_id"] == next(iter(ah_sp)) and ahnak["sites_caught"] == 8 and sorted(ahnak["deletion_lengths_nt"]) == sorted(int(r["dlen"]) for r in ah_rows) and ahnak["provenance_tier"] == "upstream_full_archive_or_external_tool" and ahnak["raw_read_pair_frozen_locally"] is False, "AHNAK spot/provenance mismatch")
    ok(aud["h0_marginal_pass_joint_fail_sites"] == 0 and aud["h0_mixed_clean_ord_sites"] == 0 and aud["excluded_sites_549_to_348_total"] == 201 and aud["ambiguity_source_totals"] == {"unique": 434, "isoform_only": 113, "multi_locus": 2}, "h0 audit mismatch")

    rec_j = bdoc["rev3_h0_same_spot_reconciliation_and_blast_crosstab"]
    ok(rec_j["excluded_sites_total"] == sum(wf.values()) == 201, "201 excluded mismatch")
    for k in ("no_unique_spot", "isoform_only_ambiguity", "multi_locus_ambiguity", "no_exact_mate_on_product", "failed_1_2_edit_ordinary_competition"):
        ok(rec_j["excluded_201_overlapping_reason_counts"][k] == ovl[k], f"overlap {k}")
    for k in ("1a_multi_locus_ambiguity", "1b_isoform_only_ambiguity", "2_exact_mate_on_product_only", "3_ordinary_1_2_edit_competition_only"):
        ok(rec_j["excluded_201_fixed_order_waterfall"]["totals"][k] == wf[k], f"waterfall {k}")
    x22 = rec_j["blast_vs_joint_strict_ed2_2x2_crosstab"]
    ok((x22["pass_both_strict_ed2_and_blast"], x22["pass_blast_only_fail_strict_ed2"], x22["pass_strict_ed2_only_fail_blast"], x22["pass_neither_fail_both"]) == (ct22[(True, True)], ct22[(False, True)], ct22[(True, False)], ct22[(False, False)]) == (348, 184, 0, 17), "BLAST 2x2 mismatch")

    alt2 = pri["rev2_alt2_matched_and_disjoint_repair"]
    ok(alt2["r1_matched_left_right_max_abs_delta"] < 0.00042 and alt2["target_and_alt2_overlap_pct_of_alt2_by_h"]["h0"] == 0.0 and alt2["h02_any_disjoint_max_abs_q_delta"] <= 0.0006, "ALT2 repair")

    design = r_tsv(root / "inputs" / "t24_bounds_m3_h0_design.tsv")
    den = {r["run"]: int(r["denominator"]) for r in design}
    m3_sites, m3_sh = r_tsv(root / "inputs" / "t24_bounds_m3_h0_sites.tsv"), r_tsv(root / "inputs" / "t24_bounds_m3_h0_shared.tsv")
    pats = r_tsv(root / "inputs" / "t24_bounds_m1_m2_h02_patterns.tsv")
    ah_s1 = [s for s in m3_sites if s["run"] == "MITD1si1" and s["site_id"].startswith("chr11:-:62521786-")]
    ok(len(ah_s1) == 8 and all(int(s["lo"]) == 0 and int(s["hi"]) == 1 for s in ah_s1), "8 AHNAK sites")

    def vb(comp, rec, st, lbl):
        ok(len(rec) == 6, lbl)
        for x in rec:
            c = comp[x["pair"]]
            ok(c["c_l_u_d"] == x["c_l_u_d"] and c["k_l_u_d"] == x["k_l_u_d"] and c["outer"] == x["outer"] == st and c["shared"] == x["shared"] == st and c["outer_exact_per_M"] == x["outer_exact_per_M"] and c["shared_exact_per_M"] == x["shared_exact_per_M"], f"{lbl} {x['pair']}")

    m3o, m3s = site_bounds(design, m3_sites, "denominator"), site_bounds(design, m3_sh, "denominator")
    for pk in m3s:
        ok(m3o[pk]["outer_exact_per_M"] == m3s[pk]["outer_exact_per_M"], f"M3 outer {pk}")
    vb(m3s, bdoc["exact_bounds_cohort1_frags"]["M3_h0_ordinary_only"], "strictly_lower", "C1_M3")
    vb(site_bounds(design, m3_sh, "reads_denominator"), bdoc["exact_bounds_cohort1_reads"]["M3_h0_ordinary_only"], "strictly_lower", "C1r_M3")
    vb(pat_bounds(design, pats, "c1_m1_h02", "denominator"), bdoc["exact_bounds_cohort1_frags"]["M1_h02_shift_plus_ordinary"], "undecided", "C1_M1")
    vb(pat_bounds(design, pats, "c1_m2_h02", "denominator"), bdoc["exact_bounds_cohort1_frags"]["M2_h02_shift_only_clean_pair"], "undecided", "C1_M2")
    vb(pat_bounds(design, pats, "c2_m3_h0", "cohort2_frags_denominator"), bdoc["exact_bounds_cohort2_frags"]["M3_h0_ordinary_only"], "strictly_lower", "C2_M3")
    vb(pat_bounds(design, pats, "c2_m1_h02", "cohort2_frags_denominator"), bdoc["exact_bounds_cohort2_frags"]["M1_h02_shift_plus_ordinary"], "undecided", "C2_M1")
    vb(pat_bounds(design, pats, "c2_m2_h02", "cohort2_frags_denominator"), bdoc["exact_bounds_cohort2_frags"]["M2_h02_shift_only_clean_pair"], "undecided", "C2_M2")

    xs0 = {r: [0, 0] for r in den}
    for s in m3_sites:
        m = re.search(r":d(\d+):h0:xs(\d+)$", s["site_id"])
        ok(m is not None, "bad site_id")
        if 10 <= int(m.group(1)) <= 200 and int(m.group(2)) == 0:
            xs0[s["run"]][0] += int(s["lo"])
            xs0[s["run"]][1] += int(s["hi"])
    r1_xs0 = float(Fraction(xs0["BLANK"][0] * den["MITD1si3"], den["BLANK"] * xs0["MITD1si3"][1]))
    rh0 = bdoc["rev2_restricted_h0_bounds"]
    near(r1_xs0, rh0["rev1_m3_reproduction"]["10_200_xs0"]["min_lower_fold_BL_vs_si3"], 1e-5, "R1 xs0")
    near(r1_xs0, 5.380889, 1e-5, "R1 xs0 5.380889")
    for rk in ("all", "10_200", "10_200_xs0"):
        ivm = r2_iv[rk]
        ok(rh0["rev2_m3_joint_ed2"][rk]["lo_hi"] == ivm and rh0["rev2_strict_ed2_point"][rk]["lo_hi"] == {a: [ivm[a][0], ivm[a][0]] for a in arms}, f"R2 iv {rk}")
        near(float(Fraction(ivm["BLANK"][0] * den["MITD1si3"], den["BLANK"] * ivm["MITD1si3"][1])), rh0["rev2_m3_joint_ed2"][rk]["min_lower_fold_BL_vs_si3"], 1e-5, f"R2 M3 {rk}")
        near(float(Fraction(ivm["BLANK"][0] * den["MITD1si3"], den["BLANK"] * ivm["MITD1si3"][0])), rh0["rev2_strict_ed2_point"][rk]["min_lower_fold_BL_vs_si3"], 1e-5, f"R2 pt {rk}")

    # Common-rule 36/36 & exact any-shift reconciliation across ALL 4 pipelines
    strata = r_tsv(root / "inputs" / "t24_r2_common_rule_and_context_strata.tsv")
    crd = bdoc["rev2_common_rule_h02_and_context_ladder"]
    for rc, rfull, rpri in [("m_ex", "marginal_clean_pair_exact", "legacy_marginal_clean_pair_exact"), ("j_ex", "joint_strict_exact", "joint_strict_exact"), ("j_ed2", "joint_strict_ed2", "joint_strict_ed2"), ("j_iso2", "joint_allow_iso_ed2", "joint_allow_iso_ed2")]:
        cr = {int(r["h"]): r for r in strata if r["kind"] == "cr" and r["rule"] == rc}
        h0c = [int(cr[0][cmap[a]]) for a in arms]
        anyc = [h0c[i] + int(cr[1][cmap[arms[i]]].split(",")[-1]) + int(cr[2][cmap[arms[i]]].split(",")[-1]) for i in range(5)]
        ok(h0c == rp[rpri]["h0_counts_nc_bl_s1_s2_s3"] and anyc == rp[rpri]["h02_any_nc_bl_s1_s2_s3"], f"h0/any {rpri}")
        mf, np_ = 1e9, 0
        for p1 in (0, 1):
            for p2 in (0, 1, 2):
                for ci in (0, 1):
                    for ki in (2, 3, 4):
                        cc = h0c[ci] + int(cr[1][cmap[arms[ci]]].split(",")[p1]) + int(cr[2][cmap[arms[ci]]].split(",")[p2])
                        kk = h0c[ki] + int(cr[1][cmap[arms[ki]]].split(",")[p1]) + int(cr[2][cmap[arms[ki]]].split(",")[p2])
                        f = float(Fraction(cc * den[arms[ki]], den[arms[ci]] * kk))
                        np_ += int(f > 1.0)
                        mf = min(mf, f)
        any_mf = min(float(Fraction(anyc[ci] * den[arms[ki]], den[arms[ci]] * anyc[ki])) for ci in (0, 1) for ki in (2, 3, 4))
        rec = crd["common_rule_36_summary_by_rule"][rfull]
        ok(np_ == 36 and rec["common_rule_positive_of_36"] == 36 and rec["any_shift_counts_nc_bl_s1_s2_s3"] == anyc, f"36/36 {rfull}")
        near(mf, rec["common_rule_min_fold"], 1e-4, f"36/36 minF {rfull}")
        near(any_mf, rec["any_shift_min_fold"], 1e-4, f"any minF {rfull}")

    # Context-stratified sensitivity set: L1 projection + nonzero/zero strata counts + pairwise lower bounds
    crj2 = {int(r["h"]): r for r in strata if r["kind"] == "cr" and r["rule"] == "j_ed2"}
    h0j2 = {a: int(crj2[0][cmap[a]]) for a in arms}
    base_l1 = {(h, a, p): int(crj2[h][cmap[a]].split(",")[p]) for h in (1, 2) for a in arms for p in range(h + 1)}
    lmap = {x["level"]: x for x in crd["context_stratified_ladder_joint_strict_ed2"]}

    for code, flvl, epos in [("L1", "Level1_common_by_h", 6), ("L2", "Level2_common_by_h_lengthBin", 6), ("L3A", "Level3A_common_by_h_lengthBin_gc3RY", 6), ("L3B", "Level3B_common_by_h_lengthBin_bnd16", 6), ("L3C", "Level3C_common_by_h_gene", 0), ("L4", "Level4_arbitrary_site_specific", 0)]:
        sub = [crj2[1], crj2[2]] if code == "L1" else [r for r in strata if r["lvl"] == code and r["rule"] == "j_ed2"]
        zrows = [r for r in strata if r["kind"] == "ctx_zero" and r["lvl"] == f"{code}_zero" and r["rule"] == "j_ed2"]
        rec = lmap[flvl]
        for h in (1, 2):
            nz = sum(int(r["mult"]) for r in sub if int(r["h"]) == h)
            zr = sum(int(r["mult"]) for r in zrows if int(r["h"]) == h)
            ok(rec[f"n_strata_h{h}_nonzero"] == nz and rec[f"n_strata_h{h}_zero"] == zr and rec[f"n_strata_h{h}"] == nz + zr, f"strata cnt {flvl} h={h}")
            for a in arms:
                for p in range(h + 1):
                    ok(sum(int(r["mult"]) * int(r[cmap[a]].split(",")[p]) for r in sub if int(r["h"]) == h) == base_l1[(h, a, p)], f"L1 proj {flvl}")
        md, np_ = 1e9, 0
        for c in ("NC", "BLANK"):
            for k in ("MITD1si1", "MITD1si2", "MITD1si3"):
                tot = Fraction(h0j2[c], den[c]) - Fraction(h0j2[k], den[k])
                for r in sub:
                    h_i = int(r["h"])
                    cv, kv = [int(x) for x in r[cmap[c]].split(",")[:h_i + 1]], [int(x) for x in r[cmap[k]].split(",")[:h_i + 1]]
                    tot += int(r["mult"]) * min(Fraction(cv[p], den[c]) - Fraction(kv[p], den[k]) for p in range(h_i + 1))
                dm = float(tot * 10**6)
                np_ += int(dm > 0)
                md = min(md, dm)
        ok(np_ == epos and rec["contrasts_strictly_positive"] == epos, f"ladder {flvl}")
        near(md, rec["min_diff_C_minus_K_per_M"], 1e-3, f"ladder diff {flvl}")
    ok(crd["first_level_allowing_sign_reversal"] == "Level3C_common_by_h_gene" and crd["l3b_encoding_definition"]["n_categories_per_length_bin"] == 16, "L3C/L3B meta")

    # Independent replay of single common L3C simultaneous 6-contrast reversal assignment
    sim_rows = r_tsv(root / "inputs" / "t24_r2_l3c_simultaneous_reversal_assignment.tsv")
    picks = {(r["h"], r["pattern"]): r for r in sim_rows}
    ok(len(picks) == len(sim_rows), "dup L3C pattern")
    sim_n, pix = [h0j2[a] for a in arms], list(itertools.product(range(2), range(2, 5)))
    for r in strata:
        if r["lvl"] != "L3C" or r["rule"] != "j_ed2":
            continue
        key = (r["h"], r["sid"])
        ok(key in picks, f"missing L3C {key}")
        ch = picks.pop(key)
        j, h_i = int(ch["chosen_index_from_left_0based"]), int(r["h"])
        ok(0 <= j <= h_i and ch["multiplicity"] == r["mult"], f"bad L3C {key}")
        vals = [tuple(map(int, r[cmap[a]].split(","))) for a in arms]
        best = min(range(h_i + 1), key=lambda p: sum(Fraction(vals[i][p], den[arms[i]]) - Fraction(vals[k][p], den[arms[k]]) for i, k in pix))
        ok(j == best, f"suboptimal L3C {key}")
        for i in range(5):
            sim_n[i] += int(r["mult"]) * vals[i][j]
    ok(not picks, "unused L3C rows")
    sim_rates = [Fraction(10**6 * sim_n[i], den[arms[i]]) for i in range(5)]
    sim_m = float(min(sim_rates[2:]) - max(sim_rates[:2]))
    srec = crd["l3c_simultaneous_6contrast_reversal"]
    ok(sim_n == srec["assigned_counts_nc_bl_s1_s2_s3"] == [309, 196, 703, 564, 680] and sim_m > 0 and srec["compressed_pattern_rows"] == len(sim_rows), "L3C sim fail")
    near(sim_m, srec["min_kd_minus_max_ctrl_per_M"], 1e-4, "L3C sim margin")

    sens = {r["regime"]: r for r in bdoc["sensitivity_grid"]}
    ok(sens["negative_control_1nt_dels_L150_a15_sp5"]["h0_clean"] == [0, 0, 0, 0, 0] and sens["negative_control_1nt_dels_L150_a15_sp5"]["h02_clean"] == [0, 0, 0, 0, 0], "1-nt != 0")
    for rg, row in sens.items():
        if rg != "negative_control_1nt_dels_L150_a15_sp5":
            ok(row["min_f_h0"] is not None and row["min_f_h0"] >= 4.0, f"sens {rg}")

    cal = bdoc["rev2_hardened_single_spot_calibration"]
    ok(cal["reads_per_site"] == 1 and cal["total_fp_synth_neg"] == 0 and cal["total_fp_empirical_neg"] == 0 and cal["total_wrong_site_calls"] == 3, "calib FP")
    for a, rv in cal["by_arm_joint_strict_ed2"].items():
        ok(0.87 <= rv["recall_h0"] <= 0.94 and 0.87 <= rv["recall_h1"] <= 0.94 and 0.87 <= rv["recall_h2"] <= 0.94 and rv["precision_incl_empirical"] >= 0.998, f"calib {a}")

    bl = bdoc["rev2_canonical_blast_benchmark"]
    recl = bl["h0_target_site_reclassification"]
    for a in arms:
        for ck in ("retained", "ordinary_better", "tied", "mate_incompatible", "other_locus", "unresolved"):
            ok(recl[a][ck] == bl_arm[a][ck], f"BLAST {a}.{ck}")
    ok(sum(recl[a]["retained"] for a in arms) == bl["h0_target_retained_total"] == 532 and recl["MITD1si1"]["ordinary_better"] == 8 and bl["motif_neg_controls_retained_of_250"] == 233 and bl["blinded_random_concordant_of_1000"] == 976, "BLAST totals")
    for c in ("NC", "BLANK"):
        for k in ("MITD1si1", "MITD1si2", "MITD1si3"):
            near(float(Fraction(recl[c]["retained"] * den[k], den[c] * recl[k]["retained"])), bl["recomputed_h0_fold_drops_strict"][f"{k}_vs_{c}"], 1e-4, f"BLAST fold {k}_{c}")
    return {"q_kc_checked": qc, "h0_reconciled": "549->348 (201 excl)", "common_rule_36": "36/36 x 4", "l3c_sim_margin": round(sim_m, 4), "blast_2x2": "348/184/0/17"}


# --- Suite D: Chicken SRP490144 (30 Pos-696, Paired Primary & Stale Sens) ---
def verify_suite_d(root: Path) -> dict:
    hrows = r_jsonl(root / "inputs" / "hen_srp490144_frozen_reads.jsonl")
    hpb = r_json(root / "inputs" / "hen_srp490144_dual_motif_and_per_bird.json")
    hdoc = r_json(root / "results" / "hen_srp490144_conflict_resolution.json")

    ok("srp490144_asp_vs_asn_statistical_tests" not in hdoc and hdoc["withdrawn_pooled_fisher_notice"]["status"] == "withdrawn_not_valid_inference", "pooled Fisher")
    ps22 = hdoc["primary_read_22_bird_summary"]
    ok("logan_mixed_rna_collapse_examples" in ps22 and len(ps22) == 7 and all(k in ("n_birds_total", "srp490144_n_birds", "srp529646_n_birds", "srp490144_diplotype_695_696_reads", "srp529646_diplotype_695_696_reads", "logan_mixed_rna_collapse_examples", "mixed_rna_evidence_note") for k in ps22), "mixed RNA label")
    refs = {r["haplotype"]: r for r in hrows if r["record_type"] == "reference_window"}
    ok(set(refs) == {"TG", "CG", "TA", "CA"}, "chicken refs")
    rseqs = {k: dna(refs[k]["sequence"], k) for k in ("TG", "CG", "TA", "CA")}
    ok(all(len(s) == 300 for s in rseqs.values()) and [i for i in range(300) if rseqs["TG"][i] != rseqs["CG"][i]] == [149] and [i for i in range(300) if rseqs["TG"][i] != rseqs["TA"][i]] == [150] and rseqs["CG"][140:161] == "AAGAGGTCTCGATTATTTTAA", "chicken ref seq")

    c490, sfams, by_bird, sguns = Counter(), {"CG": set(), "TA": set()}, {}, set()
    for r in (x for x in hrows if x["record_type"] == "primary_read"):
        seq = dna(r["sequence"], r["read_id"])
        ok(int(r["codon_phred"]) >= 20, f"low Q {r['read_id']}")
        m = [h for h in ("CG", "TA", "TG", "CA") if f"GGTCT{h}ATTA" in seq]
        ok(len(m) == 1 and m[0] == r["observed_haplotype_695_696"], f"hap {r['read_id']}")
        hap, s0 = m[0], int(r["mrna_start_0based"])
        lo, hi = max(s0, 545), min(s0 + len(seq), 845)
        ok(hi - lo >= 100, f"overlap {r['read_id']}")
        mm = {ch: sum(1 for a, b in zip(seq[lo - s0:hi - s0], rseqs[ch][lo - 545:hi - 545]) if a != b) for ch in rseqs}
        ok(mm[hap] <= 3 and mm[hap] < min(v for k, v in mm.items() if k != hap), f"align {r['read_id']}")
        if r["study"] == "SRP490144":
            c490[hap] += 1
            sfams[hap].add((r["run_id"], int(r["mate"]), r["strand"], s0))
            ok(float(r["blast_mitd1_margin_bits"]) >= 218.0, f"BLAST {r['read_id']}")
            by_bird.setdefault(r["run_id"], Counter())[hap] += 1
            if r["read_id"] in ("SRR27998386.649421", "SRR27998386.1286934"):
                ok("AAGAGGTCTCGATTATTTTAA" in seq and int(r["codon_phred"]) == 37, f"sgun {r['read_id']}")
                sguns.add(r["read_id"])

    ok(sguns == {"SRR27998386.649421", "SRR27998386.1286934"} and c490 == Counter({"CG": 11, "TA": 17}) and len(sfams["CG"]) == 7 and len(sfams["TA"]) == 10, "28-read/start-fam")
    ok(by_bird["SRR27998826"]["CG"] == 3 and by_bird["SRR27998826"]["TA"] == 7 and by_bird["SRR27998370"]["CG"] == 1 and by_bird["SRR27998370"]["TA"] == 2, "mixed RNA collapse")

    parts = [r for r in hrows if r["record_type"] == "partial_pos696_read"]
    ok(len(parts) == 2 and {r["read_id"] for r in parts} == {"SRR27998562.698867", "SRR27998584.744738"}, "2 partial reads")
    for r in parts:
        seq, s0 = dna(r["sequence"], r["read_id"]), int(r["mrna_start_0based"])
        lo, hi = max(s0, 545), min(s0 + len(seq), 845)
        ok(hi - lo >= 140 and sum(1 for a, b in zip(seq[lo - s0:hi - s0], rseqs["TA"][lo - 545:hi - 545]) if a != b) <= 2 and float(r["blast_mitd1_margin_bits"]) >= 218.0, f"partial {r['read_id']}")

    rec = hdoc["mitd1_pos695_696_reconciliation"]
    b_gt5, b_ge5 = hpb["per_bird_dist_gt_5_harmonized"], hpb["per_bird_dist_ge_5_original"]
    ok(len(b_gt5) == 18 and len(b_ge5) == 18, "18 birds")
    rep_s = hpb["srr27998441_repaired_r1r2_sensitivity"]
    b441_gt = next(b for b in b_gt5 if b["run_id"] == "SRR27998441")
    b441_ge = next(b for b in b_ge5 if b["run_id"] == "SRR27998441")
    ok(b441_gt == rep_s["dist_gt_5_repaired"]["srr27998441_repaired_bird"] and b441_ge == rep_s["dist_ge_5_repaired"]["srr27998441_repaired_bird"] and b441_gt["ord_mapped_reads"] == 945671, "repaired SRR27998441 mismatch")
    for dkr, bset in (("dist_gt_5_repaired", b_gt5), ("dist_ge_5_repaired", b_ge5)):
        ok(rep_s[dkr]["asp_group_totals"]["counts"]["N"] == sum(b["ord_mapped_reads"] for b in bset if b["group"] == "Asp") == 5402084, f"repaired Asp N {dkr}")

    zruns = sorted(b["run_id"] for b in b_gt5 if b["raw_g"] + b["raw_a"] == 0)
    ok(len(zruns) == 9 and zruns == sorted(rec["zero_coverage_runs"]) and rec["total_pos696_reads"] == 30 and rec["full_codon_2base_reads"] == 28 and rec["partial_pos696_reads"] == 2, "zero-cov/30-read")

    def c4w(birds, egrp):
        sums = {g: Counter() for g in ("Asp", "Asp/Asn", "Asn")}
        for b in birds:
            t, r_, bo, ne = b["h02_target_only"], b["h02_reverse_only"], b["h02_both_overlap"], b["h02_neither"]
            ok(t + r_ + bo + ne == b["h02_total"] and t + bo == b["h02_any_t"] and r_ + bo == b["h02_any_r"], f"4way {b['run_id']}")
            for k in ("ord_mapped_reads", "h02_target_only", "h02_reverse_only", "h02_both_overlap", "h02_neither", "h02_total"):
                sums[b["group"]][k] += b[k]
        for g, exp in egrp.items():
            for k in ("ord_mapped_reads", "h02_target_only", "h02_reverse_only", "h02_both_overlap", "h02_neither", "h02_total"):
                ok(sums[g][k] == exp[k], f"4way {g}.{k}")

    r2p = hdoc["rev2_four_way_exclusive_and_permutations"]
    c4w(b_gt5, r2p["harmonized_dist_gt_5_primary"]["by_group"])
    c4w(b_ge5, r2p["original_dist_ge_5_sensitivity"]["by_group"])
    ga, gh, gn = [r2p["harmonized_dist_gt_5_primary"]["by_group"][g] for g in ("Asp", "Asp/Asn", "Asn")]
    ok(ga["ord_mapped_reads"] == 5402084 and [ga["h02_target_only"], ga["h02_reverse_only"], ga["h02_both_overlap"], ga["h02_neither"], ga["h02_total"]] == [212, 360, 60, 1309, 1941], "Asp primary")
    ok([gh["h02_target_only"], gh["h02_reverse_only"], gh["h02_both_overlap"], gh["h02_neither"]] == [188, 400, 77, 1457] and [gn["h02_target_only"], gn["h02_reverse_only"], gn["h02_both_overlap"], gn["h02_neither"]] == [134, 348, 68, 1180], "Asp/Asn or Asn")
    near(float(Fraction(212 * 348, 360 * 134)), r2p["harmonized_dist_gt_5_primary"]["pooled_exclusive_ratio_asp_over_asn"], 1e-4, "pooled excl 1.5294")

    pb_map = {b["run_id"]: b for b in b_gt5}
    for b in hdoc["per_bird_primary_results"]:
        if b["study"] == "SRP490144":
            rb = pb_map[b["run_id"]]
            ok(b["ord_mapped_reads"] == rb["ord_mapped_reads"] and b["h0_gtac_sites"] == rb["h0_any_t"], f"pb_prim {b['run_id']}")

    duals = hpb["curated_dual_motif_h02_exhibits"]
    ok(len(duals) >= 10, "dual exhibits")
    oxr_ok = False
    for d in duals:
        lf, ds, rf = dna(d["left_flank20"], d["read_id"]), dna(d["del_seq"], d["read_id"]), dna(d["right_flank20"], d["read_id"])
        ok(len(ds) == int(d["gap_len"]), f"dual gap {d['read_id']}")
        hits = enum_dels(lf + ds + rf, lf + rf)
        h, gt_s, ac_s = hits[-1]["i"] - hits[0]["i"], [i for i, a in enumerate(hits) if a["motif"]], [i for i, a in enumerate(hits) if a["ac_gt"]]
        ok(h == int(d["h"]) and h <= 2 and gt_s == d["gtac_shifts"] and ac_s == d["acgt_shifts"] and gt_s and ac_s, f"dual shift {d['read_id']}")
        if d["read_id"] == "SRR27998370.52200":
            ok(d["gene"] == "OXR1" and d["tx_id"] == "XM_046928754.1" and d["gap_start_0"] == 6505 and d["gap_len"] == 92 and h == 2 and gt_s == [0] and ac_s == [2], "OXR1")
            oxr_ok = True
    ok(oxr_ok, "missing OXR1")

    p6d, p6e = bird_perms(b_gt5, "h02_any_t", "h02_any_r"), bird_perms(b_gt5, "h02_target_only", "h02_reverse_only")
    p5d = bird_perms(b_gt5, "h02_any_t", "h02_any_r", {"SRR27998370", "SRR27998826"})
    p5e = bird_perms(b_gt5, "h02_target_only", "h02_reverse_only", {"SRR27998370", "SRR27998826"})
    rd = r2p["harmonized_dist_gt_5_primary"]
    ok(p6d["total"] == 924 and p6d["pr"] == 110 and p6d["mr"] == 124 and p6d["mh"] == 88 and p6d["m0"] == 420 and p6d["ma"] == 76 and rd["permutations_6v6_924_descriptive"]["pooled_t_over_r_fold"]["extreme_count"] == 110, "6v6 desc perm")
    ok(p6e["pr"] == 106 and p6e["mr"] == 112 and p6e["mh"] == 34 and p6e["ma"] == 76 and rd["permutations_6v6_924_4way_exclusive"]["pooled_t_over_r_fold"]["extreme_count"] == 106 and rd["permutations_6v6_924_4way_exclusive"]["mean_t_over_r_diff"]["extreme_count"] == 112 and rd["permutations_6v6_924_4way_exclusive"]["mean_h02_t_per_M_diff"]["extreme_count"] == 34, "6v6 4way perm")
    ok(p5d["total"] == 252 and p5d["pr"] == 34 and p5e["pr"] == 30 and p5e["mr"] == 34 and rd["permutations_5v5_252_excl_mixed_4way_exclusive"]["pooled_t_over_r_fold"]["extreme_count"] == 30 and rd["permutations_5v5_252_excl_mixed_4way_exclusive"]["mean_t_over_r_diff"]["extreme_count"] == 34, "5v5 perm")

    asp_b, asn_b = [b for b in b_gt5 if b["group"] == "Asp"], [b for b in b_gt5 if b["group"] == "Asn"]
    h0_all = float(Fraction(sum(b["h0_any_t"] for b in asp_b), sum(b["ord_mapped_reads"] for b in asp_b)) / Fraction(sum(b["h0_any_t"] for b in asn_b), sum(b["ord_mapped_reads"] for b in asn_b)))
    a_no = [b for b in asp_b if b["run_id"] != "SRR27998386"]
    h0_no = float(Fraction(sum(b["h0_any_t"] for b in a_no), sum(b["ord_mapped_reads"] for b in a_no)) / Fraction(sum(b["h0_any_t"] for b in asn_b), sum(b["ord_mapped_reads"] for b in asn_b)))
    lev = r2p["single_bird_leverage"]
    near(h0_all, lev["h0_ratio_all_6v6"], 0.002, "hen h0 all")
    near(h0_all, 4.841456, 0.002, "hen h0 4.8415x")
    near(h0_no, lev["h0_ratio_dropping_srr27998386"], 0.002, "drop 386")
    near(h0_no, 1.076111, 0.002, "drop 386 1.0761x")

    st_b = hpb["stale_r1_only_sensitivity"]["dist_gt_5_stale_r1_only"]["srr27998441_stale_r1_bird"]
    ok(st_b["ord_mapped_reads"] == 508677, "stale 441")
    b_stale = [st_b if b["run_id"] == "SRR27998441" else b for b in b_gt5]
    st_doc = r2p["stale_r1_only_sensitivity"]["dist_gt_5_stale_r1_only"]
    c4w(b_stale, st_doc["by_group"])
    ok(bird_perms(b_stale, "h02_target_only", "h02_reverse_only")["pr"] == 98 == st_doc["permutations_6v6_924_4way_exclusive"]["pooled_t_over_r_fold"]["extreme_count"], "stale R1 perm")

    logan = hdoc["logan_168_bird_4study_4haplotype_survey"]
    hb = logan["SRP490144"]["haplotype_birds"]
    ok(sum(v["total"] for v in logan.values()) == 168 and hb["TG_Asp213_ref"] == 0 and hb["CG_Asp213_synC"] == 51 and hb["TA_Asn213"] == 80 and hb["CA_Asn213_synC"] == 0, "Logan 168")
    return {"pos696_reads_verified": 30, "dual_motif_verified": len(duals), "perm_6v6_4way_ext": "106/924", "drop_386_h0": round(h0_no, 4)}


# --- Suite E: SG-NEx 25 Candidates, 25-pt BLAST, Disjoint Bins, ERCC, K562, 25 Refs ---
def verify_suite_e(root: Path) -> dict:
    orth = r_json(root / "results" / "sgnex_ercc_k562_orthogonal.json")
    frozen = r_jsonl(root / "inputs" / "sgnex_and_ercc_frozen_reads.jsonl")

    cnt, tally, ercc_gt, ercc_rep = Counter(), Counter(), 0, set()
    for r in frozen:
        lf, ds, rf = dna(r["left_flank20"], r["read_id"]), dna(r["del_seq"], r["read_id"]), dna(r["right_flank20"], r["read_id"])
        ok(len(ds) == int(r["gap_len"]), f"gap_len {r['read_id']}")
        hits = enum_dels(lf + ds + rf, lf + rf)
        h, ag, aa = hits[-1]["i"] - hits[0]["i"], any(a["motif"] for a in hits), any(a["ac_gt"] for a in hits)
        ok(h + 1 == len(hits) and h == int(r["h"]) and ag == bool(r["is_gt_ac"]) and aa == bool(r["is_ac_gt"]), f"motif/h {r['read_id']}")
        dsn = r["dataset"]
        if dsn in ("sgnex_direct_rna_s3", "sgnex_direct_rna_ena"):
            fseq = dna(r["full_read_seq"], r["read_id"])
            ok(h == 0 and ag != aa and int(r["min_splice_dist"]) > 5 and r["junc_win30"] == lf[-15:] + rf[:15] and len(fseq) == int(r["read_len"]) >= 200 and (r["junc_win30"] in fseq or revcomp(r["junc_win30"]) in fseq), f"full dRNA {r['read_id']}")
            s_del, s_ord = int(r["blast_s_del_raw"]), r["blast_s_ord_best_raw"]
            ok(s_del > 0 and (s_ord is None) == (r["blast_ord_source"] == "none"), f"BLAST score/src {r['read_id']}")
            ok(((s_ord is not None) and (int(s_ord) > s_del - 25)) == (r["blast_parsimony_class"] == "ordinary_better"), f"25-pt BLAST {r['read_id']}")
            tally[f"{r['source_archive']}_{'target' if ag else 'reverse'}_{r['blast_parsimony_class']}"] += 1
        elif dsn == "sgnex_direct_cdna_rt_control":
            ok(h == 0 and (not ag) and aa and r["junc_win30"] == lf[-15:] + rf[:15], f"dcDNA {r['read_id']}")
            cnt[dsn] += 1
        elif dsn == "ercc92_spikein":
            rs, jn = dna(r["read_seq"], r["read_id"]), lf[-10:] + rf[:10]
            ok(jn in rs or revcomp(jn) in rs, f"ERCC junc {r['read_id']}")
            ercc_gt += int(h <= 2 and ag)
            if r["tx_id"] == "ERCC-00002" and h == 6:
                ercc_rep.add("E2_h6")
            if r["tx_id"] == "ERCC-00130" and h == 10:
                ercc_rep.add("E130_h10")
            cnt[dsn] += 1
        else:
            raise VerificationError(f"unknown dataset {dsn}")

    ok(sum(tally.values()) == 25 and cnt["sgnex_direct_cdna_rt_control"] >= 6 and cnt["ercc92_spikein"] >= 12 and ercc_gt == 0 and ercc_rep == {"E2_h6", "E130_h10"}, "orthogonal frozen")

    sg = orth["sgnex_k562_long_reads"]
    ok(sg["by_protocol"]["directRNA"]["total_reads"] + sg["by_protocol"]["directcDNA"]["total_reads"] == sg["total_reads"] == 10439559, "SG-NEx totals")
    e88 = sg["rev2_official_ena_verification_and_s3_diagnosis"]["err6053088_reconciliation"]
    ok(e88["s3_only_barcode08_added"] - e88["ena_only_dropped_or_reassigned"] == e88["net_delta_exact"] == 405115, "ERR6053088 delta")

    sbl = sg["rev2_fullread_canonical_blast_dist_gt_5"]
    fcs = sbl["frozen_candidates_summary"]
    ok(fcs["total_frozen_full_length_drna_candidates"] == 25 and fcs["retained_candidates"] == 21 and fcs["ordinary_better_controls"] == 4 and fcs["breakdown_by_archive_motif_class"] == dict(tally), "25 candidates tally")

    for sk, etot in (("s3_directRNA", (126, 8)), ("official_ena_directRNA", (103, 79))):
        blk = sbl[sk]
        pt, pr = blk["parsimony_pooled_target_sites"]["retained"], blk["parsimony_pooled_reverse_sites"]["retained"]
        ok((pt, pr) == etot, f"BLAST pooled {sk}")
        near(pt / pr, blk["parsimony_retained_t_over_r"], 1e-3, f"BLAST ratio {sk}")
        lad, bins = blk["parsimony_gap_len_ladder"], blk["parsimony_disjoint_gap_len_bins"]
        g = [(lad[f"gap_ge_{th}"]["target_retained_sites"], lad[f"gap_ge_{th}"]["reverse_retained_sites"], lad[f"gap_ge_{th}"]["ratio"]) for th in (10, 21, 31, 51)]
        ok(g[0][:2] == (pt, pr), f"gap10 {sk}")
        for i in range(3):
            ok(g[i][0] >= g[i + 1][0] >= 0 and g[i][1] >= g[i + 1][1] >= 0, f"monotone {sk}")
        for t_, r_, rat in g:
            if r_ == 0:
                ok(rat is None, f"null ratio {sk}")
            else:
                ok(rat is not None, f"ratio {sk}")
                near(t_ / r_, rat, 1e-3, f"ladder ratio {sk}")
        blist = [bins["10_20_nt"], bins["21_30_nt"], bins["31_50_nt"], bins["ge_51_nt"]]
        exp_b = [(g[0][0] - g[1][0], g[0][1] - g[1][1]), (g[1][0] - g[2][0], g[1][1] - g[2][1]), (g[2][0] - g[3][0], g[2][1] - g[3][1]), (g[3][0], g[3][1])]
        for bi, (et, er_) in zip(blist, exp_b):
            ok(bi["target"] == et and bi["reverse"] == er_, f"disjoint bin {sk}")
        ok(sum(b["target"] for b in blist) == pt and sum(b["reverse"] for b in blist) == pr, f"bin sum {sk}")

    er = orth["ercc92_srp576915_control"]
    sn = er["scope_note"].lower()
    ok("disfavor" in sn and "transfer model" in sn and "without excluding" in sn, "ERCC wording")
    ep, er2 = er["pooled_counts"], er["rev2_upper95_and_srr33003641_leverage"]
    ok(ep["ord_ercc"] == 994842 and ep["ord_human"] == 24997807 and ep["ercc_h012_gtac_r"] == 0, "ERCC counts")
    u95 = -math.log(0.05) * 1e6 / ep["ord_ercc"]
    near(u95, er2["one_sided_95pct_poisson_upper_bound_per_M_ord"], 1e-4, "ERCC 3.01/M")
    rem = [r for r in er["per_run"] if r["run_id"] != "SRR33003641"]
    near(sum(r["ord_ercc_reads"] * r["human_h0_gtac_reads"] / r["ord_human_reads"] for r in rem), er2["dropping_srr33003641"]["remaining_expected_ercc_h0"], 0.01, "ERCC 3641 exp")
    near(-math.log(0.05) * 1e6 / sum(r["ord_ercc_reads"] for r in rem), er2["dropping_srr33003641"]["remaining_one_sided_95pct_upper_bound_per_M_ord"], 1e-3, "ERCC 3641 u95")

    k5 = orth["k562_perturbseq_sensitivity"]
    near(pois_le(7, 9.0), k5["nominal_poisson"]["null_E9_p_le_7"], 1e-4, "K562 null")
    near(1.0 - pois_le(6, 2.25), k5["nominal_poisson"]["drop_4x_lam2.25_p_ge_7"], 1e-4, "K562 4x")
    for pk, pv in (("phi=0.0", 0.0), ("phi=0.1", 0.1), ("phi=0.25", 0.25), ("phi=0.5", 0.5), ("phi=1.0", 1.0)):
        near(nb_ge(7, 2.25, pv), k5["nb_overdispersion_at_e9_4x_drop"][pk]["p_ge"], 1e-4, f"K562 NB {pk}")
    hyp = k5["hypothetical_sensitivity_framing"]
    ok(hyp["status"] == "hypothetical_sensitivity_analysis_only", "K562 hyp")
    near(1.0 - pois_le(6, 5.625), hyp["example_50pct_residual_activity_for_4x_full_effect"]["poisson_p_ge_7"], 1e-5, "K562 mu=5.625")

    cit = r_json(root / "results" / "citations_verified.json")
    ok(cit["total_targets"] == 25 and cit["verified_count"] == 25 and len(cit["citations"]) == 25, "25 citations")
    dois = {((c.get("crossref") or {}).get("doi") or (c.get("pubmed") or {}).get("doi") or "").lower() for c in cit["citations"] if c.get("verified") is True}
    for md in ("10.1073/pnas.1206839109", "10.3892/or.2020.7853", "10.1016/j.cell.2022.05.013", "10.1038/s41592-025-02623-4", "10.1093/nar/gkae1078", "10.1038/nmeth.4577", "10.1093/nargab/lqab019"):
        ok(md in dois, f"DOI {md}")
    return {"sgnex_candidates_verified": 25, "ercc_upper95": round(u95, 2), "citations_verified": 25}


def run_all_suites(root: Path) -> dict:
    return {"suite_a": verify_suite_a(root), "suite_b": verify_suite_b(root), "suite_c": verify_suite_c(root), "suite_d": verify_suite_d(root), "suite_e": verify_suite_e(root)}


# --- Negative Self-Test Harness (48 deliberate negative mutations) ---
def refresh_manifest(root: Path) -> None:
    entries = []
    for sub in ("inputs", "results", "baselines"):
        for p in sorted((root / sub).rglob("*")):
            if p.is_dir() or "__pycache__" in p.parts:
                continue
            rel = str(p.relative_to(root)).replace("\\", "/")
            if rel != "results/sha256_manifest.json":
                raw = p.read_bytes()
                entries.append({"path": rel, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()})
    doc = {"schema_version": "conjecture_322_manifest_v3", "newline_policy": "lf_only", "file_count": len(entries), "files": entries}
    (root / "results" / "sha256_manifest.json").write_bytes((json.dumps(doc, indent=2) + "\n").encode("utf-8"))


def write_lf(path: Path, text: str) -> None:
    path.write_bytes(text.replace("\r\n", "\n").replace("\r", "\n").encode("utf-8"))


def run_self_tests(root: Path, temp_dir: Path | None) -> int:
    parent = Path(temp_dir) if temp_dir else None
    if parent is not None:
        parent.mkdir(parents=True, exist_ok=True)
    sb = Path(tempfile.mkdtemp(prefix="cc322_r3_st_", dir=str(parent) if parent else None))
    try:
        def set_path(d: Path, rel: str, path: tuple, val) -> None:
            p = d / rel
            o = json.loads(p.read_text(encoding="utf-8"))
            cur = o
            for k in path[:-1]:
                cur = cur[k]
            cur[path[-1]] = val
            write_lf(p, json.dumps(o, indent=2) + "\n")

        def ml(d: Path, rel: str, fn) -> None:
            p = d / rel
            rows = [json.loads(ln) for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]
            fn(rows)
            write_lf(p, "\n".join(json.dumps(r, separators=(",", ":")) for r in rows) + "\n")

        def mt(d: Path, rel: str, a: str, b: str) -> None:
            p = d / rel
            write_lf(p, p.read_text(encoding="utf-8").replace(a, b, 1))

        qc_p, pr_p, bd_p = "results/t24_qc_exposure_and_confounders.json", "results/t24_primary_census_and_specificity.json", "results/t24_bounds_rarefaction_and_sensitivity.json"
        hn_p, or_p = "results/hen_srp490144_conflict_resolution.json", "results/sgnex_ercc_k562_orthogonal.json"
        fc_p, hr_p, hb_p, sg_p = "inputs/t24_frozen_read_cases.jsonl", "inputs/hen_srp490144_frozen_reads.jsonl", "inputs/hen_srp490144_dual_motif_and_per_bird.json", "inputs/sgnex_and_ercc_frozen_reads.jsonl"
        k_r2c, k_crd = "rev2_same_spot_joint_cohort1", "rev2_common_rule_h02_and_context_ladder"
        k_rec, k_h4w = "rev3_h0_same_spot_reconciliation_and_blast_crosstab", "rev2_four_way_exclusive_and_permutations"
        k_sg, k_sgb = "sgnex_k562_long_reads", "rev2_fullread_canonical_blast_dist_gt_5"
        k_lad, k_cr36, k_gl, k_je = "context_stratified_ladder_joint_strict_ed2", "common_rule_36_summary_by_rule", "parsimony_gap_len_ladder", "joint_strict_ed2"
        d_m3 = "inputs/t24_bounds_m3_h0_design.tsv"

        j_muts = [
            ("m05", False, qc_p, ("total_paired_spots",), 108057158),
            ("m08", True, qc_p, ("runs", 0, "phred_alphabet_nonzero_bins"), [2, 11, 25, 37, 40]),
            ("m09", True, qc_p, ("ifit1_ranking_summary", "overall_leader", "condition"), "MITD1si3"),
            ("m10", True, qc_p, ("frozen_cohorts", "gencode_v47_transcripts_total"), 385661),
            ("m16", True, pr_p, ("combinatorial_uniform_null", "h2", "p_any"), "58/144"),
            ("m17", True, pr_p, ("specificity_q_kc", "h0_target_vs_nonmotif_clean", "MITD1si1_vs_NC", "q_opp_norm"), 0.5),
            ("m18", True, pr_p, ("rev2_alt2_matched_and_disjoint_repair", "r1_matched_left_right_max_abs_delta"), 0.05),
            ("m19", True, pr_p, (k_r2c, "rules", k_je, "h02_any_nc_bl_s1_s2_s3", 1), 112),
            ("m20", True, pr_p, (k_r2c, "h0_same_spot_failure_and_ambiguity_audit", "ahnak_mitd1si1_1edit_repeat_catch", "spot_id"), "20862557"),
            ("m22", True, bd_p, ("rev2_restricted_h0_bounds", "rev2_m3_joint_ed2", "10_200_xs0", "min_lower_fold_BL_vs_si3"), 5.99),
            ("m24", True, bd_p, (k_crd, k_cr36, k_je, "common_rule_min_fold"), 2.5),
            ("m25", True, bd_p, (k_crd, k_cr36, k_je, "any_shift_min_fold"), 1.35),
            ("m26", True, bd_p, (k_crd, k_lad, 3, "contrasts_strictly_positive"), 5),
            ("m27", True, bd_p, (k_crd, k_lad, 4, "n_strata_h1"), 1),
            ("m29", True, bd_p, (k_rec, "excluded_201_fixed_order_waterfall", "totals", "2_exact_mate_on_product_only"), 10),
            ("m30", True, bd_p, (k_rec, "blast_vs_joint_strict_ed2_2x2_crosstab", "pass_blast_only_fail_strict_ed2"), 100),
            ("m31", True, bd_p, ("sensitivity_grid", -1, "h0_clean", 0), 1),
            ("m32", True, bd_p, ("rev2_hardened_single_spot_calibration", "total_fp_synth_neg"), 1),
            ("m33", True, bd_p, ("rev2_canonical_blast_benchmark", "h0_target_site_reclassification", "NC", "retained"), 300),
            ("m36", True, hn_p, ("mitd1_pos695_696_reconciliation", "zero_coverage_runs"), []),
            ("m37", True, hb_p, ("curated_dual_motif_h02_exhibits", 0, "acgt_shifts"), [1]),
            ("m38", True, hb_p, ("per_bird_dist_gt_5_harmonized", 0, "h02_both_overlap"), 99),
            ("m39", True, hb_p, ("srr27998441_repaired_r1r2_sensitivity", "dist_gt_5_repaired", "srr27998441_repaired_bird", "ord_mapped_reads"), 94567),
            ("m40", True, hn_p, (k_h4w, "harmonized_dist_gt_5_primary", "permutations_6v6_924_4way_exclusive", "pooled_t_over_r_fold", "extreme_count"), 12),
            ("m41", True, hn_p, (k_h4w, "single_bird_leverage", "h0_ratio_dropping_srr27998386"), 4.9),
            ("m44", True, or_p, (k_sg, k_sgb, "s3_directRNA", k_gl, "gap_ge_31", "target_retained_sites"), 180),
            ("m45", True, or_p, (k_sg, k_sgb, "official_ena_directRNA", k_gl, "gap_ge_51", "reverse_retained_sites"), 9),
            ("m46", True, or_p, (k_sg, k_sgb, "s3_directRNA", "parsimony_disjoint_gap_len_bins", "10_20_nt", "target"), 99),
            ("m47", True, or_p, ("ercc92_srp576915_control", "rev2_upper95_and_srr33003641_leverage", "dropping_srr33003641", "remaining_expected_ercc_h0"), 10.0),
            ("m48", True, or_p, ("k562_perturbseq_sensitivity", "hypothetical_sensitivity_framing", "example_50pct_residual_activity_for_4x_full_effect", "poisson_p_ge_7"), 0.05),
        ]

        muts = [
            ("m01", False, lambda d: (d / d_m3).unlink()),
            ("m02", False, lambda d: write_lf(d / "inputs/rogue.tsv", "x\n")),
            ("m03", False, lambda d: write_lf(d / "results/rogue.json", "{}\n")),
            ("m04", False, lambda d: (d / d_m3).write_bytes((d / d_m3).read_bytes().replace(b"\n", b"\r\n"))),
            ("m06", True, lambda d: write_lf(d / d_m3, (d / d_m3).read_text(encoding="utf-8") + ("# " + "A" * 66000 + "\n"))),
            ("m07", True, lambda d: mt(d, "inputs/runs_provenance.tsv", "SRR12504982", "SRR12504978")),
            ("m11", True, lambda d: ml(d, fc_p, lambda rs: rs[0].update({"read": ("C" if rs[0]["read"][0] == "A" else "A") + rs[0]["read"][1:]}))),
            ("m12", True, lambda d: ml(d, fc_p, lambda rs: rs[0].update({"expected_h": 1}))),
            ("m13", True, lambda d: ml(d, fc_p, lambda rs: next(r for r in rs if "alternative" in r).update({"mate": "A" * 150}))),
            ("m14", True, lambda d: ml(d, fc_p, lambda rs: next(r for r in rs if r["category"] == "r2_mixed_clean_and_ordinary_spots")["rev2_site_audit"].update({"n_spots_any_ord_exact": 0}))),
            ("m15", True, lambda d: ml(d, fc_p, lambda rs: next(r for r in rs if r["category"] == "r2_marginal_pass_joint_fail")["rev2_site_audit"].update({"n_spots_joint_strict_ed2": 1}))),
            ("m21", True, lambda d: mt(d, "inputs/t24_bounds_m3_h0_shared.tsv", "\t1\t1", "\t0\t1")),
            ("m23", True, lambda d: mt(d, "inputs/t24_bounds_m1_m2_h02_patterns.tsv", "\t1\n", "\t2\n")),
            ("m28", True, lambda d: mt(d, "inputs/t24_r2_l3c_simultaneous_reversal_assignment.tsv", "\t0\n", "\t1\n")),
            ("m34", True, lambda d: ml(d, hr_p, lambda rs: next(r for r in rs if r.get("read_id") == "SRR27998386.649421").update({"sequence": next(r for r in rs if r.get("read_id") == "SRR27998386.649421")["sequence"].replace("AAGAGGTCTCGATTATTTTAA", "AAGAGGTCTTGATTATTTTAA")}))),
            ("m35", True, lambda d: ml(d, hr_p, lambda rs: rs.remove(next(r for r in rs if r.get("read_id") == "SRR27998562.698867")))),
            ("m42", True, lambda d: ml(d, sg_p, lambda rs: rs[0].update({"full_read_seq": "A" * len(rs[0]["full_read_seq"])}))),
            ("m43", True, lambda d: ml(d, sg_p, lambda rs: rs[0].update({"blast_s_ord_best_raw": 1600}))),
        ] + [(nm, rf, (lambda rel_, pth_, val_: lambda d: set_path(d, rel_, pth_, val_))(rel, pth, val)) for nm, rf, rel, pth, val in j_muts]

        rej = 0
        for name, do_ref, fn in muts:
            d = sb / name
            for sub in ("inputs", "results", "baselines"):
                shutil.copytree(root / sub, d / sub, ignore=shutil.ignore_patterns("__pycache__"))
            fn(d)
            if do_ref:
                refresh_manifest(d)
            caught = False
            try:
                run_all_suites(d)
            except VerificationError:
                caught = True
            shutil.rmtree(d, ignore_errors=True)
            if not caught:
                raise SystemExit(f"SELF-TEST ERROR: '{name}' was NOT rejected!")
            rej += 1
        return rej
    finally:
        shutil.rmtree(sb, ignore_errors=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="Standalone verifier for Claude Conjecture #322 (Rev 3).")
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--temp-dir", type=Path, default=None)
    args = ap.parse_args()

    t0 = time.perf_counter()
    try:
        rep = run_all_suites(args.root)
    except VerificationError as exc:
        raise SystemExit(f"VERIFICATION ERROR: {exc}")
    out = {"status": "verified", "elapsed_seconds": round(time.perf_counter() - t0, 3), "suites": rep}
    if args.self_test:
        t1 = time.perf_counter()
        out["self_test_mutations_rejected"] = run_self_tests(args.root, args.temp_dir)
        out["self_test_elapsed_seconds"] = round(time.perf_counter() - t1, 3)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
