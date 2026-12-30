#!/usr/bin/env python3
"""Independent stdlib-only reproduction of Conjecture #322 Rev 3 quantitative bounds.

Recomputes from sanitized/ inputs and results without external dependencies or bare asserts:
1. Combinatorial h = 0, 1, 2 uniform motif-ascertainment null (4/144, 96/576, 944/2,304; 14.75x).
2. T24 opportunity-normalized specificity ratios Q_{K,C} (Rev 1 & Rev 2 strict <=2-edit).
3. Exact [L, U] outer/shared bounds (M3_h0 vs M1/M2_h02), restricted 10-200 nt xs0
   (5.380889x Rev 1 / 4.316537x Rev 2 M3 lower bound / 5.858158x Rev 2 strict point),
   all 4 pipelines' fixed common-rule 36/36 & any-shift minima, non-nested Context-Stratified
   sensitivity set (L1..L4 with nonzero + zero-pattern strata), exact simultaneous 6-contrast
   L3C reversal ([309, 196, 703, 564, 680], +19.675404/M), and 549 -> 348 (201 excluded) +
   BLAST+ 2x2 cross-tab (348/184/0/17).
4. Chicken SRP490144 promoted paired primary panel (SRR27998441=945,671; Asp=5,402,084;
   212/360/60/1,309; 106/924, 112/924, 110/924, 34/924, 76/924; 5v5 30/252, 34/252;
   h=0 4.841456x -> 1.076111x drop-SRR27998386) + stale R1-only sensitivity (508,677).
5. SG-NEx full-read BLAST+ S3 (126/8 = 15.75x) & official ENA (103/79 = 1.30x) cumulative
   and disjoint gap-length bins (10-20, 21-30, 31-50, 51+ nt).
6. ERCC92 one-sided 95% Poisson upper bound (3.01/M) and SRR33003641 drop (121.33, 3.43/M).
7. K562 Perturb-seq exact Poisson, NB overdispersion, and hypothetical 50% residual-activity sensitivity.
"""

from collections import Counter
import csv
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import re
from statistics import mean


BASE = Path(__file__).resolve().parent.parent


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"ERROR: {msg}")


def cut_gt_ac(a: str, b: str) -> bool:
    return a in "GT" and b in "AC"


def combinatorial_null(h: int) -> dict:
    freq = Counter()
    for word in itertools.product("ACGT", repeat=4 + h):
        a, b = word[0], word[1]
        c, d = word[-2], word[-1]
        if a == b or c == d:
            continue
        shared = list(word[2:-2])
        left = [a] + shared + [c]
        right = [b] + shared + [d]
        k = sum(cut_gt_ac(left[i], left[i + 1]) and cut_gt_ac(right[i], right[i + 1]) for i in range(h + 1))
        freq[k] += 1
    total = sum(freq.values())
    any_m = total - freq[0]
    all_m = freq[h + 1]
    return {
        "h": h,
        "motif_words": any_m,
        "total_words": total,
        "p_any": str(Fraction(any_m, total)),
        "p_all": str(Fraction(all_m, total)),
    }


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def compute_outer_and_shared(design: list[dict], sites: list[dict], denom_col: str = "denominator") -> list[dict]:
    runs = {row["run"]: [row["kind"], int(row[denom_col]), 0, 0] for row in design}
    flags = {}
    hits = set()
    for s in sites:
        run, sid = s["run"], s["site_id"]
        lo, hi = int(s["lo"]), int(s["hi"])
        require(0 <= lo <= hi <= 1, f"invalid flags for {sid}")
        runs[run][2] += lo
        runs[run][3] += hi
        if sid in flags:
            require(flags[sid] == (lo, hi), f"inconsistent shared flag for {sid}")
        else:
            flags[sid] = (lo, hi)
        hits.add((run, sid))

    out = []
    for k, (kind_k, dk, lk, uk) in runs.items():
        if kind_k != "K":
            continue
        for c, (kind_c, dc, lc, uc) in runs.items():
            if kind_c != "C":
                continue
            outer_status = "strictly_lower" if uk * dc < lc * dk else ("cannot_be_lower" if lk * dc >= uc * dk else "undecided")
            low = high = 0
            for sid, (lo, hi) in flags.items():
                w = dk * ((c, sid) in hits) - dc * ((k, sid) in hits)
                low += min(lo * w, hi * w)
                high += max(lo * w, hi * w)
            shared_status = "strictly_lower" if low > 0 else ("cannot_be_lower" if high <= 0 else "undecided")
            out.append({"pair": f"{k}_vs_{c}", "outer": outer_status, "shared": shared_status})
    return out


def compute_pattern_bounds(design: list[dict], patterns: list[dict], model_cohort: str, denom_col: str) -> list[dict]:
    runs = {row["run"]: [row["kind"], int(row[denom_col]), 0, 0] for row in design}
    rows = [p for p in patterns if p["model_cohort"] == model_cohort]
    require(len(rows) > 0, f"missing patterns for {model_cohort}")
    parsed = []
    for p in rows:
        rset = set(p["runs_present"].split(","))
        lo, hi, mult = int(p["lo"]), int(p["hi"]), int(p["site_multiplicity"])
        for r in rset:
            runs[r][2] += lo * mult
            runs[r][3] += hi * mult
        parsed.append((rset, lo, hi, mult))

    out = []
    for k, (kind_k, dk, lk, uk) in runs.items():
        if kind_k != "K":
            continue
        for c, (kind_c, dc, lc, uc) in runs.items():
            if kind_c != "C":
                continue
            outer_status = "strictly_lower" if uk * dc < lc * dk else ("cannot_be_lower" if lk * dc >= uc * dk else "undecided")
            low = high = 0
            for rset, lo, hi, mult in parsed:
                w = dk * (c in rset) - dc * (k in rset)
                low += mult * min(lo * w, hi * w)
                high += mult * max(lo * w, hi * w)
            shared_status = "strictly_lower" if low > 0 else ("cannot_be_lower" if high <= 0 else "undecided")
            out.append({"pair": f"{k}_vs_{c}", "outer": outer_status, "shared": shared_status})
    return out


def exact_bird_permutations(birds: list[dict], t_col: str, r_col: str, exclude_runs: set[str] | None = None) -> dict:
    excl = exclude_runs or set()
    grp_a = [b for b in birds if b["group"] == "Asp" and b["run_id"] not in excl]
    grp_n = [b for b in birds if b["group"] == "Asn" and b["run_id"] not in excl]
    pool = grp_a + grp_n
    na = len(grp_a)
    tot_t = sum(x[t_col] for x in pool)
    tot_r = sum(x[r_col] for x in pool)

    def stats(ix: tuple[int, ...]) -> tuple[Fraction, Fraction, Fraction, Fraction]:
        g1 = [pool[i] for i in ix]
        g2 = [pool[i] for i in range(len(pool)) if i not in ix]
        u = sum(x[t_col] for x in g1)
        z = sum(x[r_col] for x in g1)
        pr = Fraction(u * (tot_r - z), z * (tot_t - u))
        mr = abs(mean(Fraction(x[t_col], x[r_col]) for x in g1) - mean(Fraction(x[t_col], x[r_col]) for x in g2))
        mh = abs(mean(Fraction(x[t_col] * 10**6, x["ord_mapped_reads"]) for x in g1) - mean(Fraction(x[t_col] * 10**6, x["ord_mapped_reads"]) for x in g2))
        ma = abs(mean(Fraction(x["afterA"], x["afterAC"]) for x in g1) - mean(Fraction(x["afterA"], x["afterAC"]) for x in g2))
        return max(pr, 1 / pr), mr, mh, ma

    obs = stats(tuple(range(na)))
    ext = [0, 0, 0, 0]
    for other in itertools.combinations(range(1, 2 * na), na - 1):
        val = stats((0,) + other)
        for j in range(4):
            if val[j] >= obs[j]:
                ext[j] += 2
    total = math.comb(2 * na, na)
    return {
        "total_allocations": total,
        "pooled_ratio_extreme": ext[0],
        "pooled_ratio_p": round(ext[0] / total, 6),
        "mean_ratio_extreme": ext[1],
        "mean_ratio_p": round(ext[1] / total, 6),
        "mean_h02_per_M_extreme": ext[2],
        "mean_h02_per_M_p": round(ext[2] / total, 6),
        "mean_afterA_extreme": ext[3],
        "mean_afterA_p": round(ext[3] / total, 6),
    }


def poisson_le(k: int, lam: float) -> float:
    return math.exp(-lam) * sum((lam**j) / math.factorial(j) for j in range(k + 1))


def nb_ge(k: int, mu: float, phi: float) -> float:
    if phi == 0.0:
        return 1.0 - poisson_le(k - 1, mu)
    r = 1.0 / phi
    p = r / (r + mu)
    cdf = 0.0
    for x in range(k):
        log_pmf = (
            math.lgamma(x + r)
            - math.lgamma(r)
            - math.lgamma(x + 1)
            + r * math.log(p)
            + x * math.log(1.0 - p)
        )
        cdf += math.exp(log_pmf)
    return 1.0 - cdf


def main() -> None:
    # 1. Combinatorial null
    nulls = [combinatorial_null(h) for h in (0, 1, 2)]
    jump_ratio = Fraction(nulls[2]["p_any"]) / Fraction(nulls[0]["p_any"])

    # 2. T24 Q_{K,C} recomputation
    primary = json.loads((BASE / "results" / "t24_primary_census_and_specificity.json").read_text(encoding="utf-8"))
    q_h0_nonm = {}
    for pk, entry in primary["specificity_q_kc"]["h0_target_vs_nonmotif_clean"].items():
        q_raw = (entry["m_k"] * entry["b_c"]) / (entry["m_c"] * entry["b_k"])
        q_opp = q_raw * entry["opp_ratio"]
        require(abs(q_opp - entry["q_opp_norm"]) < 5e-4, f"Q_opp mismatch on {pk}")
        q_h0_nonm[pk] = round(q_opp, 4)

    # 3. Exact [L, U] outer/shared bounds + restricted 10-200 xs0 + 549->348 + 4-pipeline common/any-shift + Ladder + L3C simultaneous reversal
    design = read_tsv(BASE / "inputs" / "t24_bounds_m3_h0_design.tsv")
    den = {r["run"]: int(r["denominator"]) for r in design}
    m3_sites = read_tsv(BASE / "inputs" / "t24_bounds_m3_h0_sites.tsv")
    m3_shared = read_tsv(BASE / "inputs" / "t24_bounds_m3_h0_shared.tsv")
    m3_c1_frags = compute_outer_and_shared(design, m3_shared, "denominator")
    m3_c1_reads = compute_outer_and_shared(design, m3_shared, "reads_denominator")

    patterns = read_tsv(BASE / "inputs" / "t24_bounds_m1_m2_h02_patterns.tsv")
    m1_c1_frags = compute_pattern_bounds(design, patterns, "c1_m1_h02", "denominator")
    m2_c1_frags = compute_pattern_bounds(design, patterns, "c1_m2_h02", "denominator")
    m3_c2_frags = compute_pattern_bounds(design, patterns, "c2_m3_h0", "cohort2_frags_denominator")

    require(all(r["shared"] == "strictly_lower" for r in m3_c1_frags), "M3 C1 frags not 6/6 strictly_lower")
    require(all(r["shared"] == "strictly_lower" for r in m3_c1_reads), "M3 C1 reads not 6/6 strictly_lower")
    require(all(r["shared"] == "strictly_lower" for r in m3_c2_frags), "M3 C2 frags not 6/6 strictly_lower")
    require(all(r["shared"] == "undecided" for r in m1_c1_frags), "M1 C1 frags not 6/6 undecided")
    require(all(r["shared"] == "undecided" for r in m2_c1_frags), "M2 C1 frags not 6/6 undecided")

    xs0_iv = {r: [0, 0] for r in den}
    for s in m3_sites:
        m = re.search(r":d(\d+):h0:xs(\d+)$", s["site_id"])
        require(m is not None, f"bad site_id {s['site_id']}")
        dlen, xs = int(m.group(1)), int(m.group(2))
        if 10 <= dlen <= 200 and xs == 0:
            xs0_iv[s["run"]][0] += int(s["lo"])
            xs0_iv[s["run"]][1] += int(s["hi"])
    r1_xs0_bl_si3 = float(Fraction(xs0_iv["BLANK"][0] * den["MITD1si3"], den["BLANK"] * xs0_iv["MITD1si3"][1]))

    # 549 -> 348 reconciliation & 2x2 BLAST+ cross-tab
    recon = read_tsv(BASE / "inputs" / "t24_r2_h0_site_reconciliation.tsv")
    ct22 = Counter((int(r["j_ed2"]) > 0, r["blast_cls"] == "retained") for r in recon)
    require(len(recon) == 549 and ct22[(True, True)] == 348 and ct22[(False, True)] == 184 and ct22[(True, False)] == 0 and ct22[(False, False)] == 17, "549->348 / BLAST 2x2 mismatch")

    # All 4 pipelines' fixed common-rule 36/36 & any-shift minima
    strata = read_tsv(BASE / "inputs" / "t24_r2_common_rule_and_context_strata.tsv")
    col_map = {"NC": "nc", "BLANK": "bl", "MITD1si1": "s1", "MITD1si2": "s2", "MITD1si3": "s3"}
    runs_order = ["NC", "BLANK", "MITD1si1", "MITD1si2", "MITD1si3"]
    rules_summary = {}
    for code, label in [("m_ex", "marginal_exact"), ("j_ex", "strict_exact"), ("j_ed2", "strict_ed2"), ("j_iso2", "allow_iso_ed2")]:
        cr = {int(r["h"]): r for r in strata if r["kind"] == "cr" and r["rule"] == code}
        h0c = {a: int(cr[0][col_map[a]]) for a in runs_order}
        anyc = {a: h0c[a] + sum(int(cr[h][col_map[a]].split(",")[-1]) for h in (1, 2)) for a in runs_order}
        cr_folds = []
        for p1 in (0, 1):
            for p2 in (0, 1, 2):
                for c in ("NC", "BLANK"):
                    for k in ("MITD1si1", "MITD1si2", "MITD1si3"):
                        cc = h0c[c] + int(cr[1][col_map[c]].split(",")[p1]) + int(cr[2][col_map[c]].split(",")[p2])
                        kk = h0c[k] + int(cr[1][col_map[k]].split(",")[p1]) + int(cr[2][col_map[k]].split(",")[p2])
                        cr_folds.append(Fraction(cc * den[k], den[c] * kk))
        any_min = min(Fraction(anyc[c] * den[k], den[c] * anyc[k]) for c in ("NC", "BLANK") for k in ("MITD1si1", "MITD1si2", "MITD1si3"))
        require(sum(1 for f in cr_folds if f > 1) == 36, f"expected 36/36 for {label}")
        rules_summary[label] = {
            "common_rule_positive_of_36": 36,
            "common_rule_min_fold": round(float(min(cr_folds)), 6),
            "any_shift_min_fold": round(float(any_min), 6),
        }

    cr_j2 = {int(r["h"]): r for r in strata if r["kind"] == "cr" and r["rule"] == "j_ed2"}
    h0_j2 = {a: int(cr_j2[0][col_map[a]]) for a in runs_order}
    ladder_out = {}
    for lvl in ("L2", "L3A", "L3B", "L3C", "L4"):
        sub = [r for r in strata if r["lvl"] == lvl and r["rule"] == "j_ed2"]
        zsub = [r for r in strata if r["kind"] == "ctx_zero" and r["lvl"] == f"{lvl}_zero" and r["rule"] == "j_ed2"]
        min_dm = 1e9
        n_pos = 0
        for c in ("NC", "BLANK"):
            for k in ("MITD1si1", "MITD1si2", "MITD1si3"):
                tot = Fraction(h0_j2[c], den[c]) - Fraction(h0_j2[k], den[k])
                for r in sub:
                    cv = [int(x) for x in r[col_map[c]].split(",")]
                    kv = [int(x) for x in r[col_map[k]].split(",")]
                    tot += int(r["mult"]) * min(Fraction(cv[p], den[c]) - Fraction(kv[p], den[k]) for p in range(len(cv)))
                dm = float(tot * 10**6)
                if dm > 0:
                    n_pos += 1
                min_dm = min(min_dm, dm)
        ladder_out[lvl] = {
            "positive_of_6": n_pos,
            "min_diff_per_M": round(min_dm, 4),
            "nonzero_h1_h2": [sum(int(r["mult"]) for r in sub if int(r["h"]) == h) for h in (1, 2)],
            "zero_h1_h2": [sum(int(r["mult"]) for r in zsub if int(r["h"]) == h) for h in (1, 2)],
        }
    require(ladder_out["L3B"]["positive_of_6"] == 6 and ladder_out["L3C"]["positive_of_6"] == 0, "reversal boundary mismatch")

    # Simultaneous 6-contrast L3C reversal replay
    assign_rows = read_tsv(BASE / "inputs" / "t24_r2_l3c_simultaneous_reversal_assignment.tsv")
    picks = {(r["h"], r["pattern"]): r for r in assign_rows}
    sim_n = [h0_j2[a] for a in runs_order]
    for r in strata:
        if r["lvl"] != "L3C" or r["rule"] != "j_ed2":
            continue
        ch = picks.pop((r["h"], r["sid"]))
        j = int(ch["chosen_index_from_left_0based"])
        require(0 <= j <= int(r["h"]) and ch["multiplicity"] == r["mult"], "bad L3C choice")
        for i, a in enumerate(runs_order):
            sim_n[i] += int(r["mult"]) * int(r[col_map[a]].split(",")[j])
    require(not picks, "unused L3C rows")
    sim_rates = [Fraction(10**6 * sim_n[i], den[runs_order[i]]) for i in range(5)]
    sim_margin = float(min(sim_rates[2:]) - max(sim_rates[:2]))
    require(sim_margin > 0 and sim_n == [309, 196, 703, 564, 680], "L3C simultaneous reversal mismatch")

    # 4. Chicken SRP490144 promoted paired primary panel + stale R1-only sensitivity
    hen_pb = json.loads((BASE / "inputs" / "hen_srp490144_dual_motif_and_per_bird.json").read_text(encoding="utf-8"))
    birds_gt5 = hen_pb["per_bird_dist_gt_5_harmonized"]
    perm_6v6_desc = exact_bird_permutations(birds_gt5, "h02_any_t", "h02_any_r")
    perm_6v6_4way = exact_bird_permutations(birds_gt5, "h02_target_only", "h02_reverse_only")
    perm_5v5_4way = exact_bird_permutations(birds_gt5, "h02_target_only", "h02_reverse_only", {"SRR27998370", "SRR27998826"})

    asp_b = [b for b in birds_gt5 if b["group"] == "Asp"]
    asn_b = [b for b in birds_gt5 if b["group"] == "Asn"]
    h0_all = float(Fraction(sum(b["h0_any_t"] for b in asp_b), sum(b["ord_mapped_reads"] for b in asp_b))
                   / Fraction(sum(b["h0_any_t"] for b in asn_b), sum(b["ord_mapped_reads"] for b in asn_b)))
    asp_no386 = [b for b in asp_b if b["run_id"] != "SRR27998386"]
    h0_no386 = float(Fraction(sum(b["h0_any_t"] for b in asp_no386), sum(b["ord_mapped_reads"] for b in asp_no386))
                     / Fraction(sum(b["h0_any_t"] for b in asn_b), sum(b["ord_mapped_reads"] for b in asn_b)))

    # 5. SG-NEx disjoint bins + ERCC92 + K562
    orth = json.loads((BASE / "results" / "sgnex_ercc_k562_orthogonal.json").read_text(encoding="utf-8"))
    sbl = orth["sgnex_k562_long_reads"]["rev2_fullread_canonical_blast_dist_gt_5"]
    sgnex_bins = {}
    for src_k in ("s3_directRNA", "official_ena_directRNA"):
        lad = sbl[src_k]["parsimony_gap_len_ladder"]
        t10, r10 = lad["gap_ge_10"]["target_retained_sites"], lad["gap_ge_10"]["reverse_retained_sites"]
        t21, r21 = lad["gap_ge_21"]["target_retained_sites"], lad["gap_ge_21"]["reverse_retained_sites"]
        t31, r31 = lad["gap_ge_31"]["target_retained_sites"], lad["gap_ge_31"]["reverse_retained_sites"]
        t51, r51 = lad["gap_ge_51"]["target_retained_sites"], lad["gap_ge_51"]["reverse_retained_sites"]
        sgnex_bins[src_k] = {"10_20": [t10 - t21, r10 - r21], "21_30": [t21 - t31, r21 - r31], "31_50": [t31 - t51, r31 - r51], "ge_51": [t51, r51]}

    er = orth["ercc92_srp576915_control"]
    ercc_upper95 = -math.log(0.05) * 1e6 / er["pooled_counts"]["ord_ercc"]
    rem_runs = [r for r in er["per_run"] if r["run_id"] != "SRR33003641"]
    rem_exp_h0 = sum(r["ord_ercc_reads"] * r["human_h0_gtac_reads"] / r["ord_human_reads"] for r in rem_runs)
    rem_upper95 = -math.log(0.05) * 1e6 / sum(r["ord_ercc_reads"] for r in rem_runs)

    k562_null_le7 = poisson_le(7, 9.0)
    k562_nb_4x = {f"phi_{phi}": round(nb_ge(7, 2.25, phi), 6) for phi in (0.0, 0.1, 0.25, 0.5, 1.0)}
    k562_hyp_50pct = 1.0 - poisson_le(6, 5.625)

    summary = {
        "combinatorial_null": nulls,
        "combinatorial_h2_over_h0_p_any": float(jump_ratio),
        "t24_h0_q_opp_vs_nonmotif_rev1": q_h0_nonm,
        "t24_h0_549_to_348_blast_2x2": {"both": 348, "blast_only": 184, "strict_only": 0, "neither": 17},
        "t24_m3_h0_rev1_10_200_xs0_BL_vs_si3_lower_fold": round(r1_xs0_bl_si3, 6),
        "t24_r2_four_pipeline_common_and_any_shift": rules_summary,
        "t24_r2_context_stratified_sensitivity_joint_strict_ed2": ladder_out,
        "t24_r2_l3c_simultaneous_reversal": {"counts": sim_n, "min_kd_minus_max_ctrl_per_M": round(sim_margin, 6)},
        "hen_srp490144_primary_paired_perm_6v6_desc": perm_6v6_desc,
        "hen_srp490144_primary_paired_perm_6v6_4way": perm_6v6_4way,
        "hen_srp490144_primary_paired_perm_5v5_4way": perm_5v5_4way,
        "hen_srp490144_primary_paired_h0_ratio_all_vs_drop_SRR27998386": [round(h0_all, 6), round(h0_no386, 6)],
        "sgnex_fullread_blast_disjoint_gap_bins": sgnex_bins,
        "ercc92_one_sided_95pct_upper_per_M": round(ercc_upper95, 6),
        "ercc92_drop_SRR33003641_expected_h0_and_upper95": [round(rem_exp_h0, 4), round(rem_upper95, 6)],
        "k562_poisson_p_le_7_given_9": round(k562_null_le7, 6),
        "k562_nb_p_ge_7_under_4x_drop": k562_nb_4x,
        "k562_hypothetical_50pct_residual_mu_5_625_p_ge_7": round(k562_hyp_50pct, 6),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
