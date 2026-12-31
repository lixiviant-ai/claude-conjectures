#!/usr/bin/env python3
"""Standalone zero-dependency baseline replay for Claude Conjecture #4 (Rev 5).

Emits strict RFC-8259 JSON (no non-finite JSON constants) recomputing from inputs/ using Python 3.10+
stdlib only (tested on Python 3.13.5):
  1. AME2020 monoisotopic masses, Unimod 1384 net formula (-C -2H +3O, +33.969094 Da),
     NIST 34S vs 2x13C neutral fine-structure difference (-10.91384054 mDa), exact dipeptide
     formula isomers (P+Hca==D+M_ox, V+Hca==T+M_diox), near-isobar I/L+Hca - D+Y = +3.3713 mDa,
     Dutch I18/L20 M[Ox] tie, Palsa 7829 TA alias (173.092068721 Da), and direct centroid-list
     forensics for scans 12352 (138), 14917 (34; 16 intact + 20 applicable + 4 sulfur-free -SO3),
     and 7217 (217).
  2. Positional-isomer subset S4 subseteq S3 U S7 (22/22, 30 union, 8 distinguishing flank ions).
  3. Dual-floor Fig 5a scan=14281 bounds from raw 385 peaks: saved p10 (+-50 m/z rounded 0.1)
     AND literal median (+-50 m/z), exact unrounded r<=2 and r<=4 fractions, outward 1e-4 grid
     bounds, interior point (13/20, 0, 7/20), and exact boundary point (3844481/6064577, 0, 2220096/6064577).
  4. Scan-level Palsa site-table replays & deletions (incl. unresolved/excluded counts),
     full 16-combination worst-case assignment sensitivity (8017/9094/14917 x excl/retain 12352),
     and descriptive protein subsets (5/10 dual-codon X-proteins; drop top 2 X-proteins).
  5. Dutch site-level Fisher panels (strict & isowin, both_as_X and omit_both) & transition sums,
     plus Palsa 11-locus DNA exact sums (243 hits, 235 locus-pairs, 227 Q20 codons, 203 Q20 spans).
  6. Palsa neutral-loss Fisher tests (H2SO3-only & both channels, full and excluding 8360).
  7. Palsa 105-envelope 34S MS1 complete 9-row exploratory table, 12 vs 18 primary mass defect,
     54/105 apex >=250k count, 11 omitted primary scan IDs, protein medians, per-X median, LOPO.
  8. GTDB R232 90-genome pooled & median whole-proteome GAA/AAA fractions, catalytic GAA vs
     AAA-Lys (full, drop genus 67-14, and within-carrier vs invariant), and all 5 codon families.
"""

from __future__ import annotations

import csv
import json
import math
import re
import statistics
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from itertools import product
from pathlib import Path

# AME2020 / IUPAC monoisotopic atomic masses
MASS_H = 1.00782503223
MASS_C = 12.00000000000
MASS_N = 14.00307400443
MASS_O = 15.99491461957
MASS_S32 = 31.9720711744
MASS_S34 = 33.967867004
MASS_CL35 = 34.968852682
MASS_PROTON = 1.007276466621
MASS_H2O = 2 * MASS_H + MASS_O
MASS_NH3 = MASS_N + 3 * MASS_H
MASS_SO3 = MASS_S32 + 3 * MASS_O
MASS_13C_DIFF = 1.00335483507
NIST_34S_MINUS_2X13C_MDA = (
    (Decimal("33.967867004") - Decimal("31.9720711744"))
    - 2 * (Decimal("13.00335483507") - Decimal("12"))
) * Decimal("1000")

AA_FORMULAS: dict[str, tuple[int, int, int, int, int]] = {
    "A": (3, 5, 1, 1, 0), "R": (6, 12, 4, 1, 0), "N": (4, 6, 2, 2, 0), "D": (4, 5, 1, 3, 0),
    "C": (3, 5, 1, 1, 1), "E": (5, 7, 1, 3, 0), "Q": (5, 8, 2, 2, 0), "G": (2, 3, 1, 1, 0),
    "H": (6, 7, 3, 1, 0), "I": (6, 11, 1, 1, 0), "L": (6, 11, 1, 1, 0), "K": (6, 12, 2, 1, 0),
    "M": (5, 9, 1, 1, 1), "F": (9, 9, 1, 1, 0), "P": (5, 7, 1, 1, 0), "S": (3, 5, 1, 2, 0),
    "T": (4, 7, 1, 2, 0), "W": (11, 10, 2, 1, 0), "Y": (9, 9, 1, 2, 0), "V": (5, 9, 1, 1, 0),
}


def formula_mass(c: int, h: int, n: int, o: int, s: int) -> float:
    return c * MASS_C + h * MASS_H + n * MASS_N + o * MASS_O + s * MASS_S32


AA_MASS = {aa: formula_mass(*f) for aa, f in AA_FORMULAS.items()}
HCA_RESIDUE_MASS = formula_mass(4, 7, 1, 4, 1)
AA_MASS["X"] = HCA_RESIDUE_MASS
DELTA_HCA_VS_E = HCA_RESIDUE_MASS - AA_MASS["E"]
DELTA_H35CL = MASS_H + MASS_CL35
DELTA_H35CL_MINUS_HCA = DELTA_H35CL - DELTA_HCA_VS_E
DELTA_HCA_VS_M = HCA_RESIDUE_MASS - AA_MASS["M"]
UNIMOD_1384_NET_MET = -MASS_C - 2 * MASS_H + 3 * MASS_O
DELTA_M_OX = MASS_O
DELTA_M_DIOX = 2 * MASS_O


def fragment_masses_z(seq: str, mod_map: dict[int, float], z: int = 1) -> dict[str, float]:
    n = len(seq)
    masses = [AA_MASS[ch] + mod_map.get(i + 1, 0.0) for i, ch in enumerate(seq)]
    out: dict[str, float] = {}
    pref = 0.0
    for i in range(1, n):
        pref += masses[i - 1]
        out[f"b{i}"] = pref / z + MASS_PROTON
    suff = 0.0
    for i in range(1, n):
        suff += masses[n - i]
        out[f"y{i}"] = (suff + MASS_H2O) / z + MASS_PROTON
    return out


def fragment_masses_z1(seq: str, mod_map: dict[int, float]) -> dict[str, float]:
    return fragment_masses_z(seq, mod_map, 1)


def ppm_err(obs: float, theo: float) -> float:
    return (obs - theo) / theo * 1e6


def best_peak(peaks: list[tuple[float, float]], theo: float, tol_ppm: float = 15.0) -> tuple[float, float, float] | None:
    hits = [(mz, inten, ppm_err(mz, theo)) for mz, inten in peaks if abs(ppm_err(mz, theo)) <= tol_ppm]
    return max(hits, key=lambda t: t[1]) if hits else None


def load_simple_peaks(path: Path) -> list[tuple[float, float]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return [(float(r["mz"]), float(r["intensity"])) for r in csv.DictReader(f, delimiter="\t")]


def fisher_strict_json(a: int, b: int, c: int, d: int) -> dict[str, object]:
    """Hypergeometric Fisher test emitting strict RFC-8259 JSON (no non-finite constants)."""
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    denom = math.comb(n, c1)

    def prob(x: int) -> float:
        return math.comb(r1, x) * math.comb(r2, c1 - x) / denom

    lo, hi = max(0, c1 - r2), min(r1, c1)
    p_obs = prob(a)
    p_greater = min(1.0, sum(prob(x) for x in range(a, hi + 1)))
    p_two = min(1.0, sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs * (1.0 + 1e-12)))
    if b > 0 and c > 0:
        or_val: float | None = round((a * d) / (b * c), 6)
        no_fin = False
    else:
        or_val = None
        no_fin = True
    return {
        "table": [[a, b], [c, d]],
        "odds_ratio": or_val,
        "no_finite_ratio": no_fin,
        "ratio_label": "No finite ratio (zero denominator cell)" if no_fin else f"{or_val:.6f}",
        "p_greater": p_greater,
        "p_two_sided": p_two,
    }


def mwu_both_methods(xs: list[float], ys: list[float]) -> dict[str, object]:
    """Compute Mann-Whitney U with both no-tie exact DP tail and continuity-corrected normal tail."""
    n1, n2 = len(xs), len(ys)
    combined = [(v, 0) for v in xs] + [(v, 1) for v in ys]
    combined.sort(key=lambda t: t[0])
    ranks = [0.0] * (n1 + n2)
    tie_counts: list[int] = []
    i = 0
    while i < len(combined):
        j = i + 1
        while j < len(combined) and combined[j][0] == combined[i][0]:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        for k in range(i, j):
            ranks[k] = avg_rank
        if j - i > 1:
            tie_counts.append(j - i)
        i = j
    r1 = sum(ranks[k] for k in range(len(combined)) if combined[k][1] == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    u_min = min(u1, n1 * n2 - u1)

    n = n1 + n2
    tie_corr = sum(t * t * t - t for t in tie_counts) / (n * (n - 1)) if n > 1 else 0.0
    mu = n1 * n2 / 2.0
    sigma = math.sqrt(n1 * n2 * ((n + 1) - tie_corr) / 12.0)
    if sigma == 0.0:
        p_norm = 1.0
    else:
        z = (abs(u1 - mu) - 0.5) / sigma
        p_norm = math.erfc(max(0.0, z) / math.sqrt(2.0))

    p_exact: float | None = None
    if not tie_counts:
        u_cap = int(round(u_min))
        dp = [[0] * (u_cap + 1) for _ in range(n1 + 1)]
        dp[0][0] = 1
        for k in range(1, n + 1):
            hi_i = min(k, n1)
            for i0 in range(hi_i, 0, -1):
                shift = k - i0
                if shift <= u_cap:
                    prev = dp[i0 - 1]
                    cur = dp[i0]
                    for u in range(shift, u_cap + 1):
                        cur[u] += prev[u - shift]
        tail = sum(dp[n1]) / math.comb(n, n1)
        p_exact = min(1.0, 2.0 * tail)
    return {
        "U": u1,
        "has_ties": bool(tie_counts),
        "p_two_sided_exact": p_exact,
        "p_two_sided_normal_cc": p_norm,
    }


def local_quantile_frac(peaks_f: list[tuple[Fraction, Fraction]], center_mz: Fraction, q: Fraction) -> Fraction:
    vals = sorted(inten for mz, inten in peaks_f if abs(mz - center_mz) <= 50)
    h = (len(vals) - 1) * q
    k = int(h)
    return vals[k] + (h - k) * (vals[k + 1] - vals[k])


def match_peak_frac(peaks_f: list[tuple[Fraction, Fraction]], theo: Fraction, tol_ppm: int = 15) -> Fraction:
    return max((inten for mz, inten in peaks_f if abs(mz - theo) * 1000000 <= tol_ppm * theo), default=Fraction(0))


def evaluate_floor_model(
    peaks_f: list[tuple[Fraction, Fraction]],
    cuts: list[dict[str, object]],
    mode: str,
) -> dict[str, object]:
    out: dict[str, object] = {}
    x3_w, x4_w, x7_w = Fraction(13, 20), Fraction(0), Fraction(7, 20)
    for mult in (1, 2, 3):
        upper_r2, lower_r2 = Fraction(1), Fraction(0)
        upper_r4, lower_r4 = Fraction(1), Fraction(0)
        max_q3, max_q46 = Fraction(0), Fraction(0)
        w_ok = True
        for r in cuts:
            m_x4 = Fraction(str(r["mz_x4_z1"]))
            m_alt = Fraction(str(r["mz_alt_z1"]))
            if mode == "p10_50mz_rounded_0p1":
                n_x4 = Fraction(str(round(float(local_quantile_frac(peaks_f, m_x4, Fraction(1, 10))), 1)))
                n_alt = Fraction(str(round(float(local_quantile_frac(peaks_f, m_alt, Fraction(1, 10))), 1)))
            else:
                n_x4 = local_quantile_frac(peaks_f, m_x4, Fraction(1, 2))
                n_alt = local_quantile_frac(peaks_f, m_alt, Fraction(1, 2))
            q = max(Fraction(0), match_peak_frac(peaks_f, m_x4) - mult * n_x4) / (mult * n_alt)
            if r["cut_k"] == 3:
                max_q3 = max(max_q3, q)
                b2 = Fraction(2) / (Fraction(2) + q)
                b4 = Fraction(4) / (Fraction(4) + q)
                upper_r2 = min(upper_r2, b2)
                upper_r4 = min(upper_r4, b4)
                if mult == 3 and x3_w > b4:
                    w_ok = False
            else:
                max_q46 = max(max_q46, q)
                b2 = q / (Fraction(2) + q)
                b4 = q / (Fraction(4) + q)
                lower_r2 = max(lower_r2, b2)
                lower_r4 = max(lower_r4, b4)
                if mult == 3 and (x3_w + x4_w) < b4:
                    w_ok = False
        rcrit = math.sqrt(float(max_q3 * max_q46))
        min_x4_r2 = max(Fraction(0), lower_r2 - upper_r2)
        min_x4_r4 = max(Fraction(0), lower_r4 - upper_r4)
        out_lo4 = Fraction(math.floor(10000 * lower_r4), 10000)
        out_hi4 = Fraction(math.ceil(10000 * upper_r4), 10000)
        entry: dict[str, object] = {
            "rcrit": round(rcrit, 7),
            "r2_lower_exact": str(lower_r2),
            "r2_upper_exact": str(upper_r2),
            "r2_min_x4_exact": str(min_x4_r2),
            "r2_min_x4_pct": round(float(min_x4_r2) * 100.0, 4),
            "r4_upper_x3_exact": str(upper_r4),
            "r4_upper_x3": round(float(upper_r4), 7),
            "r4_lower_x3_plus_x4_exact": str(lower_r4),
            "r4_lower_x3_plus_x4": round(float(lower_r4), 7),
            "r4_min_x4_exact": str(min_x4_r4),
            "r4_min_x4_pct": round(float(min_x4_r4) * 100.0, 4),
            "r4_no_x4_feasible": bool(lower_r4 <= upper_r4),
            "r4_outward_1e4_interval": [str(out_lo4), str(out_hi4)],
            "r4_outward_1e4_min_x4": str(max(Fraction(0), out_lo4 - out_hi4)),
        }
        if mult == 3:
            entry["zero_x4_13_20_feasible"] = w_ok
            entry["zero_x4_13_20_y6_or_lower_slack"] = str((x3_w + x4_w) - lower_r4)
            entry["zero_x4_13_20_b3_slack"] = str(upper_r4 - x3_w)
            if mode != "p10_50mz_rounded_0p1":
                entry["outward_6339_y6_slack_exact"] = str(Fraction(6339, 10000) - lower_r4)
                entry["outward_6339_y6_slack_dec"] = round(float(Fraction(6339, 10000) - lower_r4), 10)
                entry["exact_endpoint_x3_x4_x7"] = [str(lower_r4), "0", str(1 - lower_r4)]
        out[f"{mult}x"] = entry
    return out


def parse_x_positions(mod_pep: str) -> set[int]:
    seq = mod_pep.split(".", 1)[1].rsplit(".", 1)[0]
    tokens = re.findall(r"([A-Z])(?:\[([^]]+)\])?", seq)
    return {i for i, (aa, val) in enumerate(tokens, 1) if aa == "E" and val and abs(float(val) - 35.967) < 0.001}


def replay_palsa_site_table(
    scan_rows: list[dict[str, str]],
    opp_rows: list[dict[str, str]],
    require_margin: bool,
    ev1e3_only: bool,
    drop_scans: tuple[str, ...] = (),
    assigned: dict[str, set[int]] | None = None,
) -> dict[str, object]:
    drop_set = set(drop_scans)
    x_prots: set[str] = set()
    site_obs: dict[str, dict[str, object]] = {}
    for r in scan_rows:
        if require_margin and int(r["passes_margin_0p2"]) != 1:
            continue
        if ev1e3_only and int(r["passes_ev1e3"]) != 1:
            continue
        skey = f"{r['frac_no']}:{r['scan']}"
        if skey in drop_set:
            continue
        sk = r["site_key"]
        st = site_obs.setdefault(sk, {"codon": r["codon"], "prot": r["protein"], "x_any": 0, "x_loc": 0, "e_loc": 0})
        if assigned is not None and skey in assigned:
            if int(r["pep_pos_1based"]) in assigned[skey]:
                x_prots.add(r["protein"])
                st["x_any"] = int(st["x_any"]) + 1
                st["x_loc"] = int(st["x_loc"]) + 1
            else:
                st["e_loc"] = int(st["e_loc"]) + 1
        else:
            loc = int(r["is_localized"])
            if r["site_role_in_scan"] == "X":
                x_prots.add(r["protein"])
                st["x_any"] = int(st["x_any"]) + 1
                if loc == 1:
                    st["x_loc"] = int(st["x_loc"]) + 1
            elif r["site_role_in_scan"] == "E_unmod_on_X_pep" and loc == 1:
                st["e_loc"] = int(st["e_loc"]) + 1

    c_all: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    c_xp: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    by_prot: dict[str, dict[str, dict[str, int]]] = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    for o in opp_rows:
        prot = o["protein"]
        ga = int(o["n_unmod_E_GAA_ev1e3" if ev1e3_only else "n_unmod_E_GAA_1pct"])
        gg = int(o["n_unmod_E_GAG_ev1e3" if ev1e3_only else "n_unmod_E_GAG_1pct"])
        if ga:
            c_all["GAA"]["E"] += ga
            by_prot[prot]["GAA"]["E"] += ga
            if prot in x_prots:
                c_xp["GAA"]["E"] += ga
        if gg:
            c_all["GAG"]["E"] += gg
            by_prot[prot]["GAG"]["E"] += gg
            if prot in x_prots:
                c_xp["GAG"]["E"] += gg
    for st in site_obs.values():
        cod = str(st["codon"])
        prot = str(st["prot"])
        if assigned is not None:
            call = "X" if int(st["x_loc"]) > 0 else "E"
        elif int(st["x_loc"]) > 0 and int(st["e_loc"]) > 0:
            call = "BOTH"
        elif int(st["x_loc"]) > 0:
            call = "X"
        elif int(st["x_any"]) > 0:
            call = "UNRESOLVED"
        elif int(st["e_loc"]) > 0:
            call = "E"
        else:
            call = "EXCLUDED"
        c_all[cod][call] += 1
        by_prot[prot][cod][call] += 1
        if prot in x_prots:
            c_xp[cod][call] += 1

    def summarize(cm: dict[str, dict[str, int]]) -> dict[str, object]:
        gx = cm["GAA"]["X"] + cm["GAA"]["BOTH"]
        ge = cm["GAA"]["E"]
        ax = cm["GAG"]["X"] + cm["GAG"]["BOTH"]
        ae = cm["GAG"]["E"]
        return {
            "gaa": f"{gx}/{gx + ge}",
            "gag": f"{ax}/{ax + ae}",
            "unresolved": cm["GAA"]["UNRESOLVED"] + cm["GAG"]["UNRESOLVED"],
            "excluded": cm["GAA"]["EXCLUDED"] + cm["GAG"]["EXCLUDED"],
            "fisher": fisher_strict_json(gx, ge, ax, ae),
        }

    return {
        "n_x_prots": len(x_prots),
        "all_proteins": summarize(c_all),
        "x_bearing_proteins": summarize(c_xp),
        "_x_prots": sorted(x_prots),
        "_by_prot": by_prot,
    }


def compute_baseline(root: Path) -> dict[str, object]:
    inp = root / "inputs"

    # 1. Masses, Unimod 1384 net formula, dipeptide isomers/near-isobar, peak-list forensics
    p_hca = AA_MASS["P"] + HCA_RESIDUE_MASS
    d_mox = AA_MASS["D"] + AA_MASS["M"] + DELTA_M_OX
    v_hca = AA_MASS["V"] + HCA_RESIDUE_MASS
    t_mdiox = AA_MASS["T"] + AA_MASS["M"] + DELTA_M_DIOX
    l_hca = AA_MASS["L"] + HCA_RESIDUE_MASS
    d_y = AA_MASS["D"] + AA_MASS["Y"]

    seq_i18 = "AYSMGPDSDILVDPEKTMSLGKPVGK"
    seq_l20 = "AYSMGPDSDILVDPEKTISMGKPVGK"
    seq_e15 = "AYSMGPDSDILVDPXKTISLGKPVGK"
    m_i18 = sum(AA_MASS[c] for c in seq_i18) + MASS_H2O + 2 * DELTA_M_OX
    m_l20 = sum(AA_MASS[c] for c in seq_l20) + MASS_H2O + 2 * DELTA_M_OX
    f_i18 = fragment_masses_z1(seq_i18, {4: DELTA_M_OX, 18: DELTA_M_OX})
    f_l20 = fragment_masses_z1(seq_l20, {4: DELTA_M_OX, 20: DELTA_M_OX})

    b2_7829_minus_so3 = AA_MASS["S"] + HCA_RESIDUE_MASS + MASS_PROTON - MASS_SO3
    int_ta_7829 = AA_MASS["T"] + AA_MASS["A"] + MASS_PROTON

    # Direct centroid-list forensics for 12352 (138), 14917 (34), 7217 (217)
    pk12 = load_simple_peaks(inp / "palsa_f04_scan12352_peaks.tsv")
    f12_u, f12_x = fragment_masses_z1("LGYDLTK", {}), fragment_masses_z1("LGXLLTK", {})
    gyd_theo = AA_MASS["G"] + AA_MASS["Y"] + AA_MASS["D"] + MASS_PROTON
    lgx_b3_theo = AA_MASS["L"] + AA_MASS["G"] + HCA_RESIDUE_MASS + MASS_PROTON
    h_y4 = best_peak(pk12, f12_u["y4"], 15.0)
    h_gyd = best_peak(pk12, gyd_theo, 15.0)
    palsa_12352_replay = {
        "n_centroids": len(pk12),
        "shared_by_construction_matched": sum(1 for nm in ("b2", "y1", "y2", "y3") if best_peak(pk12, f12_u[nm], 15.0) is not None),
        "y4_obs_mz": round(h_y4[0], 6) if h_y4 else None,
        "y4_ppm_LGYDLTK": round(h_y4[2], 3) if h_y4 else None,
        "y4_ppm_LGXLLTK": round(ppm_err(h_y4[0], f12_x["y4"]), 3) if h_y4 else None,
        "y4_LGXLLTK_15ppm_present": best_peak(pk12, f12_x["y4"], 15.0) is not None,
        "int_b_GYD_theo_mz": round(gyd_theo, 6),
        "int_b_GYD_ppm": round(h_gyd[2], 3) if h_gyd else None,
        "b3_LGX_ppm": round(ppm_err(h_gyd[0], lgx_b3_theo), 3) if h_gyd else None,
    }

    pk14 = load_simple_peaks(inp / "palsa_f07_scan14917_peaks.tsv")
    s14_e4, s14_e6 = "DLYXAEVGAAGVTR", "DLYEAXVGAAGVTR"
    f14_4_z1, f14_6_z1 = fragment_masses_z1(s14_e4, {}), fragment_masses_z1(s14_e6, {})
    f14_4_z2, f14_6_z2 = fragment_masses_z(s14_e4, {}, 2), fragment_masses_z(s14_e6, {}, 2)
    common14 = [k for k, v in f14_4_z1.items() if abs(v - f14_6_z1[k]) < 1e-6 and best_peak(pk14, v, 15.0) is not None]
    p14_intact = p14_app_loss = p14_inapp_so3 = 0
    disc14_targets: list[float] = []
    for pos, (d1, d2) in ((4, (f14_4_z1, f14_4_z2)), (6, (f14_6_z1, f14_6_z2))):
        for nm, start, end in (("b4", 0, 4), ("b5", 0, 5), ("y10", 4, 14), ("y9", 5, 14)):
            shifted = start < pos <= end
            m1 = d1[nm]
            for tgt, is_intact, is_so3 in (
                (m1, True, False),
                (d2[nm], True, False),
                (m1 - MASS_H2O, False, False),
                (m1 - MASS_NH3, False, False),
                (m1 - MASS_SO3, False, True),
            ):
                disc14_targets.append(tgt)
                if is_intact:
                    p14_intact += 1
                elif is_so3 and not shifted:
                    p14_inapp_so3 += 1
                else:
                    p14_app_loss += 1
    palsa_14917_replay = {
        "n_centroids": len(pk14),
        "common_z1_matched_15ppm": len(common14),
        "discriminating_targets_checked": len(disc14_targets),
        "intact_site_discriminating_targets": p14_intact,
        "exploratory_loss_probes_total": p14_app_loss + p14_inapp_so3,
        "chemically_applicable_loss_probes": p14_app_loss,
        "inapplicable_so3_on_sulfur_free_fragments": p14_inapp_so3,
        "discriminating_hits_15ppm": sum(1 for t in disc14_targets if best_peak(pk14, t, 15.0) is not None),
        "discriminating_hits_20ppm": sum(1 for t in disc14_targets if best_peak(pk14, t, 20.0) is not None),
    }

    pk72 = load_simple_peaks(inp / "dutch_scan7217_peaks.tsv")
    f_i18_2 = fragment_masses_z(seq_i18, {4: DELTA_M_OX, 18: DELTA_M_OX}, 2)
    f_l20_2 = fragment_masses_z(seq_l20, {4: DELTA_M_OX, 20: DELTA_M_OX}, 2)
    f_e15_1 = fragment_masses_z1(seq_e15, {4: DELTA_M_OX})
    f_e15_2 = fragment_masses_z(seq_e15, {4: DELTA_M_OX}, 2)
    loss_ch3soh = MASS_C + 4 * MASS_H + MASS_S32 + MASS_O
    m3_double_theo = (m_i18 - 2 * loss_ch3soh + 3 * MASS_13C_DIFF) / 2.0 + MASS_PROTON
    h_m3_double = best_peak(pk72, m3_double_theo, 20.0)
    dutch_7217_peak_replay = {
        "n_centroids": len(pk72),
        "by_z1_z2_15ppm_matches": {
            "I18_Mox": sum(1 for v in list(f_i18.values()) + list(f_i18_2.values()) if best_peak(pk72, v, 15.0) is not None),
            "L20_Mox": sum(1 for v in list(f_l20.values()) + list(f_l20_2.values()) if best_peak(pk72, v, 15.0) is not None),
            "E15_X": sum(1 for v in list(f_e15_1.values()) + list(f_e15_2.values()) if best_peak(pk72, v, 15.0) is not None),
        },
        "discriminating_y7_y8_b18_b19_15ppm_hits": sum(
            1
            for d in (f_i18, f_i18_2, f_l20, f_l20_2)
            for nm in ("y7", "y8", "b18", "b19")
            if best_peak(pk72, d[nm], 15.0) is not None
        ),
        "double_loss_M3_ppm": round(h_m3_double[2], 3) if h_m3_double else None,
        "double_loss_M3_outside_15ppm": bool(h_m3_double is not None and abs(h_m3_double[2]) > 15.0),
    }

    # 2. Positional isomer subset S4 subseteq S3 U S7
    seq5a = "SLEEVLETLHAR"
    s3 = fragment_masses_z1(seq5a, {3: DELTA_HCA_VS_E})
    s4 = fragment_masses_z1(seq5a, {4: DELTA_HCA_VS_E})
    s7 = fragment_masses_z1(seq5a, {7: DELTA_HCA_VS_E})
    v3, v4, v7 = ({round(v, 5) for v in d.values()} for d in (s3, s4, s7))
    union37 = v3 | v7
    extra37 = union37 - v4

    # 3. Scan 14281 dual-floor bounds directly from 385 peaks
    peaks_f: list[tuple[Fraction, Fraction]] = []
    with (inp / "fig5a_scan14281_peaks.tsv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            peaks_f.append((Fraction(row["mz"]), Fraction(row["intensity"])))
    fig5a_meta = json.loads((inp / "fig5a_replicates_and_bounds.json").read_text(encoding="utf-8"))
    cut_ev = fig5a_meta["primary_scan"]["cut_evidence"]

    x4_matched = sum(1 for v in s4.values() if match_peak_frac(peaks_f, Fraction(f"{v:.6f}")) > 0)
    flank_matched = sum(1 for v in extra37 if match_peak_frac(peaks_f, Fraction(f"{v:.6f}")) > 0)
    fig5a_matched = sum(1 for nm in ("b3", "b4", "y5", "y6", "y8", "y9") if match_peak_frac(peaks_f, Fraction(f"{s4[nm]:.6f}")) > 0)
    dual_bounds = {
        "p10_50mz_rounded_0p1": evaluate_floor_model(peaks_f, cut_ev, "p10_50mz_rounded_0p1"),
        "literal_median_50mz": evaluate_floor_model(peaks_f, cut_ev, "literal_median_50mz"),
    }

    # 4. Palsa scan-to-site replays, 16-combination sensitivity, and descriptive protein subsets
    scan_rows = list(csv.DictReader((inp / "palsa_scan_to_site_rebuilt.tsv").open("r", encoding="utf-8", newline=""), delimiter="\t"))
    opp_rows = list(csv.DictReader((inp / "palsa_protein_e_opportunities.tsv").open("r", encoding="utf-8", newline=""), delimiter="\t"))

    def strip_internal(d: dict[str, object]) -> dict[str, object]:
        return {k: v for k, v in d.items() if not k.startswith("_")}

    raw_con37 = replay_palsa_site_table(scan_rows, opp_rows, True, False)
    palsa_replays = {
        "legacy_38xpsms_1pct": strip_internal(replay_palsa_site_table(scan_rows, opp_rows, False, False)),
        "legacy_delete_8017": strip_internal(replay_palsa_site_table(scan_rows, opp_rows, False, False, ("10:8017",))),
        "consistent_margin0p2_37xpsms": strip_internal(raw_con37),
        "consistent_delete_8017": strip_internal(replay_palsa_site_table(scan_rows, opp_rows, True, False, ("10:8017",))),
        "consistent_delete_9094": strip_internal(replay_palsa_site_table(scan_rows, opp_rows, True, False, ("12:9094",))),
        "consistent_delete_8017_and_9094": strip_internal(replay_palsa_site_table(scan_rows, opp_rows, True, False, ("10:8017", "12:9094"))),
        "ev1e3_margin0p2": strip_internal(replay_palsa_site_table(scan_rows, opp_rows, True, True)),
        "ev1e3_delete_8017": strip_internal(replay_palsa_site_table(scan_rows, opp_rows, True, True, ("10:8017",))),
    }

    # Descriptive protein subsets on 37-PSM consistent set
    by_prot = raw_con37["_by_prot"]
    xp_ids = list(raw_con37["_x_prots"])

    def sum_prots(pids: list[str]) -> tuple[int, int, int, int]:
        gx = sum(by_prot[p]["GAA"]["X"] + by_prot[p]["GAA"]["BOTH"] for p in pids)
        ge = sum(by_prot[p]["GAA"]["E"] for p in pids)
        ax = sum(by_prot[p]["GAG"]["X"] + by_prot[p]["GAG"]["BOTH"] for p in pids)
        ae = sum(by_prot[p]["GAG"]["E"] for p in pids)
        return gx, ge, ax, ae

    dual_prots = [p for p in xp_ids if (sum_prots([p])[0] + sum_prots([p])[1]) > 0 and (sum_prots([p])[2] + sum_prots([p])[3]) > 0]
    d_gx, d_ge, d_ax, d_ae = sum_prots(dual_prots)
    no2_prots = [p for p in xp_ids if p not in {"PPROT_1279992", "PPROT_1965530"}]
    n_gx, n_ge, n_ax, n_ae = sum_prots(no2_prots)
    palsa_descriptive_subsets = {
        "dual_codon_classified_xprots": {
            "n_proteins": len(dual_prots), "of_total": len(xp_ids), "proteins": dual_prots,
            "gaa": f"{d_gx}/{d_gx + d_ge}", "gag": f"{d_ax}/{d_ax + d_ae}",
            "fisher": fisher_strict_json(d_gx, d_ge, d_ax, d_ae),
        },
        "drop_top_2_xprots": {
            "dropped": ["PPROT_1279992", "PPROT_1965530"],
            "gaa": f"{n_gx}/{n_gx + n_ge}", "gag": f"{n_ax}/{n_ax + n_ae}",
            "fisher": fisher_strict_json(n_gx, n_ge, n_ax, n_ae),
        },
    }

    # 16-combination Palsa sensitivity (8017, 9094, 14917 x exclude/retain 12352)
    amb_keys = ["10:8017", "12:9094", "07:14917"]
    by_scan_first: dict[str, dict[str, str]] = {}
    for r in scan_rows:
        by_scan_first.setdefault(f"{r['frac_no']}:{r['scan']}", r)
    amb_opts = [[parse_x_positions(by_scan_first[k]["modified_peptide"]), parse_x_positions(by_scan_first[k]["alt_isomer_peptide"])] for k in amb_keys]
    sens_16: dict[str, object] = {}
    for lbl, req_margin in (("exclude_12352", True), ("retain_12352", False)):
        combos = []
        worst_rr: Fraction | None = None
        worst_entry: dict[str, object] | None = None
        for trio in product(*amb_opts):
            assigned = dict(zip(amb_keys, trio))
            rp = replay_palsa_site_table(scan_rows, opp_rows, req_margin, False, assigned=assigned)
            tbl = rp["all_proteins"]["fisher"]["table"]
            ax, ae, gx, ge = tbl[0][0], tbl[0][1], tbl[1][0], tbl[1][1]
            gaa_tot, gag_tot = ax + ae, gx + ge
            rr = Fraction(ax * gag_tot, gx * gaa_tot) if gx > 0 else None
            entry = {
                "positions_8017_9094_14917": [sorted(s) for s in trio],
                "gaa": f"{ax}/{gaa_tot}",
                "gag": f"{gx}/{gag_tot}",
                "gaa_pct": round(ax / gaa_tot * 100.0, 3),
                "gag_pct": round(gx / gag_tot * 100.0, 3),
                "rate_ratio": round(float(rr), 6) if rr is not None else None,
                "no_finite_ratio": rr is None,
                "ratio_label": "No finite ratio (zero GAG-X)" if rr is None else f"{float(rr):.6f}",
                "fisher_p_two_sided": rp["all_proteins"]["fisher"]["p_two_sided"],
            }
            combos.append(entry)
            if rr is not None and (worst_rr is None or rr < worst_rr):
                worst_rr = rr
                worst_entry = entry
        sens_16[lbl] = {"n_combinations": len(combos), "least_favorable": worst_entry, "all_combinations": combos}

    # 5. Dutch site-level Fisher panels (both_as_X and omit_both)
    dutch_meta = json.loads((inp / "dutch_blind_sites_and_controls.json").read_text(encoding="utf-8"))
    dutch_panels: dict[str, object] = {}
    for mode in ("strict", "isowin"):
        dutch_panels[mode] = {}
        for cut in ("ev_1e3", "ev_5e3", "ev_1e2"):
            c = dutch_meta["symmetric_contingency_tables"][mode][cut]["all_proteins_symmetric"]["cells"]
            gx, gb, ge = c.get("gaa_x", 0), c.get("gaa_both", 0), c.get("gaa_e", 0)
            ax, ab, ae = c.get("gag_x", 0), c.get("gag_both", 0), c.get("gag_e", 0)
            dutch_panels[mode][cut] = {
                "both_as_X": fisher_strict_json(gx + gb, ge, ax + ab, ae),
                "omit_both": fisher_strict_json(gx, ge, ax, ae),
            }

    # 6. Neutral loss BOTH channels (full and excluding terminal scan 8360)
    nl_rows = list(csv.DictReader((inp / "palsa_neutral_loss_audit.tsv").open("r", encoding="utf-8", newline=""), delimiter="\t"))

    def nl_summary(include_so3: bool, exclude_8360: bool = False) -> dict[str, object]:
        xh = xn = ch = cn = 0
        x_all, x_pos, c_all, c_pos = set(), set(), set(), set()
        for r in nl_rows:
            if float(r["comet_expect"]) > 1e-3 or int(r["n_sulf_by"]) <= 0:
                continue
            if exclude_8360 and r["group"] == "x_cterm_y1" and r["scan"] == "8360":
                continue
            hit = (int(r["n_frag_H2SO3"]) > 0) or (include_so3 and int(r["n_frag_SO3"]) > 0)
            if r["group"] in ("x_primary_1pct", "x_cterm_y1"):
                x_all.add(r["plain_peptide"])
                if hit:
                    xh += 1
                    x_pos.add(r["plain_peptide"])
                else:
                    xn += 1
            elif r["group"] == "cysteate_pos_ctrl":
                c_all.add(r["plain_peptide"])
                if hit:
                    ch += 1
                    c_pos.add(r["plain_peptide"])
                else:
                    cn += 1
        return {
            "x_scans": f"{xh}/{xh + xn}",
            "cysteate_scans": f"{ch}/{ch + cn}",
            "fisher_scans": fisher_strict_json(ch, cn, xh, xn),
            "x_peptides": f"{len(x_pos)}/{len(x_all)}",
            "cysteate_peptides": f"{len(c_pos)}/{len(c_all)}",
            "fisher_peptides": fisher_strict_json(len(c_pos), len(c_all) - len(c_pos), len(x_pos), len(x_all) - len(x_pos)),
        }

    # 7. Palsa 34S MS1 complete 9-row exploratory table, 12 vs 18 primary mass defect, 54/105 apex >=250k, 11 omitted primary scans
    raw_env = list(csv.DictReader((inp / "palsa_34s_ms1_envelopes.tsv").open("r", encoding="utf-8", newline=""), delimiter="\t"))
    env = [r for r in raw_env if int(r["n_scans_peak"]) > 0]
    x_cats = {"x_1x", "x_2x", "x_2x_cterm_y1", "x_4x"}
    env_key = lambda r: f"{r['fraction'][-2:]}:{r['scan']}"
    prim_scan_keys = {f"{r['frac_no']}:{r['scan']}" for r in scan_rows if int(r["passes_margin_0p2"]) == 1}
    x_env_keys = {env_key(r) for r in raw_env if r["category"] in x_cats}
    omitted_primary_from_ms1 = sorted(prim_scan_keys - x_env_keys)

    def tier_stat(xs_rows: list[dict[str, str]], c_rows: list[dict[str, str]], col: str = "s_eq_added_s3_core") -> dict[str, object]:
        xv = [float(r[col]) for r in xs_rows if r[col] != "nan"]
        cv = [float(r[col]) for r in c_rows if r[col] != "nan"]
        return {
            "n_x": len(xv), "n_0s": len(cv),
            "med_x": round(statistics.median(xv), 6),
            "med_0s": round(statistics.median(cv), 6),
            "mwu": mwu_both_methods(xv, cv),
        }

    all_x = [r for r in env if r["category"] in x_cats]
    all_x_prim = [r for r in all_x if env_key(r) != "05:8360"]
    all_0s = [r for r in env if r["category"] == "ctrl_unmod_0s"]
    post_x = [r for r in all_x if r["passes_both_core"] == "True"]
    post_x_prim = [r for r in post_x if env_key(r) != "05:8360"]
    post_0s = [r for r in all_0s if r["passes_both_core"] == "True"]
    m2_x = [r for r in all_x if float(r["frac_m2_pos_core"]) >= 0.85]
    m2_0s = [r for r in all_0s if float(r["frac_m2_pos_core"]) >= 0.85]
    comp_x = [r for r in post_x if float(r["frac_m2_pos_core"]) >= 0.85]
    comp_0s = [r for r in post_0s if float(r["frac_m2_pos_core"]) >= 0.85]
    ap200_x = [r for r in all_x if float(r["apex_ap0"]) >= 200000.0]
    ap200_0s = [r for r in all_0s if float(r["apex_ap0"]) >= 200000.0]
    ap250_x = [r for r in all_x if float(r["apex_ap0"]) >= 250000.0]
    ap250_0s = [r for r in all_0s if float(r["apex_ap0"]) >= 250000.0]
    n_apex250_all_cats = sum(1 for r in env if float(r["apex_ap0"]) >= 250000.0)

    palsa_meta = json.loads((inp / "palsa_blind_sites_and_controls.json").read_text(encoding="utf-8"))
    prim_rec = {(r["frac_no"], int(r["scan"]), int(r["charge"]), r["plain_peptide"]): r for r in palsa_meta["p3d02_unblinded_x_psms"]}
    comp_excl_8360 = [r for r in comp_x if env_key(r) != "05:8360"]
    comp_prim_loc = []
    comp_prim_loc_mixed = []
    for r in comp_excl_8360:
        s = prim_rec.get((r["fraction"][-2:], int(r["scan"]), int(r["charge"]), r["plain_peptide"]))
        if s and int(s["is_localized"]) == 1:
            comp_prim_loc.append(r)
            cods = set((s["x_codons"] + "," + s["unmod_e_codons_in_pep"]).strip(",").split(","))
            if cods == {"GAA", "GAG"}:
                comp_prim_loc_mixed.append(r)
    composite_4_row_subsets = {
        "as_reported_7": tier_stat(comp_x, comp_0s),
        "exclude_8360_6": tier_stat(comp_excl_8360, comp_0s),
        "primary_and_localized_4": tier_stat(comp_prim_loc, comp_0s),
        "primary_localized_and_mixed_codon_2": tier_stat(comp_prim_loc_mixed, comp_0s),
    }
    exploratory_9_row_table = {
        "all_detected_incl_8360": tier_stat(all_x, all_0s),
        "all_detected_primary_only": tier_stat(all_x_prim, all_0s),
        "peak_scans_and_m1_incl_8360": tier_stat(post_x, post_0s),
        "peak_scans_and_m1_primary_only": tier_stat(post_x_prim, post_0s),
        "apex_ge_250k_alone": tier_stat(ap250_x, ap250_0s),
        "composite_high_signal_incl_8360": tier_stat(comp_x, comp_0s),
        "composite_high_signal_excl_8360": tier_stat(comp_excl_8360, comp_0s),
        "composite_primary_and_localized": tier_stat(comp_prim_loc, comp_0s),
        "composite_primary_localized_and_mixed": tier_stat(comp_prim_loc_mixed, comp_0s),
    }

    def prot_medians(rows: list[dict[str, str]]) -> list[float]:
        by_p: dict[str, list[float]] = defaultdict(list)
        for r in rows:
            by_p[r["protein"]].append(float(r["s_eq_added_s3_core"]))
        return [statistics.median(v) for v in by_p.values()]

    px_meds = prot_medians(comp_x)
    p0_meds = prot_medians(comp_0s)
    lopo = {}
    for drop_p in sorted({r["protein"] for r in comp_x}):
        sub = [r for r in comp_x if r["protein"] != drop_p]
        lopo[drop_p] = tier_stat(sub, comp_0s)

    # 8. GTDB 90-genome (full + drop genus 67-14 + all 5 codon families exact & normal MWU)
    gtdb = list(csv.DictReader((inp / "gtdb_r232_90genome_codon_trna.tsv").open("r", encoding="utf-8", newline=""), delimiter="\t"))
    car = [r for r in gtdb if r["cassette_group"] == "syntenic_carrier"]
    ctrl = [r for r in gtdb if r["cassette_group"] == "gc3_matched_non_carrier"]
    ctrl_no67 = [r for r in ctrl if r["genus"] != "67-14"]

    def cat_fisher(c_list: list[dict[str, str]], n_list: list[dict[str, str]], col_a: str, col_g: str) -> dict[str, object]:
        ca = sum(int(r[col_a]) for r in c_list)
        cg = sum(int(r[col_g]) for r in c_list)
        na = sum(int(r[col_a]) for r in n_list)
        ng = sum(int(r[col_g]) for r in n_list)
        return {
            "carrier": f"{ca}/{ca + cg}",
            "ctrl": f"{na}/{na + ng}",
            "fisher": fisher_strict_json(na, ng, ca, cg),
        }

    five_families = {}
    for label, c1, c2 in (
        ("Glu_GAA_vs_GAG", "wp_GAA", "wp_GAG"),
        ("Lys_AAA_vs_AAG", "wp_AAA", "wp_AAG"),
        ("Gln_CAA_vs_CAG", "wp_CAA", "wp_CAG"),
        ("Arg_AGA_vs_AGG_within_pair", "wp_AGA", "wp_AGG"),
        ("Leu_UUA_vs_UUG_within_pair", "wp_TTA", "wp_TTG"),
    ):
        cv = [int(r[c1]) / (int(r[c1]) + int(r[c2])) for r in car]
        nv = [int(r[c1]) / (int(r[c1]) + int(r[c2])) for r in ctrl]
        cp_a, cp_g = sum(int(r[c1]) for r in car), sum(int(r[c2]) for r in car)
        np_a, np_g = sum(int(r[c1]) for r in ctrl), sum(int(r[c2]) for r in ctrl)
        five_families[label] = {
            "carrier_pooled_pct": round(cp_a / (cp_a + cp_g) * 100.0, 5),
            "ctrl_pooled_pct": round(np_a / (np_a + np_g) * 100.0, 5),
            "carrier_median_pct": round(statistics.median(cv) * 100.0, 4),
            "ctrl_median_pct": round(statistics.median(nv) * 100.0, 4),
            "mwu": mwu_both_methods(cv, nv),
        }

    c_cat_aaa, c_cat_aag = sum(int(r["cat_AAA"]) for r in car), sum(int(r["cat_AAG"]) for r in car)
    c_inv_aaa, c_inv_aag = sum(int(r["inv_AAA"]) for r in car), sum(int(r["inv_AAG"]) for r in car)
    within_carrier_cat_vs_inv_aaa = {
        "catalytic": f"{c_cat_aaa}/{c_cat_aaa + c_cat_aag}",
        "invariant": f"{c_inv_aaa}/{c_inv_aaa + c_inv_aag}",
        "fisher": fisher_strict_json(c_cat_aaa, c_cat_aag, c_inv_aaa, c_inv_aag),
    }

    dna_rows = list(csv.DictReader((inp / "palsa_srr11580890_phased_loci.tsv").open("r", encoding="utf-8", newline=""), delimiter="\t"))
    palsa_dna_11loci_replay = {
        "loci": len(dna_rows),
        "n_hits": sum(int(r["n_hits"]) for r in dna_rows),
        "n_locus_pair_counts": sum(int(r["n_pairs"]) for r in dna_rows),
        "n_per_locus_unique_mols_sum": sum(int(r["n_unique_mols"]) for r in dna_rows),
        "n_exact_asm_nt": sum(int(r["n_exact_asm_nt"]) for r in dna_rows),
        "hits_q20_ecod": sum(int(r["hits_q20_ecod"]) for r in dna_rows),
        "hits_q20_span": sum(int(r["hits_q20_span"]) for r in dna_rows),
        "atg_hits": sum(int(r["atg_hits"]) for r in dna_rows),
        "rpoa_includes_gac_codon": any("RPOA" in r["locus_id"] and "D:GAC" in r["dominant_e_codons"] for r in dna_rows),
    }

    return {
        "masses_ame2020_and_forensics": {
            "delta_Hca_vs_E_Da": round(DELTA_HCA_VS_E, 6),
            "delta_H35Cl_minus_Hca_Da": round(DELTA_H35CL_MINUS_HCA, 6),
            "delta_Hca_vs_M_Da": round(DELTA_HCA_VS_M, 6),
            "unimod_1384_net_formula_from_Met": "-C -2H +3O",
            "unimod_1384_net_mass_Da": round(UNIMOD_1384_NET_MET, 6),
            "nist_34S_minus_2x13C_neutral_mDa": float(NIST_34S_MINUS_2X13C_MDA),
            "nist_34S_minus_2x13C_abs_mDa_5dp": f"{abs(NIST_34S_MINUS_2X13C_MDA):.5f}",
            "dipeptide_P_Hca_minus_D_Mox_mDa": round((p_hca - d_mox) * 1000, 4),
            "dipeptide_V_Hca_minus_T_Mdiox_mDa": round((v_hca - t_mdiox) * 1000, 4),
            "dipeptide_I_L_Hca_minus_D_Y_mDa": round((l_hca - d_y) * 1000, 4),
            "dutch_7217_I18_vs_L20_Mox": {
                "neutral_mass_Da": round(m_i18, 6),
                "neutral_mass_diff_Da": round(m_i18 - m_l20, 9),
                "shared_y14_z1": round(f_i18["y14"], 6),
                "shared_y11_z1": round(f_i18["y11"], 6),
                "I18_y8_y7_z1": [round(f_i18["y8"], 6), round(f_i18["y7"], 6)],
                "L20_y8_y7_z1": [round(f_l20["y8"], 6), round(f_l20["y7"], 6)],
            },
            "palsa_7829_b2_minus_SO3_vs_internal_TA": {
                "b2_minus_SO3_mz": round(b2_7829_minus_so3, 9),
                "internal_TA_mz": round(int_ta_7829, 9),
                "mass_diff_Da": round(b2_7829_minus_so3 - int_ta_7829, 9),
            },
            "exported_peak_list_forensics": {
                "palsa_f04_12352": palsa_12352_replay,
                "palsa_f07_14917": palsa_14917_replay,
                "dutch_7217": dutch_7217_peak_replay,
            },
        },
        "positional_isomer_set_inclusion": {
            "S4_size": len(v4), "S3_union_S7_size": len(union37),
            "S4_subset_S3_union_S7": v4.issubset(union37),
            "distinguishing_flank_ions": len(extra37),
        },
        "scan14281_dual_floor_replay": {
            "n_peaks": len(peaks_f),
            "fig5a_6_matched_15ppm": fig5a_matched,
            "x4_22_matched_15ppm": x4_matched,
            "flank_8_matched_15ppm": flank_matched,
            "dual_floor_bounds": dual_bounds,
        },
        "palsa_scan_level_site_replays": palsa_replays,
        "palsa_descriptive_protein_subsets": palsa_descriptive_subsets,
        "palsa_assignment_sensitivity_16_combinations": sens_16,
        "dutch_site_fisher_panels": dutch_panels,
        "palsa_neutral_loss_both_channels": {
            "H2SO3_only": nl_summary(include_so3=False, exclude_8360=False),
            "H2SO3_or_SO3": nl_summary(include_so3=True, exclude_8360=False),
            "H2SO3_only_excl_8360": nl_summary(include_so3=False, exclude_8360=True),
            "H2SO3_or_SO3_excl_8360": nl_summary(include_so3=True, exclude_8360=True),
        },
        "palsa_dna_11loci_replay": palsa_dna_11loci_replay,
        "palsa_34s_ms1_replay": {
            "n_ms1_rows_total": len(raw_env),
            "n_ms1_detected": len(env),
            "n_apex_ge_250k_all_categories": n_apex250_all_cats,
            "omitted_primary_scan_ids": omitted_primary_from_ms1,
            "exploratory_9_row_table": exploratory_9_row_table,
            "all_detected": tier_stat(all_x, all_0s),
            "all_detected_primary_only": tier_stat(all_x_prim, all_0s),
            "25scans_and_7pct_m1": tier_stat(post_x, post_0s),
            "25scans_and_7pct_m1_primary_only": tier_stat(post_x_prim, post_0s),
            "25scans_and_7pct_m1_dM2_mDa": tier_stat(post_x, post_0s, col="dM2_shift_vs_0S_mDa"),
            "25scans_and_7pct_m1_primary_only_dM2_mDa": tier_stat(post_x_prim, post_0s, col="dM2_shift_vs_0S_mDa"),
            "m2_core_ge_85pct_only": tier_stat(m2_x, m2_0s),
            "composite_25_7_and_m2_85": tier_stat(comp_x, comp_0s),
            "composite_4_row_subsets": composite_4_row_subsets,
            "composite_per_x_divided_median": round(statistics.median([float(r["s_eq_added_s3_core"]) / int(r["n_x"]) for r in comp_x]), 4),
            "apex_ge_200k_only": tier_stat(ap200_x, ap200_0s),
            "apex_ge_250k_only": tier_stat(ap250_x, ap250_0s),
            "composite_protein_medians": {
                "n_x_prots": len(px_meds), "n_0s_prots": len(p0_meds),
                "med_x": round(statistics.median(px_meds), 4),
                "med_0s": round(statistics.median(p0_meds), 4),
                "mwu": mwu_both_methods(px_meds, p0_meds),
            },
            "lopo_4_proteins": lopo,
        },
        "gtdb_r232_90genome_replay": {
            "n_syntenic_carriers": len(car),
            "n_gc3_matched_non_carriers": len(ctrl),
            "full_cat_GAA": cat_fisher(car, ctrl, "cat_GAA_dedup", "cat_GAG_dedup"),
            "full_cat_AAA": cat_fisher(car, ctrl, "cat_AAA", "cat_AAG"),
            "within_carrier_cat_vs_inv_AAA": within_carrier_cat_vs_inv_aaa,
            "drop_genus_67_14_cat_GAA": cat_fisher(car, ctrl_no67, "cat_GAA_dedup", "cat_GAG_dedup"),
            "drop_genus_67_14_cat_AAA": cat_fisher(car, ctrl_no67, "cat_AAA", "cat_AAG"),
            "five_codon_families_wp_mwu": five_families,
        },
    }


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    summary = compute_baseline(root)
    print(json.dumps(summary, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
