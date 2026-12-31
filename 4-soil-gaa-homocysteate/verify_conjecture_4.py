#!/usr/bin/env python3
"""Standalone zero-dependency verifier for Claude Conjecture #4 (Rev 5).

Runs under `python -I -O verify_conjecture_4.py` (Python 3.10+ stdlib only, tested on
Python 3.13.5, zero bare `assert` statements; normal run completes in under 5 seconds).
Enforces manifest membership/SHA-256/LF/<=64KiB hygiene, zero non-finite display labels,
recomputes all Tier 1 primary-data claims across Domains A-G directly from inputs/
(AME2020 masses + Unimod 1384 net formula -C -2H +3O + NIST 34S vs 2x13C fine-structure
10.91384 mDa, dual-floor Fig 5a p10 & literal-median exact bounds incl. r<=2 both-positive
minima and (13/20, 0, 7/20) / (3844481/6064577, 0, 2220096/6064577) vs outward-rounded
(6339/10000, 0, 3661/10000), Palsa 11-locus DNA 243/235/227/203 sums, scan-level Palsa
site-table replays & deletions, 16-combination sensitivity, direct centroid-list forensics
for 12352/14917 [16 intact + 20 applicable + 4 sulfur-free -SO3 probes]/7217, complete
9-row exploratory 34S isotope table + 12 vs 18 primary mass defect + 54/105 apex >=250k +
11 omitted primary scans, Panel D pooled & median fractions + 0.004629 vs 9.17e-12 Lys
Fisher, 33 live citations, strict RFC-8259 baseline JSON, and independent integer-bitmask
verification of all 3,072 Palsa glutamate placements, k=0,1,2,3,14,full denominator threshold
ladder, 0.315-cap 5-changed/2-unchanged reversal breakdown, five-row hierarchy, score-capped
alternatives, and all 37 single-PSM deletions), plus `--self-test` (122 deliberate negative
mutations).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

sys.dont_write_bytecode = True

# AME2020 / IUPAC monoisotopic atomic masses
MASS_H = 1.00782503223
MASS_C = 12.00000000000
MASS_N = 14.00307400443
MASS_O = 15.99491461957
MASS_S32 = 31.9720711744
MASS_CL35 = 34.968852682
MASS_PROTON = 1.007276466621
MASS_H2O = 2 * MASS_H + MASS_O
MASS_NH3 = MASS_N + 3 * MASS_H
MASS_SO3 = MASS_S32 + 3 * MASS_O
MASS_13C_DIFF = 1.00335483507

AA_FORMULAS: dict[str, tuple[int, int, int, int, int]] = {
    "A": (3, 5, 1, 1, 0), "R": (6, 12, 4, 1, 0), "N": (4, 6, 2, 2, 0), "D": (4, 5, 1, 3, 0),
    "C": (3, 5, 1, 1, 1), "E": (5, 7, 1, 3, 0), "Q": (5, 8, 2, 2, 0), "G": (2, 3, 1, 1, 0),
    "H": (6, 7, 3, 1, 0), "I": (6, 11, 1, 1, 0), "L": (6, 11, 1, 1, 0), "K": (6, 12, 2, 1, 0),
    "M": (5, 9, 1, 1, 1), "F": (9, 9, 1, 1, 0), "P": (5, 7, 1, 1, 0), "S": (3, 5, 1, 2, 0),
    "T": (4, 7, 1, 2, 0), "W": (11, 10, 2, 1, 0), "Y": (9, 9, 1, 2, 0), "V": (5, 9, 1, 1, 0),
}

_B = "TCAG"
_AA64 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE: dict[str, str] = {
    _B[i >> 4] + _B[(i >> 2) & 3] + _B[i & 3]: _AA64[i] for i in range(64)
}
LOCAL_PATH_RE = re.compile(r"(?:[A-Za-z]:\\|" + "/Us" + "ers/|" + "/ho" + "me/)")


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"VERIFICATION_FAILED: {msg}")


def close(obs: float, exp: float, tol: float, label: str) -> None:
    if math.isnan(obs) or abs(obs - exp) > tol:
        raise SystemExit(f"VERIFICATION_FAILED: {label} mismatch: obs={obs} exp={exp} tol={tol}")


def load_json(root: Path, rel: str):
    return json.loads((root / rel).read_text(encoding="utf-8"))


def load_tsv(root: Path, rel: str) -> list[dict[str, str]]:
    with (root / rel).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_simple_peaks(root: Path, rel: str) -> list[tuple[float, float]]:
    return [(float(r["mz"]), float(r["intensity"])) for r in load_tsv(root, rel)]


def ppm_signed(obs: float, theo: float) -> float:
    return (obs - theo) / theo * 1e6


def best_peak(peaks: list[tuple[float, float]], theo: float, tol_ppm: float = 15.0) -> tuple[float, float, float] | None:
    hits = [(mz, inten, ppm_signed(mz, theo)) for mz, inten in peaks if abs(ppm_signed(mz, theo)) <= tol_ppm]
    return max(hits, key=lambda t: t[1]) if hits else None


def translate_nt(seq: str) -> str:
    check(len(seq) % 3 == 0, f"nucleotide length not multiple of 3: {len(seq)}")
    return "".join(CODON_TABLE.get(seq[i : i + 3], "?") for i in range(0, len(seq), 3))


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


def solve_x4_bounds_from_constraints(constraints: list[dict[str, str]]) -> dict[str, object]:
    a0, b0 = Fraction(0), Fraction(0)
    a1, b1 = Fraction(1), Fraction(1)
    for row in constraints:
        s = row["ion"]
        lo, hi = Fraction(row["lo_shift_fraction"]), Fraction(row["hi_shift_fraction"])
        check(0 <= lo <= hi <= 1, f"invalid shift fraction bounds on {s}")
        k = int(s[1:])
        if s[0] == "y":
            k = 12 - k
            lo, hi = 1 - hi, 1 - lo
        if k == 3:
            a0, a1 = max(a0, lo), min(a1, hi)
        elif 4 <= k <= 6:
            b0, b1 = max(b0, lo), min(b1, hi)
    if a0 > a1 or b0 > b1 or a0 > b1:
        return {"status": "infeasible", "A_bounds": [str(a0), str(a1)], "B_bounds": [str(b0), str(b1)]}
    amin, bmin = (a1, b0) if b0 > a1 else (max(a0, b0), max(a0, b0))
    return {
        "status": "feasible",
        "A_bounds": [str(a0), str(a1)],
        "B_bounds": [str(b0), str(b1)],
        "X4_min": {"X3": str(amin), "X4": str(bmin - amin), "X7": str(1 - bmin)},
        "X4_max": {"X3": str(a0), "X4": str(b1 - a0), "X7": str(1 - b1)},
        "no_X4_feasible": bool(amin == bmin),
    }


def fisher_exact(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    denom = math.comb(n, c1)

    def prob(x: int) -> float:
        return math.comb(r1, x) * math.comb(r2, c1 - x) / denom

    lo, hi = max(0, c1 - r2), min(r1, c1)
    p_obs = prob(a)
    p_greater = min(1.0, sum(prob(x) for x in range(a, hi + 1)))
    p_two = min(1.0, sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs * (1.0 + 1e-12)))
    odds = (a * d) / (b * c) if (b > 0 and c > 0) else float("inf")
    return odds, p_greater, p_two


def mann_whitney_u_both(xs: list[float], ys: list[float]) -> tuple[float, float | None, float]:
    """Return (U1, p_exact_if_no_ties_else_None, p_normal_cc)."""
    n1, n2 = len(xs), len(ys)
    check(n1 > 0 and n2 > 0, "mann_whitney_u requires nonempty groups")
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
    p_norm = 1.0 if sigma == 0.0 else math.erfc(max(0.0, (abs(u1 - mu) - 0.5) / sigma) / math.sqrt(2.0))
    p_exact: float | None = None
    if not tie_counts:
        u_cap = int(round(u_min))
        dp = [[0] * (u_cap + 1) for _ in range(n1 + 1)]
        dp[0][0] = 1
        for k in range(1, n + 1):
            for i0 in range(min(k, n1), 0, -1):
                shift = k - i0
                if shift <= u_cap:
                    prev, cur = dp[i0 - 1], dp[i0]
                    for u in range(shift, u_cap + 1):
                        cur[u] += prev[u - shift]
        p_exact = min(1.0, 2.0 * sum(dp[n1]) / math.comb(n, n1))
    return u1, p_exact, p_norm


def local_quantile_frac(peaks_f: list[tuple[Fraction, Fraction]], center: Fraction, q: Fraction) -> Fraction:
    vals = sorted(inten for mz, inten in peaks_f if abs(mz - center) <= 50)
    check(len(vals) >= 3, f"too few local peaks within +-50 m/z of {float(center)}")
    h = (len(vals) - 1) * q
    k = int(h)
    return vals[k] + (h - k) * (vals[k + 1] - vals[k])


def parse_x_positions(mod_pep: str) -> set[int]:
    seq = mod_pep.split(".", 1)[1].rsplit(".", 1)[0]
    tokens = re.findall(r"([A-Z])(?:\[([^]]+)\])?", seq)
    return {i for i, (aa, val) in enumerate(tokens, 1) if aa == "E" and val and abs(float(val) - 35.967) < 0.001}


def replay_palsa_sites(
    scan_rows,
    opp_rows,
    require_margin: bool,
    ev1e3_only: bool,
    drop_scans: tuple[str, ...] = (),
    assigned: dict[str, set[int]] | None = None,
):
    drop_set, x_prots, site_obs = set(drop_scans), set(), {}
    for r in scan_rows:
        skey = f"{r['frac_no']}:{r['scan']}"
        if (require_margin and int(r["passes_margin_0p2"]) != 1) or (ev1e3_only and int(r["passes_ev1e3"]) != 1) or skey in drop_set:
            continue
        st = site_obs.setdefault(r["site_key"], [r["codon"], r["protein"], 0, 0, 0])
        if assigned is not None and skey in assigned:
            if int(r["pep_pos_1based"]) in assigned[skey]:
                x_prots.add(r["protein"])
                st[2] += 1
                st[3] += 1
            else:
                st[4] += 1
        else:
            loc = int(r["is_localized"])
            if r["site_role_in_scan"] == "X":
                x_prots.add(r["protein"])
                st[2] += 1
                st[3] += loc
            elif r["site_role_in_scan"] == "E_unmod_on_X_pep" and loc == 1:
                st[4] += 1
    c_all: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    c_xp: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    by_prot: dict[str, dict[str, dict[str, int]]] = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    suf = "ev1e3" if ev1e3_only else "1pct"
    for o in opp_rows:
        prot = o["protein"]
        for cod, val in (("GAA", int(o[f"n_unmod_E_GAA_{suf}"])), ("GAG", int(o[f"n_unmod_E_GAG_{suf}"])), ("MIXED", 0 if ev1e3_only else int(o["n_unmod_E_MIXED_1pct"]))):
            if val:
                c_all[cod]["E"] += val
                by_prot[prot][cod]["E"] += val
                if prot in x_prots:
                    c_xp[cod]["E"] += val
    for cod, prot, xa, xl, el in site_obs.values():
        if assigned is not None:
            call = "X" if xl else "E"
        else:
            call = "BOTH" if (xl and el) else ("X" if xl else ("UNRESOLVED" if xa else ("E" if el else "EXCLUDED")))
        c_all[cod][call] += 1
        by_prot[prot][cod][call] += 1
        if prot in x_prots:
            c_xp[cod][call] += 1
    return len(x_prots), {k: dict(v) for k, v in c_all.items()}, {k: dict(v) for k, v in c_xp.items()}, sorted(x_prots), by_prot


def verify_manifest_and_hygiene(root: Path) -> None:
    mp = root / "results" / "sha256_manifest.json"
    check(mp.is_file(), "missing manifest")
    mb = mp.read_bytes()
    check(b"\r" not in mb, "CRLF in manifest")
    mf = json.loads(mb.decode("utf-8"))
    fmap = mf.get("files")
    check(isinstance(fmap, dict) and len(fmap) > 0 and mf.get("file_count") == len(fmap), "manifest meta")
    check(mf.get("revision") == "rev5", "manifest revision rev5")
    actual = set()
    for sub in ("inputs", "results", "baselines"):
        sd = root / sub
        check(sd.is_dir(), f"missing {sub}/")
        for p in sd.rglob("*"):
            if p.is_file():
                rel = p.relative_to(root).as_posix()
                if rel != "results/sha256_manifest.json":
                    actual.add(rel)
    exp = set(fmap.keys())
    check(actual == exp, f"manifest diff missing={sorted(exp - actual)} extra={sorted(actual - exp)}")
    for rel, meta in sorted(fmap.items()):
        data = (root / rel).read_bytes()
        check(b"\r" not in data, f"CRLF {rel}")
        check(len(data) == meta["bytes"] and len(data) <= 65536, f"size {rel}")
        check(hashlib.sha256(data).hexdigest() == meta["sha256"], f"sha256 {rel}")
        txt = data.decode("utf-8")
        check(LOCAL_PATH_RE.search(txt) is None, f"local path {rel}")
        check(("Inf" + "inite") not in txt and ("2 to " + "3 mDa") not in txt, f"banned display phrasing in {rel}")
        check(("failed " + "max_expect_keep") not in txt and ("did not clear " + "max_expect_keep") not in txt, f"stale prefilter exclusion claim in {rel}")


def verify_domain_a_fig5a(root: Path) -> dict[str, object]:
    close(DELTA_HCA_VS_E, 35.966986, 1e-5, "dHca_E")
    close(DELTA_H35CL_MINUS_HCA, 0.009692, 1e-5, "dHCl_Hca")
    close(DELTA_HCA_VS_M, 33.969094, 1e-5, "dHca_M")
    close(UNIMOD_1384_NET_MET, 33.969094, 1e-5, "Unimod1384_net_Met")
    close(UNIMOD_1384_NET_MET - DELTA_HCA_VS_M, 0.0, 1e-9, "Unimod1384_eq_Hca_M")
    nist_34s_2c13_mda = (
        (Decimal("33.967867004") - Decimal("31.9720711744"))
        - 2 * (Decimal("13.00335483507") - Decimal("12"))
    ) * Decimal("1000")
    check(f"{abs(nist_34s_2c13_mda):.5f}" == "10.91384", f"NIST 34S vs 2x13C mDa mismatch: {nist_34s_2c13_mda}")
    close((AA_MASS["P"] + HCA_RESIDUE_MASS) - (AA_MASS["D"] + AA_MASS["M"] + MASS_O), 0.0, 1e-6, "P+Hca==D+Mox")
    close((AA_MASS["V"] + HCA_RESIDUE_MASS) - (AA_MASS["T"] + AA_MASS["M"] + 2 * MASS_O), 0.0, 1e-6, "V+Hca==T+Mdiox")
    il_dy_mda = ((AA_MASS["L"] + HCA_RESIDUE_MASS) - (AA_MASS["D"] + AA_MASS["Y"])) * 1000.0
    close(il_dy_mda, 3.3713, 0.005, "IL_DY_mDa")
    check(il_dy_mda > 3.0, "IL_DY near-isobar")

    s_i18, s_l20 = "AYSMGPDSDILVDPEKTMSLGKPVGK", "AYSMGPDSDILVDPEKTISMGKPVGK"
    m_i18 = sum(AA_MASS[c] for c in s_i18) + MASS_H2O + 2 * MASS_O
    m_l20 = sum(AA_MASS[c] for c in s_l20) + MASS_H2O + 2 * MASS_O
    close(m_i18, 2766.345584, 1e-5, "I18_mass"); close(m_i18 - m_l20, 0.0, 1e-9, "I18_L20_eq")
    f18, f20 = fragment_masses_z1(s_i18, {4: MASS_O, 18: MASS_O}), fragment_masses_z1(s_l20, {4: MASS_O, 20: MASS_O})
    close(f18["y14"], 1502.788306, 1e-5, "y14"); close(f18["y14"] - f20["y14"], 0.0, 1e-9, "y14_eq")
    close(f18["y11"], 1161.666006, 1e-5, "y11"); close(f18["y11"] - f20["y11"], 0.0, 1e-9, "y11_eq")
    close(f20["y8"] - f18["y8"], 33.951336, 1e-4, "dy8"); close(f20["y7"] - f18["y7"], 33.951336, 1e-4, "dy7")

    b2_so3, ta_int = AA_MASS["S"] + HCA_RESIDUE_MASS + MASS_PROTON - MASS_SO3, AA_MASS["T"] + AA_MASS["A"] + MASS_PROTON
    close(b2_so3, 173.092068721, 1e-8, "7829_b2_so3_exact"); close(b2_so3 - ta_int, 0.0, 1e-9, "7829_TA_eq")

    s3, s4, s7 = (fragment_masses_z1("SLEEVLETLHAR", {p_: DELTA_HCA_VS_E}) for p_ in (3, 4, 7))
    v3, v4, v7 = ({round(v, 5) for v in d.values()} for d in (s3, s4, s7))
    u37, ex37 = v3 | v7, (v3 | v7) - v4
    check(len(v4) == 22 and len(u37) == 30 and v4.issubset(u37) and len(ex37) == 8, "S4 subset")

    peaks, peaks_f = [], []
    for row in load_tsv(root, "inputs/fig5a_scan14281_peaks.tsv"):
        check("scan=14281" in row["scan_id"], "scan_id 14281")
        peaks.append((float(row["mz"]), float(row["intensity"])))
        peaks_f.append((Fraction(row["mz"]), Fraction(row["intensity"])))
    check(len(peaks) == 385, "385 peaks")
    close(max(i for _, i in peaks), 46077.95, 0.05, "bpi 14281")

    def match_peak(theo: float, tol: float = 15.0):
        best = None
        for mz, inten in peaks:
            if abs(mz - theo) / theo * 1e6 <= tol and (best is None or inten > best[1]):
                best = (mz, inten)
        return best

    def ppm_err(obs: float, theo: float) -> float:
        return abs((obs - theo) / theo * 1e6)

    lp = []
    for nm in ("b3", "b4", "y5", "y6", "y8", "y9"):
        h = match_peak(s4[nm])
        check(h is not None, f"lbl {nm}")
        lp.append(ppm_err(h[0], s4[nm]))
    close(min(lp), 0.377, 0.01, "lbl_min_ppm"); close(max(lp), 4.376, 0.01, "lbl_max_ppm")
    xp = [ppm_err(h[0], t) for t in s4.values() if (h := match_peak(t)) is not None]
    check(len(xp) == 16 and sum(1 for v in ex37 if match_peak(v) is not None) == 0, "16/22 X4, 0/8 flank")
    close(max(xp), 14.828, 0.02, "x4_max_ppm")
    for grp, ok_hca in ((("b4", "b5", "b7", "y9"), True), (("y10", "b8", "b9", "b10"), False)):
        for nm in grp:
            h = match_peak(s4[nm])
            check(h is not None and (ppm_err(h[0], s4[nm]) < ppm_err(h[0], s4[nm] + DELTA_H35CL_MINUS_HCA)) is ok_hca, f"Hca/HCl {nm}")

    fig5a = load_json(root, "inputs/fig5a_replicates_and_bounds.json")
    cut_ev = fig5a["primary_scan"]["cut_evidence"]
    check(len(cut_ev) == 8, "expected 8 cut_evidence")
    cut_by_ion = {r["ion"]: r for r in cut_ev}
    for row in cut_ev:
        for mk, pk, dk in (("mz_x4_z1", "noise_x4", "noise_x4_median50"), ("mz_alt_z1", "noise_alt", "noise_alt_median50")):
            mf = Fraction(str(row[mk]))
            close(float(row[pk]), round(float(local_quantile_frac(peaks_f, mf, Fraction(1, 10))), 1), 1e-6, f"p10 {row['ion']}:{pk}")
            close(float(row[dk]), float(local_quantile_frac(peaks_f, mf, Fraction(1, 2))), 1e-4, f"med50 {row['ion']}:{dk}")

    x3_w, x4_w, x7_w = Fraction(13, 20), Fraction(0), Fraction(7, 20)
    check(x3_w + x4_w + x7_w == 1, "simplex sum")

    def sig_f(mf: Fraction) -> Fraction:
        return max((i for t, i in peaks_f if abs(t - mf) * 1000000 <= 15 * mf), default=Fraction(0))

    dfb = fig5a["primary_scan"]["dual_floor_bounds"]
    dual_rcrit: dict[str, dict[str, float]] = {}
    exact_14281: dict[str, Fraction] = {}
    for mode, exp_rcrits, exp_r2, exp_r4, exp_w_ok in (
        ("p10_50mz_rounded_0p1", (19.8566, 9.3092, 5.7996), 43.0825, 15.7542, False),
        ("literal_median_50mz", (13.4039, 6.1199, 3.6849), 27.0944, 0.0, True),
    ):
        dual_rcrit[mode] = {}
        dm = dfb[mode]
        for mult, exp_rc in zip((1, 2, 3), exp_rcrits):
            up2, lo2, up4, lo4, q3m, q46m, w_ok = Fraction(1), Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(0), True
            for r in cut_ev:
                m4, ma = Fraction(str(r["mz_x4_z1"])), Fraction(str(r["mz_alt_z1"]))
                na, nb = (Fraction(str(r["noise_x4"])), Fraction(str(r["noise_alt"]))) if mode[0] == "p" else (
                    local_quantile_frac(peaks_f, m4, Fraction(1, 2)), local_quantile_frac(peaks_f, ma, Fraction(1, 2))
                )
                q = max(Fraction(0), sig_f(m4) - mult * na) / (mult * nb)
                if r["cut_k"] == 3:
                    q3m = max(q3m, q)
                    up2, b4 = min(up2, Fraction(2) / (2 + q)), Fraction(4) / (4 + q)
                    up4 = min(up4, b4)
                    if mult == 3 and x3_w > b4:
                        w_ok = False
                else:
                    q46m = max(q46m, q)
                    lo2, b4 = max(lo2, q / (2 + q)), q / (4 + q)
                    lo4 = max(lo4, b4)
                    if mult == 3 and (x3_w + x4_w) < b4:
                        w_ok = False
            rc = math.sqrt(float(q3m * q46m))
            r2p, r4p = float(max(Fraction(0), lo2 - up2)) * 100.0, float(max(Fraction(0), lo4 - up4)) * 100.0
            close(rc, exp_rc, 0.002, f"{mode}_{mult}x_rcrit")
            close(float(dm["rcrit"][f"{mult}x"]), rc, 1e-4, f"stored {mode} rcrit {mult}x")
            close(float(dm["min_x4_pct"][f"{mult}x_r2"]), r2p, 0.01, f"stored {mode} {mult}x_r2")
            close(float(dm["min_x4_pct"][f"{mult}x_r4"]), r4p, 0.01, f"stored {mode} {mult}x_r4")
            dual_rcrit[mode][f"{mult}x_noise"] = round(rc, 4)
            if mult == 3:
                close(r2p, exp_r2, 0.01, f"{mode}_r2")
                close(r4p, exp_r4, 0.01, f"{mode}_r4")
                check(w_ok is exp_w_ok, f"{mode} zero_x4_assignment mismatch")
                a34 = dm["at_3x_r4"]
                close(float(a34["upper_x3_b3"]), float(up4), 1e-5, f"stored {mode} upper_x3_b3")
                lk = "lower_x3_plus_x4_b5" if mode[0] == "p" else "lower_x3_plus_x4_y6"
                close(float(a34[lk]), float(lo4), 1e-5, f"stored {mode} {lk}")
                close(float(a34["min_x4"]), r4p / 100.0, 1e-5, f"stored {mode} min_x4")
                check(a34["no_x4_feasible"] is exp_w_ok, f"stored {mode} no_x4_feasible")
                if mode[0] == "p":
                    exact_14281["p10_r2"] = lo2 - up2
                    exact_14281["p10_r4"] = lo4 - up4
                    exact_14281["p10_r4_outward"] = Fraction(math.floor(10000 * lo4), 10000) - Fraction(math.ceil(10000 * up4), 10000)
                    check(exact_14281["p10_r2"] == Fraction(2018949496133, 4686238796213), "p10 3x r<=2 exact min_x4")
                    check(exact_14281["p10_r4"] == Fraction(1201418710133, 7626038358293), "p10 3x r<=4 exact min_x4")
                    check(exact_14281["p10_r4_outward"] == Fraction(63, 400), "p10 3x r<=4 outward 1e-4")
                if mode[0] == "l":
                    exact_14281["med_r2"] = lo2 - up2
                    exact_14281["med_r4"] = max(Fraction(0), lo4 - up4)
                    exact_14281["med_lo4"] = lo4
                    exact_14281["med_up4"] = up4
                    exact_14281["med_outward_lo4"] = Fraction(math.floor(10000 * lo4), 10000)
                    exact_14281["med_outward_up4"] = Fraction(math.ceil(10000 * up4), 10000)
                    exact_14281["med_outward_y6_slack"] = exact_14281["med_outward_lo4"] - lo4
                    exact_14281["med_interior_y6_slack"] = x3_w - lo4
                    exact_14281["med_boundary_b3_slack"] = up4 - lo4
                    exact_14281["med_boundary_x7"] = Fraction(1) - lo4
                    check(exact_14281["med_r2"] == Fraction(3106641306043, 11466003874663), "med50 3x r<=2 exact min_x4")
                    check(exact_14281["med_r4"] == 0, "med50 3x r<=4 exact min_x4")
                    check(lo4 == Fraction(3844481, 6064577) and up4 == Fraction(2337432, 3482963), "med50 3x r<=4 exact interval")
                    check(x3_w - lo4 == Fraction(1949881, 121291540) and up4 - x3_w == Fraction(1470121, 69659260), "med50 interior (13/20,0,7/20) exact slacks")
                    check(exact_14281["med_outward_y6_slack"] == Fraction(-1456397, 60645770000) < 0, "med50 outward 6339/10000 fails unrounded y6")
                    close(float(up4), 0.6711045, 1e-5, "med50_b3_up")
                    close(float(lo4), 0.6339240, 1e-5, "med50_y6_lo")

    check(dfb["literal_median_50mz"]["at_3x_r4"]["zero_x4_assignment"] == {"x3": "13/20", "x4": "0", "x7": "7/20"}, "zero_x4_assignment")

    grid = fig5a["primary_scan"]["bounds_sensitivity_grid"]
    check(len(grid) >= 6, "bounds_sensitivity_grid<6")
    for idx, entry in enumerate(grid):
        r_hi, mult = float(entry["r_envelope"][1]), float(entry["noise_mult"])
        for c in entry["constraints"]:
            row = cut_by_ion[c["ion"]]
            m = match_peak(float(row["mz_x4_z1"]))
            check(m is not None, f"grid peak {c['ion']}")
            sl, ua = max(0.0, m[1] - mult * float(row["noise_x4"])), mult * float(row["noise_alt"])
            if row["x4_role"] == "X4_unshifted":
                lf, hf = Fraction(0), Fraction(min(10000, math.ceil(((r_hi * ua) / (sl + r_hi * ua) if (sl + r_hi * ua) > 0 else 1.0) * 10000)), 10000)
            else:
                lf, hf = Fraction(max(0, math.floor((sl / (sl + r_hi * ua) if (sl + r_hi * ua) > 0 else 0.0) * 10000)), 10000), Fraction(1)
            check(Fraction(c["lo_shift_fraction"]) == lf and Fraction(c["hi_shift_fraction"]) == hf, f"grid[{idx}] {c['ion']}")
        s, res = solve_x4_bounds_from_constraints(entry["constraints"]), entry["result"]
        check(all(s[k] == res[k] for k in ("status", "A_bounds", "B_bounds", "no_X4_feasible", "X4_min", "X4_max")), f"grid[{idx}] res")

    ms1 = [r for r in fig5a["primary_scan"]["ms1_clean_scans_summary"] if r.get("m0_int") and r.get("m1_int") and r.get("m2_int")]
    check(len(ms1) == 10, "10 MS1 triplets")
    close(sum(float(r["m1_int"]) for r in ms1) / sum(float(r["m0_int"]) for r in ms1), 0.9494, 0.002, "ms1_m1_m0")
    close(sum(float(r["m2_int"]) for r in ms1) / sum(float(r["m0_int"]) for r in ms1), 0.4405, 0.002, "ms1_m2_m0")
    check(len(fig5a["replicated_13_scans"]) == 13 and len({r["raw_file"] for r in fig5a["replicated_13_scans"]}) == 10, "13 scans/10 files")
    check(fig5a["pxd011738_global_scan_totals"]["unmodified_sleee_found"] == 0, "0 unmod SLEEE")
    return {
        "n_fig5a": 6,
        "n_x4": 16,
        "n_flank": 0,
        "dual_rcrit": dual_rcrit,
        "n_replicates": 13,
        "exact_14281": exact_14281,
        "nist_34s_2c13_mda": float(nist_34s_2c13_mda),
    }


def verify_domain_b_dna_phasing(root: Path) -> dict[str, object]:
    d_rows = load_tsv(root, "inputs/dutch_rpoa_groel_phased_reads.tsv")
    raw_rpoa = [r for r in d_rows if r["record_type"] == "raw_read_rpoa"]
    asm_rpoa = [r for r in d_rows if r["record_type"] == "assembly_rpoa"]
    groel = [r for r in d_rows if r["record_type"] == "raw_read_groel_summary"]
    check(len(raw_rpoa) == 52 and sum(1 for r in raw_rpoa if r["source_id"] == "SRR8199877") == 29 and sum(1 for r in raw_rpoa if r["source_id"] == "SRR8199878") == 23, "Dutch rpoA split")
    bq: dict[str, int] = {}
    for r in raw_rpoa:
        sp = r["locus_or_read"].split("/")[0]
        bq[sp] = max(bq.get(sp, -1), int(r["min_q_codons"]))
        nt = r["oriented_36nt"]
        check(r["codons"] == "GAG/GAA/GAG" and int(r["atg_hits"]) == 0 and len(nt) == 36 and translate_nt(nt) == "SIEEVIETLHAR" and nt[6:12] == "GAGGAA" and nt[18:21] == "GAG", "Dutch 36nt")
    check(len(bq) == 50 and sum(1 for q in bq.values() if q >= 20) == 46 and sum(1 for q in bq.values() if q >= 30) == 39, "Dutch spots/Q20/Q30")
    check(len(asm_rpoa) == 6, "6 asm rpoA")
    tiers: dict[str, int] = {}
    for r in asm_rpoa:
        check(r["parent_aa"] == "SIEEVIETLHAR" and r["codons"] == "GAG/GAA/GAG" and int(r["atg_hits"]) == 0 and translate_nt(r["oriented_36nt"]) == "SIEEVIETLHAR", "asm rpoA")
        tiers[r["tier"]] = tiers.get(r["tier"], 0) + 1
    check(tiers == {"initial_soil_assembly": 4, "pot_zea_mays_assembly": 1, "pot_arabidopsis_assembly": 1}, "asm tiers")
    check(len(groel) == 5 and sum(int(r["n_hits"]) for r in groel) == 346 and sum(int(r["atg_hits"]) for r in groel) == 0, "Dutch GroEL")

    exp_pl = {
        "PPROT_0066490_RPOA_LOCUS": ("SIDEVIETLHAR", 31, 31, 29, 1, "D:GAC/E:GAG/E:GAA=28"),
        "PPROT_0249225_ILEEAKEEK": ("ILEEAKEEK", 28, 27, 25, 28, "E:GAA/E:GAA/E:GAA/E:GAA=28"),
        "PPROT_0249225_RSPSVNEEIYR": ("RSPSVNEEIYR", 20, 18, 17, 20, "E:GAA/E:GAG=20"),
        "PPROT_0642176_VNAVEYAQDESR": ("VNAVEYAQDESR", 36, 35, 31, 36, "E:GAA/E:GAG=36"),
        "PPROT_1046093_TTSAEAVIKSE": ("TTSAEAVIKSE", 5, 5, 5, 5, "E:GAA/E:GAA=5"),
        "PPROT_1279992_VAAEPSSIAYANLGDAR": ("VAAEPSSIAYANLGDAR", 7, 7, 7, 7, "E:GAA=7"),
        "PPROT_1279992_VAGANGGQVAIEGHDYER": ("VAGANGGQVAIEGHDYER", 4, 4, 4, 4, "E:GAA/E:GAA=4"),
        "PPROT_1279992_YADPSDNEELAAK": ("YADPSDNEELAAK", 7, 6, 6, 7, "E:GAA/E:GAG=7"),
        "PPROT_1965530_EFGAIYEFSR": ("EFGAIYEFSR", 43, 41, 39, 43, "E:GAA/E:GAG=43"),
        "PPROT_1965530_HAESLTGVTPTDGESPTGIR": ("HAESLTGVTPTDGESPTGIR", 21, 21, 20, 21, "E:GAA/E:GAA=21"),
        "PPROT_1965530_SPALFEGASADGSK": ("SPALFEGASADGSK", 41, 40, 33, 41, "E:GAA=41"),
    }
    p_rows = load_tsv(root, "inputs/palsa_srr11580890_phased_loci.tsv")
    by_loc = {r["locus_id"]: r for r in p_rows}
    check(len(p_rows) == 11 and set(by_loc) == set(exp_pl), "11 Palsa loci")
    for lid, (pep, nh, np_, nm, na, cod) in exp_pl.items():
        r = by_loc[lid]
        check(r["peptide"] == pep and (int(r["n_hits"]), int(r["n_pairs"]), int(r["n_unique_mols"]), int(r["n_exact_asm_nt"]), int(r["atg_hits"])) == (nh, np_, nm, na, 0) and cod in r["dominant_e_codons"], f"Palsa {lid}")
    check("TAG=5" in by_loc["PPROT_1046093_TTSAEAVIKSE"]["dominant_post_codon"], "TAG=5")
    check("D:GAC" in by_loc["PPROT_0066490_RPOA_LOCUS"]["dominant_e_codons"], "rpoA GAC codon window")
    check(tuple(sum(int(r[c]) for r in p_rows) for c in ("n_hits", "n_pairs", "n_unique_mols", "n_exact_asm_nt", "hits_q20_ecod", "hits_q20_span", "atg_hits")) == (243, 235, 216, 213, 227, 203, 0), "Palsa DNA totals incl 203 Q20 span")
    close((1.0 - 0.05 ** 0.2) * 100.0, 45.072, 0.01, "0_of_5_upper95")
    return {"dutch_q20_spots": 46, "palsa_exact_asm": 213, "palsa_q20_span": 203}


def verify_domain_c_dutch_blind(root: Path) -> dict[str, object]:
    d = load_json(root, "inputs/dutch_blind_sites_and_controls.json")
    sdb, ss = d["proteome_blinding"].get("comet_66run_search_db", {}), d["pxd011738_search_summary"]
    check((sdb.get("total_entries"), sdb.get("expressed_metag_proteins"), sdb.get("crap_contaminants"), sdb.get("parent_full_metag_entries")) == (43081, 42956, 125, 3799277), "Dutch DB")
    check((ss["runs_streamed"], ss["total_ms2_spectra"], ss["cysteine_fixed_mod_da"]) == (66, 1110900, 0.0), "Dutch search meta")
    cpar = ss.get("comet_search_parameters_exact", {})
    check("2.55" in str(cpar.get("isowin", {}).get("peptide_mass_tolerance", "")) and "precursor m/z" in str(cpar.get("isowin", {}).get("precursor_tolerance_type", "")), "Dutch isowin +-2.55 m/z params")
    for mode, eg, ew in (("strict", 0.1089, 0.8218), ("isowin", 0.0297, 0.495)):
        pi = ss["permutation_invariance_expect5e3"][mode]
        check(pi["spectral_scores_changed"] == 0 and pi["peptide_ids_changed"] == 0 and pi["site_localizations_changed"] == 0, f"perm {mode}")
        close(float(pi["global_perm_p_ge"]), eg, 0.001, f"perm_g {mode}")
        close(float(pi["within_prot_perm_p_ge"]), ew, 0.001, f"perm_w {mode}")
    dr = d["dutch_decoy_ratios"]
    check((dr["strict"]["global_1pct_decoys"], dr["strict"]["global_1pct_targets"], dr["isowin"]["global_1pct_decoys"], dr["isowin"]["global_1pct_targets"]) == (133, 198, 175, 341), "Dutch decoys")
    for mode, cut, et, epa, epo in (
        ("strict", "ev_1e3", (3, 1, 1481, 2, 1, 4324), 0.075628, 0.109225),
        ("strict", "ev_5e3", (8, 1, 1717, 12, 2, 5009), 0.151084, 0.195136),
        ("isowin", "ev_1e3", (4, 4, 1507, 1, 3, 4432), 0.003121, 0.016592),
        ("isowin", "ev_5e3", (6, 4, 1821, 2, 9, 5384), 0.039920, 0.004518),
    ):
        c = d["symmetric_contingency_tables"][mode][cut]["all_proteins_symmetric"]["cells"]
        ot = tuple(c.get(k, 0) for k in ("gaa_x", "gaa_both", "gaa_e", "gag_x", "gag_both", "gag_e"))
        check(ot == et, f"Dutch cells {mode}/{cut}")
        close(fisher_exact(ot[0] + ot[1], ot[2], ot[3] + ot[4], ot[5])[2], epa, 1e-4, f"Dutch p_both {mode}/{cut}")
        close(fisher_exact(ot[0], ot[2], ot[3], ot[5])[2], epo, 1e-4, f"Dutch p_omit {mode}/{cut}")
    cb_all = d["control_battery_14shift_sample16_run1"]
    for key, et, r13e, r14e in (("strict_ev1e3", 2, 10, 11), ("strict_ev5e3", 6, 9, 10), ("isowin_ev1e3", 9, 5, 5), ("isowin_ev2e3_modpep", 10, 2, 2), ("isowin_ev5e3", 14, 7, 7)):
        cb = cb_all[key]
        vals = list(cb["ctrl_by_shift"].values())
        check(len(vals) == 12 and cb["target_E35p967"] == et and cb["n_total_incl_D"] == 14, f"Dutch null {key}")
        close(statistics.mean(vals), float(cb["ctrl_mean"]), 0.01, f"ctrl_mean {key}")
        check(1 + sum(1 for v in vals if v >= et) == r13e == cb["rank_ge"] and 1 + sum(1 for v in vals + [cb["ctrl_D35p967"]] if v >= et) == r14e == cb["rank_ge_incl_D"], f"Dutch rank {key}")
    lk = d["gaa_restriction_leakage_diagnostic"]
    s1, sg = lk["strict"]["expect_le_1.00e-03"], lk["strict"]["expect_le_3.05e-02"]
    i1, ig = lk["isowin"]["expect_le_1.00e-03"], lk["isowin"]["expect_le_4.44e-02"]
    check(s1["unrestricted_e_x_by_codon"] == {"gag": 10, "gaa": 7} and s1["gaa_restricted_outcomes"] == {"gaa_x": 11, "reverted_to_unmod": 3, "lost": 3} and s1["n_non_gaa_flipped_to_gaa_x_isomer"] == 4, "strict 1e-3 leak")
    check(sum(sg["unrestricted_e_x_by_codon"].values()) == sum(sg["gaa_restricted_outcomes"].values()) == 198, "strict 1pct sum 198")
    check(i1["unrestricted_e_x_by_codon"] == {"gaa": 14, "gag": 12, "mixed": 1} and i1["gaa_restricted_outcomes"] == {"gaa_x": 18, "reverted_to_unmod": 8, "lost": 1} and sum(i1["unrestricted_e_x_by_codon"].values()) == sum(i1["gaa_restricted_outcomes"].values()) == 27, "isowin 1e-3 leak 27")
    check(ig["unrestricted_e_x_by_codon"] == {"gaa": 115, "gag": 206, "mixed": 19, "unknown": 1} and ig["gaa_restricted_outcomes"] == {"gaa_x": 168, "reverted_to_unmod": 140, "lost": 33} and sum(ig["unrestricted_e_x_by_codon"].values()) == sum(ig["gaa_restricted_outcomes"].values()) == 341, "isowin 1pct leak 341")

    fg = d["forensic_top_discordant_gag_dprot_1351389"]
    scans = fg["scans_sample"]
    check("true_identity" not in fg and "analytical_alternative" in fg and fg["strict_min_expect"] == 5.21e-09 and fg["isowin_min_expect"] == 1.82e-07 and len(scans) == 15, "DPROT_1351389 meta")
    check("-C -2H +3O" in fg.get("unimod_1384_net_formula_from_Met", ""), "Unimod 1384 net formula")
    check({z: sum(1 for s in scans if int(s["z"]) == z) for z in (2, 3, 4)} == {2: 9, 3: 5, 4: 1}, "DPROT_1351389 z")
    z2_neg = [float(s["dm_da"]) for s in scans if int(s["z"]) == 2 and float(s["dm_da"]) < -0.5]
    z3_neg = [float(s["dm_da"]) for s in scans if int(s["z"]) == 3 and float(s["dm_da"]) < -1.5]
    z4_rows = [s for s in scans if int(s["z"]) == 4]
    other_z23 = [s for s in scans if (int(s["z"]) == 2 and float(s["dm_da"]) >= -0.5) or (int(s["z"]) == 3 and float(s["dm_da"]) >= -1.5)]
    check(len(z2_neg) == 6 and len(z3_neg) == 4 and len(other_z23) == 4 and len(z4_rows) == 1, "15-row 6+4+4+1 split")
    check(z4_rows[0]["scan"] == 7237 and abs(float(z4_rows[0]["dm_da"]) - (-2.00794)) < 1e-4, "15th row 7237 z=4 M+0 -2.00794")
    close(statistics.median(z3_neg), -2.0208, 0.01, "z3 neg dM")
    close(statistics.median(z2_neg), -1.0112, 0.01, "z2 neg dM")
    check(any("+3.3713 mDa" in s and "NOT exact" in s for s in d["exact_hca_dipeptide_isomers"]), "IL+Hca vs D+Y")
    return {"dutch_search_db_entries": 43081}


def verify_domain_d_palsa_and_chem(root: Path) -> dict[str, object]:
    p = load_json(root, "inputs/palsa_blind_sites_and_controls.json")
    psdb = p["proteome_blinding"].get("comet_108run_search_db", {})
    check(psdb.get("total_entries") == 6647 and psdb.get("stage_a_unmodified_proteins") == 6522 and psdb.get("crap_contaminants") == 125 and psdb.get("parent_full_metag_entries") == 4067822, "Palsa 6,647 DB mismatch")

    check(len(p["nine_habitat_108run_blind_summary"]) == 9, "expected 9 Palsa habitats")
    hab = {r["sample"]: r for r in p["nine_habitat_108run_blind_summary"]}
    check(hab["Iso_JGI_July_P3D_02"]["x_1pct_t"] == 37 and hab["Iso_JGI_July_P3D_02"]["x_1pct_d"] == 3, "P3D_02 37/3 mismatch")
    check(hab["Iso_JGI_June_S123M_14"]["x_1pct_t"] == 6 and hab["Iso_JGI_Aug_S1M_09"]["x_1pct_t"] == 9 and hab["Iso_JGI_July_E3D_05"]["x_1pct_t"] == 0, "habitat counts mismatch")

    # Two-search reconciliation (primary 37/22 vs battery 35/21)
    tsr = p.get("palsa_two_search_reconciliation", {})
    check(
        tsr.get("primary_all_e_search", {}).get("margin_targets_1pct") == 37
        and tsr.get("primary_all_e_search", {}).get("margin_targets_ev1e3") == 22
        and tsr.get("control_battery_focal_search", {}).get("margin_targets_1pct") == 35
        and tsr.get("control_battery_focal_search", {}).get("margin_targets_ev1e3") == 21,
        "two-search 37/22 vs 35/21",
    )
    diff_keys = [x["scan_key"] for x in tsr.get("exact_scan_key_diff", {}).get("primary_only_1pct_scans", [])]
    check(
        diff_keys == ["06:4154", "08:6430"]
        and tsr["exact_scan_key_diff"]["battery_only_scans"] == []
        and tsr["exact_scan_key_diff"].get("primary_only_ev1e3_scans") == ["06:4154"],
        "two-search diff keys",
    )

    # 3-habitat 17-shift batteries
    bats = p["empirical_null_17shift_batteries"]
    check(len(bats) == 3, "expected 3 habitats with 17-shift batteries")
    p3d_null = bats["Iso_JGI_July_P3D_02"]
    tgt_p3d = [r for r in p3d_null if r["is_target"] == 1][0]
    ctrls_p3d = [r for r in p3d_null if r["is_target"] == 0]
    check(len(p3d_null) == 17 and tgt_p3d["t_1pct_margin"] == 35 and all(tgt_p3d["t_1pct_margin"] > c["t_1pct_margin"] for c in ctrls_p3d), "P3D_02 1% rank 1/17 failed")
    check(tgt_p3d["t_expect1e3_margin"] == 21 and sum(c["t_expect1e3_margin"] for c in ctrls_p3d) == 23, "P3D_02 <=0.001 all-16 sum 23 mismatch")
    close(sum(c["t_expect1e3_margin"] for c in ctrls_p3d) / 16.0, 1.4375, 1e-6, "P3D_02 <=0.001 all-16 mean 1.4375")

    e3d_null = {r["shift_id"]: r for r in bats["Iso_JGI_July_E3D_05"]}
    check(e3d_null["e_p35.967_target"]["t_1pct_margin"] == 0 and e3d_null["e_p35.967_target"]["t_expect1e3_margin"] == 0, "Fen focal must be 0")
    check(e3d_null["d_p35.967"]["t_1pct_margin"] == 1 and e3d_null["d_p35.967"]["t_expect1e3_margin"] == 1, "Fen D+35.967 nonzero control must be 1")
    check(e3d_null["e_p37.967"]["t_1pct_margin"] == 1 and e3d_null["e_p37.967"]["t_expect1e3_margin"] == 1, "Fen E+37.967 nonzero control must be 1")

    s123_null = bats["Iso_JGI_June_S123M_14"]
    tgt_s123 = [r for r in s123_null if r["is_target"] == 1][0]
    n_gt_s123 = sum(1 for r in s123_null if r["is_target"] == 0 and r["t_1pct_margin"] > tgt_s123["t_1pct_margin"])
    n_eq_s123 = sum(1 for r in s123_null if r["is_target"] == 0 and r["t_1pct_margin"] == tgt_s123["t_1pct_margin"])
    check(tgt_s123["t_1pct_margin"] == 6 and n_gt_s123 == 2 and n_eq_s123 == 1, f"S123M_14 expected 2 greater + 1 tied (rank 4/17), got {n_gt_s123}/{n_eq_s123}")

    mhca = {r["sample"]: r for r in p["nine_habitat_m_hca_vs_diox_audit"]}
    check(len(mhca) == 9 and mhca["Iso_JGI_July_P3D_02"]["m_hca_1pct_t"] == 0 and mhca["Iso_JGI_July_P3D_02"]["m_hca_expect1e3_t"] == 0, "m_hca P3D_02")
    check(any(h.get("diox_better") is True for h in mhca["Iso_JGI_Aug_P2M_11"]["top_hits"]) and any(h.get("diox_better") is True for h in mhca["Iso_JGI_June_S123M_14"]["top_hits"]), "m_hca diox_better")

    pdp = p["palsa_dna_provenance"]
    dd = pdp["dedup_reconciliation"]
    check("SAMN07125042" in pdp["assembly_biosample"] and "SAMN14504100" in pdp["raw_read_biosample"], "Palsa BioSamples")
    check((dd["per_locus_ordered_pref30_sum"], dd["global_ordered_pref30_unique"], dd["global_canonical_pref30_unique"]) == (216, 214, 212), "Palsa dedup counts")
    check(dd["cross_locus_overlapping_pairs"] == ["SRR11580890.11867989", "SRR11580890.27771500"] and dd["orientation_flipped_duplicate_pairs"] == [["SRR11580890.4318009", "SRR11580890.10314599"], ["SRR11580890.11687830", "SRR11580890.15958561"]], "Palsa dedup IDs")

    scan_rows, opp_rows = load_tsv(root, "inputs/palsa_scan_to_site_rebuilt.tsv"), load_tsv(root, "inputs/palsa_protein_e_opportunities.tsv")
    check(len(scan_rows) == 58 and len(opp_rows) == 1337, "Palsa scan/opp sizes")
    r12352 = [r for r in scan_rows if r["frac_no"] == "04" and r["scan"] == "12352"]
    check(len(r12352) == 1 and r12352[0]["site_key"] == "PPROT_1222603:85" and r12352[0]["codon"] == "GAG" and int(r12352[0]["passes_margin_0p2"]) == 0, "12352 provenance")
    prim_scans = {(r["frac_no"], r["scan"]): r for r in scan_rows if int(r["passes_margin_0p2"]) == 1}
    check(len(prim_scans) == 37 and all(r["best_unmod_peptide"] == "" and float(r["best_unmod_xcorr"]) == 0.0 for r in prim_scans.values()), "37 primary blank best_unmod")
    check(max(float(r["comet_expect"]) for r in prim_scans.values()) == 0.0405, "primary max retained expect 0.0405")

    sc_stored = p["p3d02_symmetric_codon_tables"]["scan_level_rebuilt_scenarios"]
    for lbl, jkey, req_m, ev3, drops, exp_nx, exp_all, exp_pall, exp_xp, exp_pxp, exp_ue in (
        ("leg38", "legacy_38xpsms_1pct", False, False, (), 11, (27, 965, 1, 1162), 1.037917e-8, (27, 0, 1, 18), 6.740091e-12, (4, 2)),
        ("leg_d8017", "legacy_38xpsms_delete_8017", False, False, ("10:8017",), 11, (27, 965, 1, 1163), 1.025293e-8, (27, 0, 1, 19), 2.868124e-12, (3, 2)),
        ("con37", "consistent_margin0p2_37xpsms_1pct", True, False, (), 10, (27, 965, 0, 1162), 6.670972e-10, (27, 0, 0, 18), 5.827898e-13, (4, 2)),
        ("con_d8017", "consistent_margin0p2_delete_8017", True, False, ("10:8017",), 10, (27, 965, 0, 1163), 6.587392e-10, (27, 0, 0, 19), 2.407175e-13, (3, 2)),
        ("con_d9094", "consistent_margin0p2_delete_9094", True, False, ("12:9094",), 10, (27, 965, 0, 1162), 6.670972e-10, (27, 0, 0, 18), 5.827898e-13, (2, 1)),
        ("con_dboth", "consistent_margin0p2_delete_8017_and_9094", True, False, ("10:8017", "12:9094"), 10, (27, 965, 0, 1163), 6.587392e-10, (27, 0, 0, 19), 2.407175e-13, (1, 1)),
        ("ev1e3", "ev1e3_margin0p2", True, True, (), 6, (17, 544, 0, 647), 1.905539e-6, (17, 0, 0, 9), 3.200461e-7, (2, 1)),
        ("ev1e3_d8017", "ev1e3_margin0p2_delete_8017", True, True, ("10:8017",), 6, (17, 544, 0, 648), 1.878745e-6, (17, 0, 0, 10), 1.185356e-7, (1, 1)),
    ):
        nx, ca, cx, xp_ids, by_prot = replay_palsa_sites(scan_rows, opp_rows, req_m, ev3, drops)
        a_t = (ca.get("GAA", {}).get("X", 0), ca.get("GAA", {}).get("E", 0), ca.get("GAG", {}).get("X", 0), ca.get("GAG", {}).get("E", 0))
        x_t = (cx.get("GAA", {}).get("X", 0), cx.get("GAA", {}).get("E", 0), cx.get("GAG", {}).get("X", 0), cx.get("GAG", {}).get("E", 0))
        unres = ca.get("GAA", {}).get("UNRESOLVED", 0) + ca.get("GAG", {}).get("UNRESOLVED", 0)
        excl = ca.get("GAA", {}).get("EXCLUDED", 0) + ca.get("GAG", {}).get("EXCLUDED", 0)
        check(nx == exp_nx and a_t == exp_all and x_t == exp_xp and (unres, excl) == exp_ue, f"Palsa replay {lbl}")
        pa, px = fisher_exact(*a_t)[2], fisher_exact(*x_t)[2]
        close(pa, exp_pall, max(exp_pall * 1e-4, 1e-12), f"replay {lbl} all_p")
        close(px, exp_pxp, max(exp_pxp * 1e-4, 1e-14), f"replay {lbl} xp_p")
        sj = sc_stored[jkey]
        check((sj["all_gaa_x"], sj["all_gaa_e"], sj["all_gag_x"], sj["all_gag_e"]) == a_t and sj["xp_n"] == nx and (sj["xp_gaa_x"], sj["xp_gaa_e"], sj["xp_gag_x"], sj["xp_gag_e"]) == x_t, f"stored scenario {jkey}")
        if "all_p" in sj:
            close(float(sj["all_p"]), pa, max(pa * 1e-4, 1e-12), f"stored {jkey} all_p")
        close(float(sj["xp_p"]), px, max(px * 1e-4, 1e-14), f"stored {jkey} xp_p")
        if lbl == "con37":
            # Descriptive protein subsets: 5/10 dual-codon (17/17 vs 0/18) and drop top 2 (14/14 vs 0/13)
            def sp_(pids):
                return (
                    sum(by_prot[q].get("GAA", {}).get("X", 0) for q in pids),
                    sum(by_prot[q].get("GAA", {}).get("E", 0) for q in pids),
                    sum(by_prot[q].get("GAG", {}).get("X", 0) for q in pids),
                    sum(by_prot[q].get("GAG", {}).get("E", 0) for q in pids),
                )
            dual_p = [q for q in xp_ids if (sp_([q])[0] + sp_([q])[1]) > 0 and (sp_([q])[2] + sp_([q])[3]) > 0]
            check(len(dual_p) == 5 and sp_(dual_p) == (17, 0, 0, 18), "5/10 dual-codon 17/17 vs 0/18")
            no2_p = [q for q in xp_ids if q not in {"PPROT_1279992", "PPROT_1965530"}]
            check(sp_(no2_p) == (14, 0, 0, 13), "drop top-2 14/14 vs 0/13")
            dps = sc_stored["descriptive_protein_subsets_37_primary"]
            check(dps["dual_codon_classified_xprots"]["n_proteins"] == 5 and dps["dual_codon_classified_xprots"]["gaa"] == "17/17" and dps["dual_codon_classified_xprots"]["gag"] == "0/18", "stored dual 5/10")
            check(dps["drop_top_2_xprots"]["gaa"] == "14/14" and dps["drop_top_2_xprots"]["gag"] == "0/13", "stored drop top 2")
            o9094 = sc_stored["omit_9094_unresolved_excluded_change"]
            check(o9094["with_9094_unresolved_excluded"] == [4, 2] and o9094["without_9094_unresolved_excluded"] == [2, 1] and o9094["classified_cells_unchanged"] is True, "stored omit_9094 4/2->2/1")

    # 16-combination Palsa worst-case assignment sensitivity
    amb_keys = ["10:8017", "12:9094", "07:14917"]
    by_sfirst: dict[str, dict[str, str]] = {}
    for r in scan_rows:
        by_sfirst.setdefault(f"{r['frac_no']}:{r['scan']}", r)
    amb_opts = [[parse_x_positions(by_sfirst[k]["modified_peptide"]), parse_x_positions(by_sfirst[k]["alt_isomer_peptide"])] for k in amb_keys]
    s16_stored = sc_stored["assignment_sensitivity_16_combinations"]
    for req_m, skey_s, exp_ax, exp_at, exp_gx, exp_gt, exp_rr in (
        (True, "exclude_12352_least_favorable", 28, 995, 3, 1165, 10.927973),
        (False, "retain_12352_least_favorable", 28, 995, 4, 1166, 8.203015),
    ):
        min_rr, worst_t = None, None
        for trio in product(*amb_opts):
            _, ca, _, _, _ = replay_palsa_sites(scan_rows, opp_rows, req_m, False, assigned=dict(zip(amb_keys, trio)))
            ax, ae = ca.get("GAA", {}).get("X", 0), ca.get("GAA", {}).get("E", 0)
            gx, ge = ca.get("GAG", {}).get("X", 0), ca.get("GAG", {}).get("E", 0)
            if gx > 0:
                rr = Fraction(ax * (gx + ge), gx * (ax + ae))
                check(float(rr) >= 8.20, "16-combo enrichment direction")
                if min_rr is None or rr < min_rr:
                    min_rr, worst_t = rr, (ax, ax + ae, gx, gx + ge)
        check(worst_t == (exp_ax, exp_at, exp_gx, exp_gt), f"16-combo worst {skey_s}")
        close(float(min_rr), exp_rr, 1e-4, f"16-combo rr {skey_s}")
        st16 = s16_stored[skey_s]
        check((st16["gaa_x"], st16["gaa_total"], st16["gag_x"], st16["gag_total"]) == worst_t, f"stored 16-combo {skey_s}")
        close(float(st16["rate_ratio"]), float(min_rr), 1e-4, f"stored 16-combo rr {skey_s}")

    by_scan: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for r in scan_rows:
        if int(r["passes_margin_0p2"]) == 1 and int(r["is_localized"]) == 1:
            by_scan[(r["frac_no"], r["scan"])].append(r)
    m1, m3 = set(), set()
    for rs in by_scan.values():
        xr, er = [r for r in rs if r["site_role_in_scan"] == "X"], [r for r in rs if r["site_role_in_scan"] == "E_unmod_on_X_pep"]
        if len(xr) == 1 and len(er) == 1 and {xr[0]["codon"], er[0]["codon"]} == {"GAA", "GAG"}:
            check(xr[0]["codon"] == "GAA" and int(xr[0]["pep_pos_1based"]) < int(er[0]["pep_pos_1based"]), "first-E order")
            m1.add(xr[0]["plain_peptide"])
            if int(xr[0]["passes_ev1e3"]) == 1:
                m3.add(xr[0]["plain_peptide"])
    flim = sc_stored["matched_peptide_first_e_order_limitation"]
    check(len(m1) == 5 and len(m3) == 3 and flim["1pct_n_peptides"] == 5 and flim["ev1e3_n_peptides"] == 3 and flim["1pct_all_place_gaa_first"] is True and flim["ev1e3_all_place_gaa_first"] is True, "5/3 first-E")

    # Targeted forensics + DIRECT centroid peak-list verification for 12352 (138), 14917 (34), 7217 (217)
    tf = load_json(root, "inputs/targeted_4scans_forensics.json")
    check("3.1 Da" not in json.dumps(tf), "stale 3.1 Da in forensics")
    t14, t80, t78, t12, d72 = (
        tf["palsa_f07_14917_reverse_order"],
        tf["palsa_f10_8017_conflict"],
        tf["palsa_f04_7829_so3_confounder"],
        tf["palsa_f04_12352_legacy_gag_x_solved"],
        tf["dutch_sample15_run2_04_7217_mox_alternative"],
    )
    # 12352 direct peak list (138 centroids)
    check("n_fragments_matching_LGYDLTK" not in t12, "retired 9-diagnostic field reappeared")
    pk12 = load_simple_peaks(root, "inputs/palsa_f04_scan12352_peaks.tsv")
    check(len(pk12) == 138, "12352 138 centroids")
    f12u, f12x = fragment_masses_z1("LGYDLTK", {}), fragment_masses_z1("LGXLLTK", {})
    for sh in ("b2", "y1", "y2", "y3"):
        check(best_peak(pk12, f12u[sh], 15.0) is not None and abs(f12u[sh] - f12x[sh]) < 1e-9, f"12352 shared {sh}")
    h_y4 = best_peak(pk12, f12u["y4"], 15.0)
    check(h_y4 is not None and best_peak(pk12, f12x["y4"], 15.0) is None, "12352 y4 1-peak separation")
    close(h_y4[0], 476.272766, 1e-4, "12352 y4 obs")
    close(h_y4[2], 2.680, 0.01, "12352 y4 ppm LGYDLTK")
    close(ppm_signed(h_y4[0], f12x["y4"]), 4098.752, 0.05, "12352 y4 ppm LGXLLTK")
    gyd_theo = AA_MASS["G"] + AA_MASS["Y"] + AA_MASS["D"] + MASS_PROTON
    lgx_b3_theo = AA_MASS["L"] + AA_MASS["G"] + HCA_RESIDUE_MASS + MASS_PROTON
    h_gyd = best_peak(pk12, gyd_theo, 15.0)
    check(h_gyd is not None, "12352 GYD peak")
    close(gyd_theo, 336.119012, 1e-5, "12352 GYD theo")
    close(h_gyd[2], 2.744, 0.01, "12352 GYD ppm")
    close(ppm_signed(h_gyd[0], lgx_b3_theo), -7.286, 0.01, "12352 LGX b3 ppm")
    kf12 = t12["key_fragments_confirming_LGYDLTK"]
    close(float(kf12["int_b_GYD"]["theo_mz"]), 336.119012, 1e-5, "stored GYD theo")
    close(float(kf12["int_b_GYD"]["ppm"]), 2.744, 0.01, "stored GYD ppm")
    close(float(kf12["int_b_GYD"]["vs_LGEX_b3_ppm"]), -7.286, 0.01, "stored LGX b3 ppm")
    for nm, eu, ex in (("b4", 2.080, -5.425), ("y5", 2.992, -2.281), ("y6", 2.601, -2.241)):
        h = best_peak(pk12, f12u[nm], 15.0)
        check(h is not None, f"12352 {nm}")
        close(h[2], eu, 0.01, f"12352 {nm} u ppm")
        close(ppm_signed(h[0], f12x[nm]), ex, 0.01, f"12352 {nm} x ppm")

    # 14917 direct peak list (34 centroids; 16 intact + 20 applicable loss + 4 sulfur-free -SO3 = 40 numerical probes)
    pk14 = load_simple_peaks(root, "inputs/palsa_f07_scan14917_peaks.tsv")
    check(len(pk14) == 34 and t14["n_centroids"] == 34 and t14["n_common_ions"] == 7 and t14["discriminating_hits_E4_GAG"] == 0 and t14["discriminating_hits_E6_GAA"] == 0 and len(t14["subthreshold_reverse_order_5pct_fdr_scans"]) == 3, "14917 meta")
    f14_4_1, f14_6_1 = fragment_masses_z1("DLYXAEVGAAGVTR", {}), fragment_masses_z1("DLYEAXVGAAGVTR", {})
    f14_4_2, f14_6_2 = fragment_masses_z("DLYXAEVGAAGVTR", {}, 2), fragment_masses_z("DLYEAXVGAAGVTR", {}, 2)
    check(sum(1 for k, v in f14_4_1.items() if abs(v - f14_6_1[k]) < 1e-6 and best_peak(pk14, v, 15.0) is not None) == 7, "14917 7 common")
    p14_cnt = Counter()
    inapp_so3_ids: list[str] = []
    for pos, (d1, d2) in ((4, (f14_4_1, f14_4_2)), (6, (f14_6_1, f14_6_2))):
        for nm, st_, en_ in (("b4", 0, 4), ("b5", 0, 5), ("y10", 4, 14), ("y9", 5, 14)):
            shifted = st_ < pos <= en_
            for tgt, cat_ in (
                (d1[nm], "intact"),
                (d2[nm], "intact"),
                (d1[nm] - MASS_H2O, "applicable_loss"),
                (d1[nm] - MASS_NH3, "applicable_loss"),
                (d1[nm] - MASS_SO3, "applicable_loss" if shifted else "inapplicable_so3"),
            ):
                check(best_peak(pk14, tgt, 15.0) is None and best_peak(pk14, tgt, 20.0) is None, f"14917 disc peak {nm}")
                p14_cnt[cat_] += 1
                if cat_ == "inapplicable_so3":
                    inapp_so3_ids.append(f"E{pos}:{nm}:minus_SO3")
    check(p14_cnt == {"intact": 16, "applicable_loss": 20, "inapplicable_so3": 4}, f"14917 probe split {dict(p14_cnt)}")
    check(
        inapp_so3_ids == ["E4:y10:minus_SO3", "E4:y9:minus_SO3", "E6:b4:minus_SO3", "E6:b5:minus_SO3"],
        f"14917 computed inapplicable_so3_probe_ids mismatch: {inapp_so3_ids}",
    )
    pa14 = t14.get("probe_accounting_20ppm", {})
    check(
        pa14.get("total_numerical_probes") == 40
        and pa14.get("intact_site_discriminating_targets") == 16
        and pa14.get("exploratory_loss_probes_total") == 24
        and pa14.get("chemically_applicable_loss_probes") == 20
        and pa14.get("inapplicable_so3_on_sulfur_free_fragments") == 4
        and pa14.get("inapplicable_so3_probe_ids") == inapp_so3_ids
        and pa14.get("hits_15ppm") == 0
        and pa14.get("hits_20ppm") == 0,
        "14917 stored probe_accounting_20ppm mismatch",
    )

    # 8017, 9094, 7829
    check(t80["is_localized"] == 0 and tf["palsa_f12_9094_dual_x"]["e9_independently_localized"] is True and tf["palsa_f12_9094_dual_x"]["cut_1_to_4_discriminating_hits"] == 0, "8017/9094")
    close(float(t80["supporting_E8_GAA"]["y5+1"]["rel_bpi"]), 0.26562, 1e-4, "8017_y5_rel")
    close(float(t80["supporting_E9_GAG"]["b8+1"]["rel_bpi"]), 0.02576, 1e-4, "8017_b8_rel")
    close(float(t80["internal_ion_alternative_for_892p3353"]["ppm"]), 0.04, 0.02, "8017_int_ppm")
    check(t78["exact_formula_confounder"]["mass_diff_Da"] == 0.0, "7829 mass_diff")
    close(float(t78["candidate_so3_theo_mz"]), 173.092068721, 1e-8, "7829 exact 173.092068721")
    close(float(t78["candidate_so3_ratio_to_parent"]), 0.232576, 1e-4, "7829_so3_ratio")

    # 7217 direct peak list (217 centroids)
    pk72 = load_simple_peaks(root, "inputs/dutch_scan7217_peaks.tsv")
    check(len(pk72) == 217, "7217 217 centroids")
    s_i18, s_l20, s_e15 = "AYSMGPDSDILVDPEKTMSLGKPVGK", "AYSMGPDSDILVDPEKTISMGKPVGK", "AYSMGPDSDILVDPXKTISLGKPVGK"
    fi18_1, fi18_2 = fragment_masses_z1(s_i18, {4: MASS_O, 18: MASS_O}), fragment_masses_z(s_i18, {4: MASS_O, 18: MASS_O}, 2)
    fl20_1, fl20_2 = fragment_masses_z1(s_l20, {4: MASS_O, 20: MASS_O}), fragment_masses_z(s_l20, {4: MASS_O, 20: MASS_O}, 2)
    fe15_1, fe15_2 = fragment_masses_z1(s_e15, {4: MASS_O}), fragment_masses_z(s_e15, {4: MASS_O}, 2)
    n_i18 = sum(1 for v in list(fi18_1.values()) + list(fi18_2.values()) if best_peak(pk72, v, 15.0) is not None)
    n_l20 = sum(1 for v in list(fl20_1.values()) + list(fl20_2.values()) if best_peak(pk72, v, 15.0) is not None)
    n_e15 = sum(1 for v in list(fe15_1.values()) + list(fe15_2.values()) if best_peak(pk72, v, 15.0) is not None)
    check((n_i18, n_l20, n_e15) == (17, 17, 15), f"7217 z1+z2 matches {(n_i18, n_l20, n_e15)}")
    for d_ in (fi18_1, fi18_2, fl20_1, fl20_2):
        for nm in ("y7", "y8", "b18", "b19"):
            check(best_peak(pk72, d_[nm], 15.0) is None, f"7217 disc hit {nm}")
    m_2mox = sum(AA_MASS[c] for c in s_i18) + MASS_H2O + 2 * MASS_O
    loss_ch3soh = MASS_C + 4 * MASS_H + MASS_S32 + MASS_O
    h_l1_m1 = best_peak(pk72, (m_2mox - loss_ch3soh + MASS_13C_DIFF) / 2.0 + MASS_PROTON, 15.0)
    h_l2_m1 = best_peak(pk72, (m_2mox - 2 * loss_ch3soh + MASS_13C_DIFF) / 2.0 + MASS_PROTON, 15.0)
    h_l2_m3 = best_peak(pk72, (m_2mox - 2 * loss_ch3soh + 3 * MASS_13C_DIFF) / 2.0 + MASS_PROTON, 20.0)
    check(h_l1_m1 is not None and h_l2_m1 is not None and h_l2_m3 is not None, "7217 CH3SOH loss peaks")
    close(h_l1_m1[2], -2.877, 0.02, "7217 -1 CH3SOH M+1 ppm")
    close(h_l2_m1[2], -10.990, 0.02, "7217 -2 CH3SOH M+1 ppm")
    close(h_l2_m3[2], -17.676, 0.02, "7217 -2 CH3SOH M+3 ppm")
    check(abs(h_l2_m3[2]) > 15.0 and d72["ms2_ch3soh_envelopes"]["minus_2_CH3SOH_z2"]["13C3"].get("outside_15ppm_comparison") is True, "7217 -17.68 outside 15ppm")
    tie = d72["isobaric_placement_tie"]
    check(d72["n_ms2_peaks"] == 217 and tie["by_15ppm_matches_7217"] == {"I18_Mox": 17, "L20_Mox": 17, "E15_X": 15} and tie["discriminating_hits_7217"] == 0 and d72["isotope_ladder_15_rows_charge_counts"] == {"z2": 9, "z3": 5, "z4": 1}, "Dutch 7217")
    close(float(d72["neutral_mass_2x_Mox_Da"]), 2766.345584, 1e-5, "7217_mox_mass")
    close(float(d72["neutral_mass_E15_X_Da"]), 2768.361234, 1e-5, "7217_e15x_mass")
    for k in ("y14", "y11"):
        close(float(tie["shared_theo_z1"][k]), fi18_1[k], 1e-4, f"7217_shared_{k}")
    for lbl, fm_ in (("I18_Mox", fi18_1), ("L20_Mox", fl20_1)):
        for k in ("y8", "y7", "b18", "b19"):
            close(float(tie["discriminating_theo_z1"][lbl][k]), fm_[k], 1e-4, f"7217_{lbl}_{k}")

    # Terminal y1 scan 8360 + explicit missed-1% check
    y1_hca, y1_hcl = HCA_RESIDUE_MASS + MASS_H2O + MASS_PROTON, AA_MASS["E"] + DELTA_H35CL + MASS_H2O + MASS_PROTON
    y1_aud = p["terminal_x_y1_64bit_audit"]
    y1_obs = float(y1_aud["obs_y1_mz"])
    other_ppms = [float(x["ppm"]) for x in y1_aud["all_matched_by_8360"] if x["ion"] != "y1+1"]
    check(len(other_ppms) == 10, "10 cal ions")
    mo = statistics.median(other_ppms)
    close((y1_obs - y1_hca) / y1_hca * 1e6 - mo, 1.3471, 0.02, "y1_hca")
    close((y1_obs - y1_hcl) / y1_hcl * 1e6 - mo, -51.3158, 0.05, "y1_hcl")
    fp8 = y1_aud["cterm_search_full_precision"]
    check(fp8["comet_expect"] == 0.001 and fp8["xcorr"] == 1.615 and fp8["global_1pct_expect"] == 0.000439 and fp8["comet_expect"] > fp8["global_1pct_expect"] and fp8.get("missed_global_1pct_cutoff") is True, "8360 missed 1pct")

    # Precursor calibration & neutral-loss audit (full AND excluding terminal scan 8360)
    nl = load_tsv(root, "inputs/palsa_neutral_loss_audit.tsv")
    check(len(nl) == 82, "82 NL rows")
    unmod = [r for r in nl if r["group"] == "unmod_0s_ppm_cal" and abs(float(r["prec_ppm"])) < 20.0]
    xcal = [r for r in nl if r["group"] in ("x_primary_1pct", "x_cterm_y1") and abs(float(r["prec_ppm"])) < 20.0]
    check(len(unmod) == 24 and len({r["plain_peptide"] for r in unmod}) == 20 and len(xcal) == 27, "prec cal counts")
    um = statistics.median([float(r["prec_ppm"]) for r in unmod])
    p_hca, p_hcl = statistics.median([float(r["prec_ppm"]) for r in xcal]) - um, statistics.median([float(r["prec_ppm_vs_EHCl"]) for r in xcal]) - um
    close(p_hca, -0.5030, 0.02, "pooled_hca")
    close(p_hcl, -8.5231, 0.02, "pooled_hcl")
    bf: dict[str, list[float]] = defaultdict(list)
    for r in unmod:
        bf[r["fraction"]].append(float(r["prec_ppm"]))
    fm = {k: statistics.median(v) for k, v in bf.items()}
    f_hca = statistics.median([float(r["prec_ppm"]) - fm.get(r["fraction"], um) for r in xcal])
    f_hcl = statistics.median([float(r["prec_ppm_vs_EHCl"]) - fm.get(r["fraction"], um) for r in xcal])
    close(f_hca, -0.2712, 0.02, "frac_hca")
    close(f_hcl, -8.9659, 0.02, "frac_hcl")
    pcj = p["precursor_exact_mass_calibration"]
    check(pcj["unmod_0S_n"] == 24 and pcj["unmod_0S_unique_seqs"] == 20 and pcj["X_n"] == 27, "stored prec counts")
    close(float(pcj["unmod_0S_median_ppm"]), um, 1e-3, "stored unmod_med")
    close(float(pcj["X_cal_median_ppm_vs_Hca"]), p_hca, 1e-3, "stored X_cal_Hca")
    close(float(pcj["X_cal_median_ppm_vs_EHCl"]), p_hcl, 1e-3, "stored X_cal_EHCl")
    close(float(pcj["fraction_specific_median_ppm_vs_Hca"]), f_hca, 1e-3, "stored frac_Hca")
    close(float(pcj["fraction_specific_median_ppm_vs_EHCl"]), f_hcl, 1e-3, "stored frac_EHCl")

    for inc_so3, exc8360, exp_c, exp_ps, exp_pp in (
        (False, False, (0, 12, 13, 5, 0, 10, 4, 5), 8.7024e-5, 0.003663),
        (True, False, (1, 11, 13, 5, 1, 10, 4, 5), 7.9644e-4, 0.016983),
        (False, True, (0, 11, 13, 5, 0, 9, 4, 5), 1.2851e-4, 0.004995),
        (True, True, (1, 10, 13, 5, 1, 9, 4, 5), 1.6992e-3, 0.022977),
    ):
        xh = xn = ch = cn = 0
        xa, xp, ca_, cp, c_prots = set(), set(), set(), set(), set()
        for r in nl:
            if float(r["comet_expect"]) > 1e-3 or int(r["n_sulf_by"]) <= 0:
                continue
            if exc8360 and r["group"] == "x_cterm_y1" and r["scan"] == "8360":
                continue
            hit = (int(r["n_frag_H2SO3"]) > 0) or (inc_so3 and int(r["n_frag_SO3"]) > 0)
            if r["group"] in ("x_primary_1pct", "x_cterm_y1"):
                xa.add(r["plain_peptide"])
                if hit:
                    xh += 1; xp.add(r["plain_peptide"])
                else:
                    xn += 1
            elif r["group"] == "cysteate_pos_ctrl":
                c_prots.add(r["protein"]); ca_.add(r["plain_peptide"])
                if hit:
                    ch += 1; cp.add(r["plain_peptide"])
                else:
                    cn += 1
        check((xh, xn, ch, cn, len(xp), len(xa), len(cp), len(ca_)) == exp_c and c_prots == {"CONTAM_0095"}, f"NL inc={inc_so3} exc8360={exc8360}")
        ps_obs, pp_obs = fisher_exact(ch, cn, xh, xn)[2], fisher_exact(len(cp), len(ca_) - len(cp), len(xp), len(xa) - len(xp))[2]
        close(ps_obs, exp_ps, 1e-5, f"NL scan p {inc_so3}/{exc8360}")
        close(pp_obs, exp_pp, 1e-5, f"NL pep p {inc_so3}/{exc8360}")
        if inc_so3 and not exc8360:
            cb = t78["conservative_both_channels_H2SO3_or_SO3"]
            check(cb["x_scans"] == f"{xh}/{xh+xn}" and cb["cysteate_scans"] == f"{ch}/{ch+cn}" and cb["x_peptides"] == f"{len(xp)}/{len(xa)}" and cb["cysteate_peptides"] == f"{len(cp)}/{len(ca_)}" and cb["eligible_cysteate_control_proteins"] == {"CONTAM_0095": 18}, "7829 stored NL")
            close(float(cb["fisher_p_scans"]), ps_obs, 1e-5, "7829 stored ps")
            close(float(cb["fisher_p_peptides"]), pp_obs, 1e-5, "7829 stored pp")
        if exc8360:
            ek = "H2SO3_or_SO3" if inc_so3 else "H2SO3_only"
            cb_e = t78["excluding_terminal_8360_neutral_loss"][ek]
            check(cb_e["x_scans"] == f"{xh}/{xh+xn}" and cb_e["x_peptides"] == f"{len(xp)}/{len(xa)}", f"stored excl8360 {ek}")
            close(float(cb_e["fisher_p_scans"]), ps_obs, 1e-5, f"stored excl8360 ps {ek}")

    # 105-envelope 34S MS1 complete 9-row exploratory table, 12 vs 18 mass defect, 54/105 apex >=250k, 11 omitted primary scans
    raw_env = load_tsv(root, "inputs/palsa_34s_ms1_envelopes.tsv")
    check(len(raw_env) == 106, "106 envelope rows")
    env = [r for r in raw_env if int(r["n_scans_peak"]) > 0]
    check(len(env) == 105, "105 MS1-detected envelopes")
    check(sum(1 for r in env if float(r["apex_ap0"]) >= 250000.0) == 54, "54/105 apex >= 250k across all categories")
    r19660 = [r for r in env if r["scan"] == "19660"]
    check(len(r19660) == 1 and int(r19660[0]["n_scans_peak"]) == 110 and int(r19660[0]["n_scans_core"]) == 1, "19660 110/1")

    def svals(rs: list[dict[str, str]]) -> list[float]:
        return [float(r["s_eq_added_s3_core"]) for r in rs]

    x_cats = {"x_1x", "x_2x", "x_2x_cterm_y1", "x_4x"}
    env_key = lambda r: f"{r['fraction'][-2:]}:{r['scan']}"
    x_raw_keys = {env_key(r) for r in raw_env if r["category"] in x_cats}
    prim_keys_37 = {f"{f}:{s}" for f, s in prim_scans}
    omitted_11 = sorted(prim_keys_37 - x_raw_keys)
    check(
        omitted_11
        == ["01:15385", "03:16167", "03:16487", "04:16730", "05:11695", "06:14076", "08:6430", "09:13200", "09:7320", "10:7867", "11:7891"],
        f"11 omitted primary scan IDs mismatch: {omitted_11}",
    )
    check([env_key(r) for r in raw_env if r["category"] in x_cats and int(r["n_scans_peak"]) == 0] == ["05:9950"], "undetected X scan 05:9950")
    all_x, all_0s = [r for r in env if r["category"] in x_cats], [r for r in env if r["category"] == "ctrl_unmod_0s"]
    all_x_prim = [r for r in all_x if env_key(r) != "05:8360"]
    post_x, post_0s = [r for r in all_x if r["passes_both_core"] == "True"], [r for r in all_0s if r["passes_both_core"] == "True"]
    post_x_prim = [r for r in post_x if env_key(r) != "05:8360"]
    m2_x, m2_0s = [r for r in all_x if float(r["frac_m2_pos_core"]) >= 0.85], [r for r in all_0s if float(r["frac_m2_pos_core"]) >= 0.85]
    nf_x, nf_0s = [r for r in post_x if float(r["frac_m2_pos_core"]) >= 0.85], [r for r in post_0s if float(r["frac_m2_pos_core"]) >= 0.85]
    ap200_x, ap200_0s = [r for r in all_x if float(r["apex_ap0"]) >= 200000.0], [r for r in all_0s if float(r["apex_ap0"]) >= 200000.0]
    ap250_x, ap250_0s = [r for r in all_x if float(r["apex_ap0"]) >= 250000.0], [r for r in all_0s if float(r["apex_ap0"]) >= 250000.0]

    check(len(all_x) == 26 and len(all_x_prim) == 25 and len(all_0s) == 21, "detected X 26/25 vs 21")
    check(len(post_x) == 13 and len(post_x_prim) == 12 and len(post_0s) == 18, "25+M1 X 13/12 vs 18")
    check(len(m2_x) == 10 and len(m2_0s) == 17, "M+2-only 10/17")
    close(statistics.median(svals(m2_0s)), -0.0258, 0.001, "m2_0s_med")
    check(len(ap200_x) == 11 and len(ap200_0s) == 19, "ap200k 11/19")
    close(statistics.median(svals(ap200_x)), 0.4183, 0.002, "ap200k_med")
    close(float(mann_whitney_u_both(svals(ap200_x), svals(ap200_0s))[1]), 0.30703, 0.001, "ap200k_p")
    check(len(ap250_x) == 7 and len(ap250_0s) == 19, "ap250k 7/19")
    p_ap250 = float(mann_whitney_u_both(svals(ap250_x), svals(ap250_0s))[1])
    close(p_ap250, 0.00055, 1e-4, "ap250k_p")

    dm2_x = [float(r["dM2_shift_vs_0S_mDa"]) for r in post_x if r["dM2_shift_vs_0S_mDa"] != "nan"]
    dm2_x_prim = [float(r["dM2_shift_vs_0S_mDa"]) for r in post_x_prim if r["dM2_shift_vs_0S_mDa"] != "nan"]
    dm2_0 = [float(r["dM2_shift_vs_0S_mDa"]) for r in post_0s if r["dM2_shift_vs_0S_mDa"] != "nan"]
    u_dm, p_dm, _ = mann_whitney_u_both(dm2_x, dm2_0)
    u_dm12, p_dm12, _ = mann_whitney_u_both(dm2_x_prim, dm2_0)
    close(statistics.median(dm2_x), -1.6735, 0.002, "13X_dM2")
    close(statistics.median(dm2_x_prim), -1.51025, 0.002, "12X_prim_dM2")
    close(statistics.median(dm2_0), 0.14605, 0.002, "18_0S_dM2")
    close(u_dm, 40.0, 0.1, "13X_dM2_U")
    close(u_dm12, 40.0, 0.1, "12X_prim_dM2_U")
    close(float(p_dm), 0.0014474, 1e-4, "13X_dM2_p")
    close(float(p_dm12), 0.0031464, 1e-4, "12X_prim_dM2_p")

    nf_xv, nf_0v = svals(nf_x), svals(nf_0s)
    check(len(nf_x) == 7 and len(nf_0s) == 17, "composite 7/17")
    close(statistics.median(nf_xv), 1.0199, 0.002, "comp_med")
    close(statistics.median([float(r["s_eq_added_s3_core"]) / int(r["n_x"]) for r in nf_x]), 0.9271, 0.002, "per_x_med")
    u_c, p_c, _ = mann_whitney_u_both(nf_xv, nf_0v)
    close(u_c, 108.0, 0.1, "comp_U")
    close(float(p_c), 0.001046, 1e-4, "comp_p")

    # 4-row composite-isotope subset table against the same 17 M+2-only controls
    prim_rec = {(r["frac_no"], int(r["scan"]), int(r["charge"]), r["plain_peptide"]): r for r in p["p3d02_unblinded_x_psms"]}
    sub_excl8360 = [r for r in nf_x if not (r["fraction"].endswith("_05") and r["scan"] == "8360")]
    sub_prim_loc, sub_mixed = [], []
    for r in nf_x:
        s = prim_rec.get((r["fraction"][-2:], int(r["scan"]), int(r["charge"]), r["plain_peptide"]))
        if s and int(s["is_localized"]) == 1:
            sub_prim_loc.append(r)
            if set((s["x_codons"] + "," + s["unmod_e_codons_in_pep"]).strip(",").split(",")) == {"GAA", "GAG"}:
                sub_mixed.append(r)
    check(sum(1 for r in sub_prim_loc if r["protein"] == "PPROT_1279992") == 3, "3 of 4 localized from 1 protein")
    sub_rows_calc = [
        ("as_reported", nf_x, 7, 1.019867, 0.001045928),
        ("exclude_8360", sub_excl8360, 6, 0.973461, 0.003348292),
        ("primary_and_localized", sub_prim_loc, 4, 0.731793, 0.04043442),
        ("primary_localized_and_mixed_codon", sub_mixed, 2, 0.140244, 0.4912281),
    ]
    ms1_s = p["ms1_34s_tier_and_crosswalk_summary"]
    stored_4row = {r["subset"]: r for r in ms1_s["composite_4_row_subset_sensitivity"]}
    sub_4row_calc: dict[str, tuple[int, float, float]] = {}
    for sname, srs, exp_n, exp_med, exp_p in sub_rows_calc:
        sv = svals(srs)
        check(len(sv) == exp_n, f"34S 4-row n {sname}")
        p_s = float(mann_whitney_u_both(sv, nf_0v)[1])
        med_s = statistics.median(sv)
        close(med_s, exp_med, 0.0005, f"34S 4-row med {sname}")
        close(p_s, exp_p, min(1e-4, max(exp_p * 0.02, 1e-5)), f"34S 4-row p {sname}")
        sub_4row_calc[sname] = (exp_n, med_s, p_s)
        st_r = stored_4row[sname]
        check(st_r["n_x"] == exp_n and st_r["n_0s"] == 17, f"stored 4-row n {sname}")
        close(float(st_r["med_x"]), med_s, 0.0005, f"stored 4-row med {sname}")
        close(float(st_r["exact_p"]), p_s, min(1e-4, max(p_s * 0.02, 1e-5)), f"stored 4-row p {sname}")

    def pmeds(rs: list[dict[str, str]]) -> list[float]:
        g: dict[str, list[float]] = defaultdict(list)
        for r in rs:
            g[r["protein"]].append(float(r["s_eq_added_s3_core"]))
        return [statistics.median(v) for v in g.values()]

    px_m, p0_m = pmeds(nf_x), pmeds(nf_0s)
    check(len(px_m) == 4 and len(p0_m) == 14, "pmed 4/14")
    pmed_x, pmed_0 = statistics.median(px_m), statistics.median(p0_m)
    p_pm = float(mann_whitney_u_both(px_m, p0_m)[1])
    close(pmed_x, 1.0030, 0.002, "pmed_X")
    close(p_pm, 0.03464, 1e-4, "pmed_p")

    lopo_drop_p, lopo_drop_med, lopo_drop_dm2 = 0.0, 0.0, 0.0
    for dp in sorted({r["protein"] for r in nf_x}):
        sub = [float(r["s_eq_added_s3_core"]) for r in nf_x if r["protein"] != dp]
        pl = float(mann_whitney_u_both(sub, nf_0v)[1])
        check(statistics.median(sub) >= 0.95, f"LOPO med {dp}")
        if len(sub) >= 6:
            check(pl < 0.01, f"LOPO p {dp}")
        else:
            close(pl, 0.09298, 0.002, "LOPO 1279992 p")
            lopo_drop_p, lopo_drop_med = pl, statistics.median(sub)
            lopo_drop_dm2 = statistics.median([float(r["dM2_shift_vs_0S_mDa"]) for r in nf_x if r["protein"] != dp])

    tier_calc = {
        "all_detected": (len(all_x), len(all_0s), statistics.median(svals(all_x)), statistics.median(svals(all_0s)), float(mann_whitney_u_both(svals(all_x), svals(all_0s))[1])),
        "25scans_and_7pct_m1": (len(post_x), len(post_0s), statistics.median(svals(post_x)), statistics.median(svals(post_0s)), float(mann_whitney_u_both(svals(post_x), svals(post_0s))[1])),
        "25scans_and_7pct_m1_dM2_mDa": (len(dm2_x), len(dm2_0), statistics.median(dm2_x), statistics.median(dm2_0), float(p_dm)),
        "m2_core_ge_85pct_only": (len(m2_x), len(m2_0s), statistics.median(svals(m2_x)), statistics.median(svals(m2_0s)), float(mann_whitney_u_both(svals(m2_x), svals(m2_0s))[1])),
        "composite_25_7_and_m2_85": (len(nf_x), len(nf_0s), statistics.median(nf_xv), statistics.median(nf_0v), float(p_c)),
        "apex_ge_200k_only": (len(ap200_x), len(ap200_0s), statistics.median(svals(ap200_x)), statistics.median(svals(ap200_0s)), float(mann_whitney_u_both(svals(ap200_x), svals(ap200_0s))[1])),
        "apex_ge_250k_only": (len(ap250_x), len(ap250_0s), statistics.median(svals(ap250_x)), statistics.median(svals(ap250_0s)), p_ap250),
        "composite_protein_medians": (len(px_m), len(p0_m), pmed_x, pmed_0, p_pm),
        "composite_drop_PPROT_1279992": (3, len(nf_0s), lopo_drop_med, statistics.median(nf_0v), lopo_drop_p),
    }
    by_t = {r["tier"]: r for r in ms1_s["tiers_vs_0s"]}
    check(len(by_t) == 9 and ms1_s["composite_7_status_breakdown"] == {"localized": 4, "unlocalized": 2, "separate_cterm": 1} and len(ms1_s["composite_7_rows"]) == 7, "ms1 summary shape")
    per_x_m = statistics.median([float(r["s_eq_added_s3_core"]) / int(r["n_x"]) for r in nf_x])
    close(float(ms1_s["per_x_divided_median_composite7"]), per_x_m, 1e-3, "stored per_x_med")
    for tn, (nx_, n0_, mx_, m0_, ep_) in tier_calc.items():
        tr = by_t[tn]
        check(tr["n_x"] == nx_ and tr["n_0s"] == n0_, f"stored tier n {tn}")
        close(float(tr["med_x"]), mx_, 0.002, f"stored tier mx {tn}")
        close(float(tr["med_0s"]), m0_, 0.002, f"stored tier m0 {tn}")
        close(float(tr["exact_p"]), ep_, min(1e-4, max(ep_ * 0.02, 1e-5)), f"stored tier p {tn}")
    iso_9row_calc = {}
    for rn, rx, ry in (
        ("all_detected_incl_8360", all_x, all_0s),
        ("all_detected_primary_only", all_x_prim, all_0s),
        ("peak_scans_and_m1_incl_8360", post_x, post_0s),
        ("peak_scans_and_m1_primary_only", post_x_prim, post_0s),
        ("apex_ge_250k_alone", ap250_x, ap250_0s),
        ("composite_high_signal_incl_8360", nf_x, nf_0s),
        ("composite_high_signal_excl_8360", sub_excl8360, nf_0s),
        ("composite_primary_and_localized", sub_prim_loc, nf_0s),
        ("composite_primary_localized_and_mixed", sub_mixed, nf_0s),
    ):
        xv_, yv_ = svals(rx), svals(ry)
        u_, p_, _ = mann_whitney_u_both(xv_, yv_)
        iso_9row_calc[rn] = (len(xv_), len(yv_), statistics.median(xv_), statistics.median(yv_), u_, float(p_))
    for rn, (enx, en0, emx, em0, ep) in (
        ("all_detected_incl_8360", (26, 21, -0.94957, -0.19507, 0.12156)),
        ("all_detected_primary_only", (25, 21, -1.13360, -0.19507, 0.06686)),
        ("peak_scans_and_m1_incl_8360", (13, 18, 0.06261, -0.09892, 0.67866)),
        ("peak_scans_and_m1_primary_only", (12, 18, -0.03761, -0.09892, 0.95018)),
        ("apex_ge_250k_alone", (7, 19, 1.01987, -0.17208, 0.000550)),
        ("composite_high_signal_incl_8360", (7, 17, 1.01987, -0.02576, 0.001046)),
        ("composite_high_signal_excl_8360", (6, 17, 0.97346, -0.02576, 0.003348)),
        ("composite_primary_and_localized", (4, 17, 0.73179, -0.02576, 0.04043)),
        ("composite_primary_localized_and_mixed", (2, 17, 0.14024, -0.02576, 0.49123)),
    ):
        onx, on0, omx, om0, _ou, op = iso_9row_calc[rn]
        check((onx, on0) == (enx, en0), f"9-row n {rn}")
        close(omx, emx, 0.0005, f"9-row med_x {rn}")
        close(om0, em0, 0.0005, f"9-row med_0s {rn}")
        close(op, ep, min(1e-4, max(ep * 0.02, 1e-5)), f"9-row p {rn}")

    return {
        "palsa_search_db_entries": 6647,
        "ms1_calc": tier_calc,
        "per_x_med": per_x_m,
        "lopo_drop_dm2": lopo_drop_dm2,
        "sub_4row": sub_4row_calc,
        "iso_9row": iso_9row_calc,
        "dm2_12_18": (12, 18, statistics.median(dm2_x_prim), statistics.median(dm2_0), u_dm12, float(p_dm12)),
        "omitted_11": omitted_11,
    }


def verify_domain_e_gtdb90(root: Path) -> dict[str, object]:
    rows = load_tsv(root, "inputs/gtdb_r232_90genome_codon_trna.tsv")
    check(len(rows) == 90, f"expected 90 GTDB genomes, got {len(rows)}")
    car = [r for r in rows if r["cassette_group"] == "syntenic_carrier"]
    ctrl = [r for r in rows if r["cassette_group"] == "gc3_matched_non_carrier"]
    ultra = [r for r in rows if r["cassette_group"] == "ultra_high_gc3_non_carrier"]
    inc = [r for r in rows if r["cassette_group"] == "long_trna_incomplete_cassette"]
    low = [r for r in rows if r["cassette_group"] == "low_gc3_non_carrier"]
    check((len(car), len(ctrl), len(ultra), len(inc), len(low)) == (28, 44, 16, 1, 1), "GTDB 5-stratum counts mismatch")
    check(all(int(r["cassette_pair"]) == 1 for r in car) and all(int(r["cassette_pair"]) == 0 for r in ctrl + ultra + inc + low), "carrier cassette_pair == 1 rule mismatch")
    non61 = ctrl + ultra + low
    check(sum(1 for r in non61 if int(r["long_glu_uuc"]) >= 1) == 0 and sum(1 for r in non61 if int(r["canon_glu_uuc"]) >= 1) == 56, "non-carrier tRNA mismatch")
    check(sum(int(r["long_glu_uuc"]) for r in car) == 28 and sum(int(r["canon_glu_uuc"]) for r in car) == 2 and sum(int(r["canon_glu_cuc"]) for r in car) == 0 and sum(int(r["canon_lys_uuu"]) for r in car) == 28, "carrier tRNA counts mismatch")

    c_gaa, c_gag = sum(int(r["cat_GAA_dedup"]) for r in car), sum(int(r["cat_GAG_dedup"]) for r in car)
    n_gaa, n_gag = sum(int(r["cat_GAA_dedup"]) for r in ctrl), sum(int(r["cat_GAG_dedup"]) for r in ctrl)
    check((c_gaa, c_gaa + c_gag, n_gaa, n_gaa + n_gag) == (8, 728, 74, 1125), "GTDB cat_GAA counts mismatch")
    check(sum(int(r["cat_GAA_dedup"]) for r in car if r["genus"] == "VAYN01" and r["tktA_Glu411"] == "E:GAA") == 8, "VAYN01 tktA Glu411 8-hit check failed")
    close(fisher_exact(n_gaa, n_gag, c_gaa, c_gag)[2], 2.01417e-9, 1e-10, "GTDB_cat_GAA_p")

    c_aaa, c_aag = sum(int(r["cat_AAA"]) for r in car), sum(int(r["cat_AAG"]) for r in car)
    n_aaa, n_aag = sum(int(r["cat_AAA"]) for r in ctrl), sum(int(r["cat_AAG"]) for r in ctrl)
    i_aaa, i_aag = sum(int(r["inv_AAA"]) for r in car), sum(int(r["inv_AAG"]) for r in car)
    check((c_aaa, c_aaa + c_aag, n_aaa, n_aaa + n_aag) == (0, 320, 12, 491), "GTDB cat_AAA counts mismatch")
    check((i_aaa, i_aaa + i_aag) == (420, 5215), "GTDB within-carrier inv_AAA counts mismatch")
    close(fisher_exact(n_aaa, n_aag, c_aaa, c_aag)[2], 0.004629, 1e-5, "GTDB_cat_AAA_between_p")
    close(fisher_exact(c_aaa, c_aag, i_aaa, i_aag)[2], 9.165901e-12, 1e-13, "GTDB_cat_AAA_within_carrier_p")

    pooled_wp: dict[str, float] = {}
    for pk, grp, k1, k2, exp_pct in (
        ("GAA_carrier", car, "wp_GAA", "wp_GAG", 19.47091),
        ("GAA_control", ctrl, "wp_GAA", "wp_GAG", 10.59552),
        ("AAA_carrier", car, "wp_AAA", "wp_AAG", 19.76171),
        ("AAA_control", ctrl, "wp_AAA", "wp_AAG", 5.79305),
    ):
        sa, sg = sum(int(r[k1]) for r in grp), sum(int(r[k2]) for r in grp)
        pct = 100.0 * sa / (sa + sg)
        close(pct, exp_pct, 0.001, f"GTDB pooled {pk}")
        pooled_wp[pk] = pct

    ctrl_no67 = [r for r in ctrl if r["genus"] != "67-14"]
    ng_a, ng_g = sum(int(r["cat_GAA_dedup"]) for r in ctrl_no67), sum(int(r["cat_GAG_dedup"]) for r in ctrl_no67)
    na_a, na_g = sum(int(r["cat_AAA"]) for r in ctrl_no67), sum(int(r["cat_AAG"]) for r in ctrl_no67)
    check((ng_a, ng_a + ng_g, na_a, na_a + na_g) == (48, 1046, 6, 457), "GTDB drop 67-14 counts mismatch")
    close(fisher_exact(ng_a, ng_g, c_gaa, c_gag)[2], 2.14358e-5, 1e-7, "GTDB drop 67-14 GAA p")
    close(fisher_exact(na_a, na_g, c_aaa, c_aag)[2], 0.045584, 1e-4, "GTDB drop 67-14 AAA p")

    wp_mwu: dict[str, tuple[float, float, float, float, float]] = {}
    for sk, lbl, k1, k2, exp_u, exp_exact, exp_norm in (
        ("Glu_GAA_vs_GAG", "GAA", "wp_GAA", "wp_GAG", 1131.0, 4.112717e-11, 2.797709e-9),
        ("Lys_AAA_vs_AAG", "AAA", "wp_AAA", "wp_AAG", 1203.0, 6.094738e-16, 1.246406e-11),
        ("Gln_CAA_vs_CAG", "CAA", "wp_CAA", "wp_CAG", 836.0, 0.010586, 0.011230),
        ("Arg_AGA_vs_AGG", "AGA", "wp_AGA", "wp_AGG", 829.0, 0.013430, 0.014104),
        ("Leu_UUA_vs_UUG", "TTA", "wp_TTA", "wp_TTG", 803.0, 0.030578, 0.031218),
    ):
        cv = [int(r[k1]) / (int(r[k1]) + int(r[k2])) for r in car]
        nv = [int(r[k1]) / (int(r[k1]) + int(r[k2])) for r in ctrl]
        u, pe, pn = mann_whitney_u_both(cv, nv)
        close(u, exp_u, 0.1, f"GTDB MWU U {lbl}")
        check(pe is not None, f"GTDB MWU {lbl} unexpected ties")
        close(float(pe), exp_exact, max(exp_exact * 1e-3, 1e-17), f"GTDB exact MWU p {lbl}")
        close(pn, exp_norm, max(exp_norm * 1e-3, 1e-13), f"GTDB normal_cc MWU p {lbl}")
        wp_mwu[sk] = (statistics.median(cv) * 100.0, statistics.median(nv) * 100.0, u, float(pe), pn)
    return {"syntenic_carriers": 28, "gc3_matched_non_carriers": 44, "ultra_high": 16, "wp_mwu": wp_mwu, "pooled_wp": pooled_wp}


def verify_domain_f_citations_summary_and_baseline(
    root: Path,
    res_a: dict[str, object],
    res_b: dict[str, object],
    res_c: dict[str, object],
    res_d: dict[str, object],
    res_e: dict[str, object],
) -> None:
    cits = load_json(root, "results/citations_verified.json")
    check(cits.get("total_citations") == 33 and cits.get("all_http_200") is True, "expected 33 live HTTP 200 citations")
    entries = cits.get("citations", [])
    check(len(entries) == 33, "expected 33 citation entries")
    seen: set[str] = set()
    for e in entries:
        k = e.get("key")
        check(isinstance(k, str) and len(k.strip()) >= 3 and k not in seen, f"invalid/dup key {k!r}")
        seen.add(k)
        check(isinstance(e.get("display_title"), str) and len(e["display_title"].strip()) >= 8, f"empty title on {k}")
        check(isinstance(e.get("year"), int) and 1990 <= e["year"] <= 2030 and e.get("http_status") == 200 and str(e.get("url", "")).startswith("https://"), f"citation field failed on {k}")
    for rk in ("hubbs_2026_scorecard46", "pride_archive_discussion_16", "pride_pxd009096_api", "pride_pxd011738_api"):
        check(rk in seen, f"missing citation {rk}")

    lin_text = (root / "inputs" / "cross_study_lineage.tsv").read_text(encoding="utf-8")
    check("1-2%" not in lin_text, "removed eyeballed Supp Fig 9c 1-2% reading reappeared")
    check("v2/projects/PXD009096" in lin_text and "v2/projects/PXD011738" in lin_text, "PRIDE API accession receipt missing in lineage")
    lin_rows = list(csv.DictReader(lin_text.splitlines(), delimiter="\t"))
    check(len(lin_rows) == 22 and sum(1 for r in lin_rows if r["table_section"] == "claim_lineage") == 14 and sum(1 for r in lin_rows if r["table_section"] == "study_provenance") == 8, "lineage counts")
    for r in lin_rows:
        for col in ("accession_or_source", "headline_claim_or_count", "reconciled_audit_note"):
            check(isinstance(r.get(col), str) and len(r[col].strip()) >= 3, f"empty {col} in lineage {r.get('entry_id')}")
    eids = {r["entry_id"] for r in lin_rows}
    for anc in ("paper_fig5a_rpoa_spectrum", "cat_ev3_palsa_34s_isotopes", "cat_ev4_vs_paper_gtdb_r232", "Dutch_Farm_Initial", "Swedish_Palsa_Stordalen", "California_Blodgett_Forest"):
        check(anc in eids, f"missing lineage anchor {anc}")

    summ = load_json(root, "results/conjecture_4_summary.json")
    s_dump = json.dumps(summ)
    s_low = s_dump.lower()
    check("13 clean" not in s_low and "3.1 da" not in s_low and "fails empirical null" not in s_low and "excluding atg" not in s_low, "stale/overclaim wording in summary")
    check(summ["conjecture_number"] == 4 and summ["revision"] == "rev5" and summ["candidate_verdict"] == "data_supports_with_bounds", "summary identity/verdict")
    check(summ.get("comet_version") == "2026.03 rev. 0 (fa08489)", "summary comet_version")
    check(("Inf" + "inite") not in s_dump and ("2 to " + "3 mDa") not in s_dump, "summary banned display text")
    check("3.10+" in summ.get("python_requirement", ""), "summary python_requirement 3.10+")
    check(summ["verdict_scope"]["direct_ribosomal_gaa_decoding_as_homocysteate_and_exact_structural_isomer"] == "unresolved", "verdict_scope")
    t1 = summ["tier1_primary_findings"]
    f5 = t1["flagship_fig5a_reconstruction"]
    for mk, sk in (("p10_50mz_rounded_0p1", "rcrit_no_x4_mixture_p10_50mz"), ("literal_median_50mz", "rcrit_no_x4_mixture_literal_median_50mz")):
        for nk, ev in res_a["dual_rcrit"][mk].items():
            close(float(f5[sk][nk]), float(ev), 0.002, f"summary {sk} {nk}")
    e14 = res_a["exact_14281"]
    p10_m = f5["min_x4_pct_3x_p10_50mz"]
    med_m = f5["min_x4_pct_3x_literal_median_50mz"]
    close(float(p10_m["r_le_2"]), float(e14["p10_r2"]) * 100.0, 0.001, "summary p10 r_le_2 pct")
    close(float(p10_m["r_le_4"]), float(e14["p10_r4"]) * 100.0, 0.001, "summary p10 r_le_4 pct")
    close(float(med_m["r_le_2"]), float(e14["med_r2"]) * 100.0, 0.001, "summary literal_median r_le_2 pct")
    close(float(med_m["r_le_4"]), float(e14["med_r4"]) * 100.0, 0.001, "summary literal_median r_le_4 pct")
    check(float(med_m["r_le_4"]) == 0.0, "summary literal_median r_le_4 must be 0.0")
    check(
        p10_m.get("r_le_2_exact_fraction") == str(e14["p10_r2"])
        and p10_m.get("r_le_4_exact_fraction") == str(e14["p10_r4"])
        and p10_m.get("r_le_4_outward_1e4_grid_fraction") == str(e14["p10_r4_outward"])
        and med_m.get("r_le_2_exact_fraction") == str(e14["med_r2"])
        and med_m.get("r_le_4_exact_fraction") == str(e14["med_r4"])
        and all(
            tok in f5.get("both_floors_r_le_2_require_positive_x4", "")
            for tok in ("Both floors require a positive position-4 contribution", "43.0825%", "27.0944%", str(e14["p10_r2"]), str(e14["med_r2"]))
        ),
        "summary 14281 r<=2 and r<=4 exact fractions and text",
    )
    iv = f5["literal_median_3x_r4_exact_interval_x3"]
    check(
        iv.get("lower_y6_exact") == str(e14["med_lo4"])
        and iv.get("upper_b3_exact") == str(e14["med_up4"])
        and iv.get("outward_1e4_interval") == [str(e14["med_outward_lo4"]), str(e14["med_outward_up4"])],
        "summary 14281 literal_median_3x_r4_exact_interval_x3 exact strings",
    )
    close(float(iv["lower_y6_dec"]), float(e14["med_lo4"]), 1e-7, "summary 14281 lower_y6_dec")
    close(float(iv["upper_b3_dec"]), float(e14["med_up4"]), 1e-7, "summary 14281 upper_b3_dec")
    close(float(iv["outward_6339_y6_unrounded_slack"]), float(e14["med_outward_y6_slack"]), 1e-8, "summary 14281 outward_6339_y6_unrounded_slack")
    check(float(iv["outward_6339_y6_unrounded_slack"]) < 0.0, "summary 14281 outward_6339_y6_unrounded_slack must be negative")
    z0 = f5["literal_median_3x_r4_zero_x4_assignment"]
    bp = f5["literal_median_3x_r4_exact_boundary_point"]
    check(
        z0.get("x3") == "13/20"
        and z0.get("x4") == "0"
        and z0.get("x7") == "7/20"
        and Fraction(z0["x3"]) + Fraction(z0["x4"]) + Fraction(z0["x7"]) == 1
        and z0.get("y6_slack_exact") == str(e14["med_interior_y6_slack"])
        and z0.get("informative_bounds") == 7
        and z0.get("vacuous_bounds") == 1
        and bp.get("x3") == str(e14["med_lo4"])
        and bp.get("x4") == "0"
        and bp.get("x7") == str(e14["med_boundary_x7"])
        and Fraction(bp["x3"]) + Fraction(bp["x4"]) + Fraction(bp["x7"]) == 1
        and bp.get("y6_slack_exact") == "0",
        "summary 14281 interior and exact boundary points",
    )
    close(float(z0["y6_slack_dec"]), float(e14["med_interior_y6_slack"]), 1e-7, "summary 14281 interior y6_slack_dec")
    close(float(bp["b3_slack_dec"]), float(e14["med_boundary_b3_slack"]), 1e-7, "summary 14281 boundary b3_slack_dec")
    dna = t1["dna_read_phasing"]
    dr, pc = dna["dutch_rpoa_counts"], dna["palsa_counts"]
    check((dr["raw_hits"], dr["read_pairs"], dr["unique_molecules"], dr["q20_spots_best_mate"], dr["q30_spots_best_mate"], dr["atg_hits"]) == (52, 50, 49, 46, 39, 0), "summary Dutch DNA")
    check((pc["raw_hits"], pc["read_pairs"], pc["per_locus_ordered_pref30_sum"], pc["global_ordered_pref30_unique"], pc["global_canonical_pref30_unique"], pc["exact_assembly_nt_matches"], pc["hits_q20_ecod"], pc["hits_q20_span"], pc["atg_hits"]) == (243, 235, 216, 214, 212, 213, 227, 203, 0), "summary Palsa DNA incl 203 span")
    check("GAC" in pc.get("rpoa_codon_window_note", "") and "NOT globally distinct" in pc.get("read_pairs_scope_note", ""), "summary Palsa DNA notes")

    ds = t1["dutch_pxd011738_codon_blind_search"]
    ps = t1["palsa_pxd009096_blind_and_chemistry"]
    check(ds["search_db_entries"] == res_c["dutch_search_db_entries"], "summary Dutch DB")
    check(ps["search_db_entries"] == res_d["palsa_search_db_entries"], "summary Palsa DB")
    check("Creative Commons Public Domain (CC0)" in ds.get("pride_license", "") and "PXD011738" in ds.get("pride_license", ""), "summary Dutch PRIDE license")
    check("EBI terms of use" in ps.get("pride_license", "") and "PXD009096" in ps.get("pride_license", "") and "CC0" not in ps.get("pride_license", ""), "summary Palsa PRIDE license")
    check("-C -2H +3O" in ds.get("unimod_1384_net_formula_from_Met", "") and "+33.969094" in ds.get("unimod_1384_net_formula_from_Met", ""), "summary Unimod 1384")
    gt_tr = ds.get("gaa_restriction_transitions", {})
    check(all(tok in gt_tr.get("strict_1e3", "") for tok in ("7 GAA", "10 GAG", "= 17", "11 GAA-X", "3 reverted", "3 lost")), "summary Dutch trans strict 1e3")
    check(all(tok in gt_tr.get("isowin_1e3", "") for tok in ("14 GAA", "12 GAG", "1 mixed = 27", "18 GAA-X", "8 reverted", "1 lost = 27")), "summary Dutch trans isowin 1e3")
    check(all(tok in gt_tr.get("isowin_1pct_global", "") for tok in ("115 GAA", "206 GAG", "19 mixed", "1 unknown = 341", "168 GAA-X", "140 reverted", "33 lost = 341")), "summary Dutch trans isowin 1pct")
    s_sep = ps.get("p3d02_17shift_empirical_null", {}).get("search_separation", "")
    check(all(tok in s_sep for tok in ("35", "21", "0.0419", "06:4154", "08:6430", "0 battery-only")), "summary two-search separation")
    s_8360 = ps.get("terminal_x_y1_64bit", "")
    check(all(tok in s_8360 for tok in ("0.001 > 0.000439", "outside primary 37", "missed", "conditional on proposed y1 assignment")), "summary 8360 missed 1pct")
    p_cc = ps["p3d02_rebuilt_scan_level_codon_contingency"]
    s_16 = p_cc["assignment_sensitivity_16_combinations"]
    check(all(tok in s_16.get("exclude_12352_worst", "") for tok in ("28/995", "3/1,165", "10.93")) and all(tok in s_16.get("retain_12352_worst", "") for tok in ("28/995", "4/1,166", "8.20")) and s_16.get("all_16_preserve_direction") is True, "summary 16-combo sensitivity")
    s_dp = p_cc["descriptive_protein_subsets"]
    check("17/17" in s_dp.get("dual_codon_5_of_10_xprots", "") and "0/18" in s_dp.get("dual_codon_5_of_10_xprots", ""), "summary dual 5/10")
    check("14/14" in s_dp.get("drop_top_2_xprots", "") and "0/13" in s_dp.get("drop_top_2_xprots", ""), "summary drop top 2")
    check("4/2 -> 2/1" in s_dp.get("omit_9094_unresolved_excluded", ""), "summary omit 9094 4/2->2/1")

    s14p = ps.get("scan_14917_probe_accounting", {})
    check(
        s14p.get("total_numerical_probes") == 40
        and s14p.get("intact_site_discriminating_targets") == 16
        and s14p.get("exploratory_loss_probes_total") == 24
        and s14p.get("chemically_applicable_loss_probes") == 20
        and s14p.get("inapplicable_so3_on_sulfur_free_fragments") == 4
        and s14p.get("hits_within_20ppm") == 0,
        "summary 14917 probe accounting",
    )
    sm34, mc = ps["ms1_34s_envelopes"], res_d["ms1_calc"]
    check(sm34["envelopes_detected"] == 105 and sm34.get("apex_ge_250k_all_categories") == 54 and sm34["m2_only_0s_n"] == mc["m2_core_ge_85pct_only"][1] and sm34["composite_7_status_counts"] == {"localized": 4, "unlocalized": 2, "separate_cterm": 1} and "2/7" in sm34.get("primary_localized_mixed_codon_scope", "") and len(sm34.get("composite_4_row_subset_table", [])) == 4, "summary 34S meta")
    nist_s = sm34.get("nist_34S_vs_2x13C_fine_structure_mDa", {})
    check(nist_s.get("abs_neutral_mDa_5dp") == "10.91384" and "10.91384 mDa" in str(nist_s.get("scope_note", "")), "summary NIST 10.91384 mDa")
    close(float(nist_s["signed_neutral_mDa"]), float(res_a["nist_34s_2c13_mda"]), 1e-5, "summary NIST signed_neutral_mDa")
    sel_s = sm34.get("primary_37_to_26_selection", {})
    check(
        sel_s.get("primary_psm_count") == 37
        and sel_s.get("selected_primary_rows") == 26
        and sel_s.get("targeted_non_primary_rows") == ["05:8360"]
        and sel_s.get("undetected_x_rows") == ["05:9950"]
        and sel_s.get("detected_primary_x_rows") == 25
        and sel_s.get("detected_all_x_rows") == 26
        and "expect <= 0.015" in str(sel_s.get("selection_rule", ""))
        and sel_s.get("omitted_primary_scan_ids") == res_d["omitted_11"],
        "summary primary_37_to_26_selection mismatch",
    )
    sm_9row = sm34.get("exploratory_9_row_isotope_table", [])
    check(len(sm_9row) == 9, "summary 9-row isotope table len")
    sm_9map = {r["subset"]: r for r in sm_9row}
    for r in sm_9row:
        if r.get("n_x") == 26 and r.get("n_0s") == 21:
            check("primary" not in json.dumps(r).lower(), "26/21 row must not be labeled primary")
    for sname, (enx, en0, emx, em0, _eu, ep) in res_d["iso_9row"].items():
        sr = sm_9map[sname]
        check(sr["n_x"] == enx and sr["n_0s"] == en0, f"summary 9-row n {sname}")
        close(float(sr["med_x"]), emx, 0.0005, f"summary 9-row med_x {sname}")
        close(float(sr["med_0s"]), em0, 0.0005, f"summary 9-row med_0s {sname}")
        close(float(sr["exact_p"]), ep, min(1e-4, max(ep * 0.02, 1e-5)), f"summary 9-row p {sname}")
    d12 = sm34.get("post_12x_primary_dM2_mDa", {})
    c12 = res_d["dm2_12_18"]
    check(d12.get("n_x") == 12 and d12.get("n_0s") == 18 and d12.get("U") == 40, "summary 12 vs 18 mass defect counts")
    close(float(d12["med_x"]), c12[2], 0.001, "summary 12 vs 18 dM2 med_x")
    close(float(d12["med_0s"]), c12[3], 0.001, "summary 12 vs 18 dM2 med_0s")
    close(float(d12["exact_p"]), c12[5], min(1e-4, max(c12[5] * 0.02, 1e-5)), "summary 12 vs 18 dM2 p")
    sm_4row = {r["subset"]: r for r in sm34["composite_4_row_subset_table"]}
    for sname, (en_, em_, ep_) in res_d["sub_4row"].items():
        sr = sm_4row[sname]
        check(sr["n_x"] == en_, f"summary 4-row n {sname}")
        close(float(sr["med_x"]), em_, 0.0005, f"summary 4-row med {sname}")
        close(float(sr["exact_p"]), ep_, min(1e-4, max(ep_ * 0.02, 1e-5)), f"summary 4-row p {sname}")
    close(float(sm34["m2_only_0s_med"]), mc["m2_core_ge_85pct_only"][3], 0.002, "sum m2_0s_med")
    for jk, tk in (("apex_200k_only", "apex_ge_200k_only"), ("apex_250k_only", "apex_ge_250k_only"), ("composite_above_nf", "composite_25_7_and_m2_85"), ("protein_medians", "composite_protein_medians")):
        o, c_ = sm34[jk], mc[tk]
        check(o["n_x"] == c_[0] and o["n_0s"] == c_[1], f"sum 34S n {jk}")
        close(float(o["med_x"]), c_[2], 0.002, f"sum 34S med_x {jk}")
        close(float(o["exact_p"]), c_[4], min(1e-4, max(c_[4] * 0.02, 1e-5)), f"sum 34S p {jk}")
    close(float(sm34["composite_above_nf"]["med_0s"]), mc["composite_25_7_and_m2_85"][3], 0.002, "sum comp_med0")
    close(float(sm34["composite_above_nf"]["per_x_med"]), float(res_d["per_x_med"]), 0.002, "sum per_x")
    d13, calc_d13 = sm34["post_13x_dM2_mDa"], mc["25scans_and_7pct_m1_dM2_mDa"]
    close(float(d13["med_x"]), calc_d13[2], 0.002, "sum 13x dM2")
    close(float(d13["med_0s"]), calc_d13[3], 0.002, "sum 18 0S dM2")
    close(float(d13["exact_p"]), calc_d13[4], min(1e-4, max(calc_d13[4] * 0.02, 1e-5)), "sum 13x dM2 p")
    lp, clp = sm34["lopo_drop_pprot_1279992"], mc["composite_drop_PPROT_1279992"]
    check(lp["n_remaining"] == 3, "sum lopo n")
    close(float(lp["med_x"]), clp[2], 0.002, "sum lopo med")
    close(float(lp["med_dM2_mDa"]), float(res_d["lopo_drop_dm2"]), 0.002, "sum lopo dM2")
    close(float(lp["exact_p"]), clp[4], min(1e-4, max(clp[4] * 0.02, 1e-5)), "sum lopo p")

    gt = t1["gtdb_r232_90genome_genomics"]
    check(gt["syntenic_carriers_n"] == 28 and gt["gc3_matched_non_carriers_n"] == 44 and gt["ultra_high_gc3_non_carriers_n"] == 16 and len(gt["vayn01_tkta_glu411_8accessions"]) == 8, "sum GTDB n")
    check(gt["carrier_trna_calls"] == {"long_glu_uuc": 28, "canon_glu_uuc": 2, "canon_glu_cuc": 0, "canon_lys_uuu": 28}, "sum GTDB tRNA")
    check("0.004629" in gt.get("carrier_cat_aaa_lys", "") and "420/5,215" in gt.get("carrier_cat_aaa_lys", ""), "sum GTDB Lys between vs within")
    for pk, pv in res_e["pooled_wp"].items():
        close(float(gt["pooled_whole_proteome_fractions_pct"][pk]), pv, 0.001, f"sum GTDB pooled {pk}")
    wc_aaa = gt.get("within_carrier_cat_vs_inv_aaa", {})
    check(wc_aaa.get("cat") == "0/320" and wc_aaa.get("inv") == "420/5215", "sum GTDB within_carrier_cat_vs_inv_aaa")
    close(float(wc_aaa["exact_fisher_p"]), 9.165901e-12, 1e-13, "sum GTDB within_carrier_cat_vs_inv_aaa p")
    d67 = gt["drop_genus_67_14_sensitivity"]
    check("48/1046" in d67["GAA"] and "2.144e-5" in d67["GAA"] and "6/457" in d67["AAA"] and "0.04558" in d67["AAA"], "sum GTDB drop 67-14")
    for fk, (cm, nm_, u_, pe_, pn_) in res_e["wp_mwu"].items():
        fo = gt["five_codon_families_wp_mwu"][fk]
        close(float(fo["carrier_median_pct"]), cm, 0.01, f"sum GTDB cm {fk}")
        close(float(fo["ctrl_median_pct"]), nm_, 0.01, f"sum GTDB nm {fk}")
        close(float(fo["U"]), u_, 0.1, f"sum GTDB U {fk}")
        close(float(fo["exact_p"]), pe_, max(pe_ * 1e-3, 1e-17), f"sum GTDB pe {fk}")
        close(float(fo["normal_cc_p"]), pn_, max(pn_ * 1e-3, 1e-13), f"sum GTDB pn {fk}")
    t2 = summ["tier2_reported_model_summaries"]
    check(t2["total_reported_model_runs"] == 74 and t2.get("grid_and_suite_runs") == 72 and t2.get("exact_input_headline_replays") == 2 and len(t2["workflows"]) == 5, "expected 74 reported Tier 2 runs (72 + 2 exact) across 5 workflows")
    cc = [w for w in t2["workflows"] if w["workflow_id"] == "cross-modal.observation-consistency.v1"][0]
    check(
        cc["n_runs"] == 42
        and cc.get("n_outward_1e4_grid_runs") == 40
        and cc.get("n_exact_input_headline_replays") == 2
        and cc.get("outward_1e4_grid_verdict_flips_vs_unrounded_exact") == 0
        and cc["floor_model_breakdown"]["literal_median_50mz_floor"]["no_x4_3x_r4"] == "consistent"
        and cc["floor_model_breakdown"]["literal_median_50mz_floor"].get("exact_input_3x_r4_no_x4_verdict") == "consistent"
        and cc["floor_model_breakdown"]["literal_median_50mz_floor"].get("exact_input_3x_r4_point_in_declared_chart") == {"x3": "3844481/6064577", "x4": "0", "x7": "2220096/6064577"}
        and cc["floor_model_breakdown"]["p10_50mz_floor"]["no_x4_3x_r4"] == "inconsistent"
        and cc["floor_model_breakdown"]["p10_50mz_floor"].get("exact_input_3x_r4_no_x4_verdict") == "inconsistent"
        and cc["floor_model_breakdown"]["p10_50mz_floor"].get("exact_input_3x_r4_min_relaxation") == "1201418710133/7626038358293",
        "Tier 2 consistency dual-floor and exact replay breakdown mismatch",
    )

    # Strict RFC-8259 JSON verification of baselines/reproduce_conjecture_4_bounds.py
    bpath = root / "baselines" / "reproduce_conjecture_4_bounds.py"
    spec = importlib.util.spec_from_file_location("cc4_baseline_mod", bpath)
    check(spec is not None and spec.loader is not None, "could not load baseline module")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    base_obj = mod.compute_baseline(root)
    raw_json = json.dumps(base_obj, allow_nan=False)
    check(("Inf" + "inite") not in raw_json, "baseline JSON contains banned display label")
    parsed = json.loads(raw_json, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"non-strict JSON constant {c}")))
    check(parsed["scan14281_dual_floor_replay"]["dual_floor_bounds"]["literal_median_50mz"]["3x"]["zero_x4_13_20_feasible"] is True, "baseline median50 zero_x4 check failed")
    check(parsed["palsa_scan_level_site_replays"]["consistent_margin0p2_37xpsms"]["x_bearing_proteins"]["fisher"]["no_finite_ratio"] is True, "baseline strict-JSON no_finite_ratio flag failed")
    check(parsed["masses_ame2020_and_forensics"]["nist_34S_minus_2x13C_abs_mDa_5dp"] == "10.91384", "baseline NIST 10.91384 mDa")
    check(parsed["palsa_dna_11loci_replay"]["hits_q20_span"] == 203, "baseline DNA 203 Q20 span")
    check(parsed["palsa_34s_ms1_replay"]["n_apex_ge_250k_all_categories"] == 54, "baseline 54/105 apex")
    close(float(parsed["palsa_assignment_sensitivity_16_combinations"]["retain_12352"]["least_favorable"]["rate_ratio"]), 8.203015, 1e-4, "baseline 16-combo retain_12352")
    close(float(parsed["palsa_34s_ms1_replay"]["composite_4_row_subsets"]["exclude_8360_6"]["med_x"]), 0.973461, 1e-3, "baseline 4-row excl 8360")


def verify_domain_g_placement_bounds(root: Path) -> None:
    """Independently verify palsa_placement_bounds.json and placement replay via integer bitmasks."""
    scan_rows = load_tsv(root, "inputs/palsa_scan_to_site_rebuilt.tsv")
    opp_rows = load_tsv(root, "inputs/palsa_protein_e_opportunities.tsv")
    check(len(scan_rows) == 58 and len(opp_rows) == 1337, "placement input row counts")
    check(len({r["protein"] for r in opp_rows}) == len(opp_rows), "duplicate protein in opp table")
    for o in opp_rows:
        for k, v in o.items():
            if k.startswith("n_unmod_"):
                check(int(v) >= 0, f"negative opp count {o['protein']}:{k}")

    def parse_mod_pos_indep(mod_pep: str, seq: str) -> tuple[int, ...]:
        check(mod_pep.count(".") >= 2, f"flanking dots missing {mod_pep}")
        core = mod_pep.split(".", 1)[1].rsplit(".", 1)[0]
        i = 0
        pos_x: list[int] = []
        aa_chars: list[str] = []
        idx = 0
        n = len(core)
        while idx < n:
            ch = core[idx]
            check("A" <= ch <= "Z", f"unexpected char in {mod_pep}")
            i += 1
            aa_chars.append(ch)
            idx += 1
            if idx < n and core[idx] == "[":
                end = core.find("]", idx)
                check(end != -1, f"unclosed bracket in {mod_pep}")
                tag = core[idx + 1 : end]
                if tag == "35.9670":
                    check(ch == "E", f"non-E 35.9670 in {mod_pep}")
                    pos_x.append(i)
                elif tag == "15.9949":
                    check(ch == "M", f"non-M 15.9949 in {mod_pep}")
                else:
                    check(False, f"unexpected mod tag {tag} in {mod_pep}")
                idx = end + 1
        check("".join(aa_chars) == seq, f"peptide sequence mismatch {mod_pep}")
        return tuple(pos_x)

    # Independent bitmask indexing of all shifted-peptide coordinates
    by_scan: dict[str, dict[int, tuple[int, dict[str, str]]]] = defaultdict(dict)
    bit_by_site: dict[tuple[str, int], int] = {}
    aa_mask = 0
    gg_mask = 0
    for r in scan_rows:
        check(r["sample"] == "Iso_JGI_July_P3D_02" and r["fraction"].startswith(f"{r['sample']}_{r['frac_no']}_"), "placement run mismatch")
        check(r["site_key"] == f"{r['protein']}:{r['prot_pos_1based']}", "placement site_key mismatch")
        check(r["n_orf_parents"] == "1" and r["codon"] in ("GAA", "GAG"), "placement parent or codon")
        s_id = (r["protein"], int(r["prot_pos_1based"]))
        bit = bit_by_site.setdefault(s_id, 1 << len(bit_by_site))
        if r["codon"] == "GAA":
            aa_mask |= bit
        else:
            gg_mask |= bit
        skey = f"{r['frac_no']}:{r['scan']}"
        ppos = int(r["pep_pos_1based"])
        check(ppos not in by_scan[skey], f"duplicate pep_pos {skey}:{ppos}")
        by_scan[skey][ppos] = (bit, r)
    check((aa_mask & gg_mask) == 0, "contradictory codon at repeated coordinate")

    # Per-scan semantic integrity checks
    scan_meta_cols = set(scan_rows[0].keys()) - {"pep_pos_1based", "prot_pos_1based", "site_key", "site_role_in_scan", "codon"}
    scan_flags: dict[str, tuple[bool, bool, bool, tuple[int, ...], tuple[int, ...], Fraction | None]] = {}
    for skey, blk in sorted(by_scan.items()):
        rows_g = [v[1] for v in blk.values()]
        r0 = rows_g[0]
        for col in scan_meta_cols:
            check(len({r[col] for r in rows_g}) == 1, f"scan field inconsistency {skey}:{col}")
        site_bits = [v[0] for v in blk.values()]
        check(len(site_bits) == len(set(site_bits)), f"duplicated coordinate within scan {skey}")
        seq = r0["plain_peptide"]
        check(sorted(blk.keys()) == [i for i, ch in enumerate(seq, 1) if ch == "E"], f"incomplete E coverage {skey}")
        check(len({int(r["prot_pos_1based"]) - int(r["pep_pos_1based"]) for r in rows_g}) == 1, f"offset mismatch {skey}")

        top_pos = parse_mod_pos_indep(r0["modified_peptide"], seq)
        check(len(top_pos) > 0, f"empty top shift {skey}")
        for pos, (_b, rr) in blk.items():
            exp_role = "X" if pos in top_pos else "E_unmod_on_X_pep"
            check(rr["site_role_in_scan"] == exp_role, f"wrong role on {skey}:{pos}")

        alt_nonempty = {bool(r0[f"alt_isomer_{f}"]) for f in ("peptide", "xcorr", "expect")}
        check(len(alt_nonempty) == 1, f"partial alt fields on {skey}")
        alt_pos: tuple[int, ...] = ()
        alt_exp: Fraction | None = None
        dx: Decimal | None = None
        if r0["alt_isomer_peptide"]:
            alt_pos = parse_mod_pos_indep(r0["alt_isomer_peptide"], seq)
            check(alt_pos != top_pos and len(alt_pos) == len(top_pos), f"bad alt positions {skey}")
            alt_exp = Fraction(r0["alt_isomer_expect"])
            dx = Decimal(r0["xcorr"]) - Decimal(r0["alt_isomer_xcorr"])
            check(alt_exp >= 0 and dx >= 0, f"bad alt score order {skey}")

        margin = Decimal(r0["xcorr"]) - Decimal(r0["best_unmod_xcorr"])
        check(margin == Decimal(r0["xcorr_margin_over_unmod"]), f"margin arithmetic {skey}")
        check(Fraction(r0["comet_expect"]) <= Fraction(r0["threshold_1pct_expect"]) == Fraction("0.0556") and r0["passes_1pct_fdr"] == "1", f"1pct filter {skey}")
        is_loc = dx is None or dx >= Decimal("0.15")
        is_prim = margin >= Decimal("0.2")
        is_tight = is_prim and Decimal(r0["comet_expect"]) <= Decimal("0.001")
        check(r0["is_localized"] == str(int(is_loc)), f"is_localized flag {skey}")
        check(r0["passes_margin_0p2"] == str(int(is_prim)), f"passes_margin flag {skey}")
        check(r0["passes_ev1e3"] == str(int(Decimal(r0["comet_expect"]) <= Decimal("0.001"))), f"passes_ev1e3 flag {skey}")
        scan_flags[skey] = (is_prim, is_tight, is_loc, top_pos, alt_pos, alt_exp)

    check(len(scan_flags) == 38 and [k for k, v in sorted(scan_flags.items()) if not v[0]] == ["04:12352"], "38 scans / sole exclusion 04:12352")

    def bit_counts(mask: int) -> tuple[int, int]:
        return ((mask & aa_mask).bit_count(), (mask & gg_mask).bit_count())

    # Check disjoint forced vs mixed window structure on primary 37
    prim_keys = [k for k in sorted(scan_flags) if scan_flags[k][0]]
    forced_mask = 0
    mixed_mask = 0
    for k in prim_keys:
        rmask = sum(v[0] for v in by_scan[k].values())
        if len(by_scan[k]) == len(scan_flags[k][3]):
            forced_mask |= rmask
        else:
            mixed_mask |= rmask
    check((forced_mask & mixed_mask) == 0, "forced and mixed windows not disjoint")
    check(bit_counts(forced_mask) == (22, 0) and bit_counts(mixed_mask) == (8, 7), "22 forced GAA and 8/7 mixed sites")

    pb = load_json(root, "results/palsa_placement_bounds.json")
    check(pb.get("schema") == "cc04_palsa_placement_bounds_v1" and pb.get("revision") == "rev5", "placement bounds schema/rev5")
    check(pb.get("zero_gag_ratio_label") == "No finite ratio (zero GAG-X)", "placement bounds zero_gag_ratio_label")

    # Verify observed classification table strictly separated from completed denominators
    obs_tbl = pb["observed_classification_table"]
    check(obs_tbl["legacy_38_before_margin"]["gaa_classified"] == "27/992" and obs_tbl["legacy_38_before_margin"]["gag_classified"] == "1/1163", "obs legacy 38")
    check(obs_tbl["primary_37"]["gaa_classified"] == "27/992" and obs_tbl["primary_37"]["gag_classified"] == "0/1162" and obs_tbl["primary_37"]["gaa_total_classified"] == 992 and obs_tbl["primary_37"]["gag_total_classified"] == 1162, "obs primary 37")
    check(obs_tbl["primary_without_10_8017"]["gag_classified"] == "0/1163" and obs_tbl["primary_without_12_9094"]["unresolved_sites"] == 2 and obs_tbl["primary_without_12_9094"]["excluded_sites"] == 1, "obs 8017/9094")
    check(obs_tbl["primary_expect_le_0p001"]["gaa_classified"] == "17/561" and obs_tbl["primary_expect_le_0p001"]["gag_classified"] == "0/647", "obs tight")

    def verify_block_bitmask(
        target: dict[str, object],
        *,
        full: bool = False,
        legacy: bool = False,
        tight: bool = False,
        drop: str = "",
        cap: Fraction | None = None,
        budget: int = 99,
        require_assignment: bool = True,
    ) -> None:
        active = [k for k in sorted(scan_flags) if k != drop and (legacy or scan_flags[k][1 if tight else 0])]
        support_m = 0
        mix_m = 0
        states: Counter[tuple[int, int]] = Counter({(0, 0): 1})
        saved = target.get("minimizing_assignment")
        if require_assignment:
            check(isinstance(saved, dict) and len(saved) > 0, "missing minimizing_assignment")
        asg_mask = 0
        used_keys: set[str] = set()
        changed_keys: set[str] = set()
        for k in active:
            blk = by_scan[k]
            _ip, _it, is_loc, top_p, alt_p, alt_e = scan_flags[k]
            rmask = sum(v[0] for v in blk.values())
            support_m |= rmask
            if (rmask & aa_mask) and (rmask & gg_mask):
                mix_m |= rmask
            pos_list = sorted(blk)
            if full:
                opts = list(combinations(pos_list, len(top_p)))
            else:
                opts = [top_p]
                if alt_p and (cap is None or (alt_e is not None and alt_e <= cap)):
                    opts.append(alt_p)
            if isinstance(saved, dict):
                sel = tuple(saved.get(k, top_p))
                check(sel in opts, f"assignment {k} -> {sel} outside allowed domain")
                if is_loc and sel != top_p:
                    changed_keys.add(k)
                if (not is_loc) or (sel != top_p):
                    used_keys.add(k)
                asg_mask |= sum(blk[j][0] for j in sel)
            nxt: Counter[tuple[int, int]] = Counter()
            for opt in opts:
                omask = sum(blk[j][0] for j in opt)
                chg = int(is_loc and opt != top_p)
                for (m, c), freq in states.items():
                    if c + chg <= budget:
                        nxt[(m | omask, c + chg)] += freq
            states = nxt

        suf = "ev1e3" if tight else "1pct"
        bg = [sum(int(o[f"n_unmod_E_{cod}_{suf}"]) for o in opp_rows) for cod in ("GAA", "GAG")]
        sup_c = bit_counts(support_m)
        den = [sup_c[0] + bg[0], sup_c[1] + bg[1]]
        mden = list(bit_counts(mix_m))
        check(target["all_den"] == den and target["mixed_den"] == mden, f"denominator mismatch obs={target['all_den']}/{target['mixed_den']} exp={den}/{mden}")

        totals: Counter[int] = Counter()
        hist: Counter[str] = Counter()
        for (m, _c), freq in states.items():
            totals[m] += freq
            a, b = bit_counts(m)
            hist[f"{a}/{b}"] += freq
        check(sum(totals.values()) == target["n_assignments"], "n_assignments mismatch")
        if "count_pair_histogram_21" in target:
            check(len(totals) == target["distinct_site_unions"] == 432, "distinct_site_unions")
            check(len(hist) == target["distinct_count_pairs"] == 21 and dict(hist) == target["count_pair_histogram_21"], "count_pair_histogram_21 mismatch")

        for panel, pmask, pden in (("all", support_m, den), ("mixed", mix_m, mden)):
            def rr_of(m: int) -> Fraction | None:
                a, b = bit_counts(m & pmask)
                return Fraction(a * pden[1], b * pden[0]) if b else None

            ratios = {m: rr_of(m) for m in totals}
            low = min(v for v in ratios.values() if v is not None)
            check(low == Fraction(str(target[f"min_{panel}_fraction"])), f"min_{panel}_fraction mismatch")
            rev_cnt = sum(totals[m] for m, v in ratios.items() if v is not None and v < 1)
            if panel == "mixed":
                check(rev_cnt == target["mixed_reversals"], "mixed_reversals mismatch")
            else:
                check(rev_cnt == target["aggregate_reversals"] == 0, "aggregate_reversals mismatch")
                if "n_minimizers" in target:
                    check(sum(totals[m] for m, v in ratios.items() if v == low) == target["n_minimizers"], "n_minimizers mismatch")
            check(any(v == low and list(bit_counts(m & pmask)) == target[f"{panel}_num"] for m, v in ratios.items()), f"{panel}_num mismatch")
            if isinstance(saved, dict):
                check(asg_mask in totals and rr_of(asg_mask) == low and list(bit_counts(asg_mask & pmask)) == target[f"{panel}_num"], f"minimizing_assignment fails {panel}")
                check(changed_keys == set(target["changed_localized"]) and len(changed_keys) <= budget and set(saved) == used_keys, "changed_localized/assignment key set mismatch")

    # Verify all exhaustive, hierarchy, score-cap, and 37 single-deletion blocks via bitmask DP
    ex3072 = pb["exhaustive_3072_placements"]
    verify_block_bitmask(ex3072, full=True)
    check(ex3072["min_all_fraction"] == "5359/1393" and ex3072["min_mixed_fraction"] == "1/8", "3072 exact fractions")
    check(ex3072["all_num"] == [23, 7] and ex3072["all_den"] == [995, 1165], "3072 bounds vs discovery separation")
    all_mins = ex3072.get("all_minimizing_assignments", [])
    check(len(all_mins) == 2 and {tuple(x["assignment"]["12:9094"]) for x in all_mins} == {(1, 5), (5, 9)}, "both 9094 minimizers")
    check(sum(1 for x in all_mins if x["uses_printed_9094_option"]) == 1, "only E5+E9 printed on 9094")

    # Verify 4-denominator table at same minimizing assignment + exact k=0,1,2,3,14,full threshold ladder
    fden = pb["four_denominator_comparison_at_minimizing_assignment"]
    check(
        [(r["gaa_fraction"], r["gag_fraction"], r["exact_fraction"]) for r in fden]
        == [("1/8", "7/7", "1/8"), ("23/30", "7/7", "23/30"), ("23/30", "7/21", "23/10"), ("23/995", "7/1165", "5359/1393")],
        "four-denominator table mismatch",
    )
    hist21 = {tuple(int(x) for x in k.split("/")): int(v) for k, v in ex3072["count_pair_histogram_21"].items()}
    kladder = pb.get("denominator_k_threshold_ladder", {})
    check(kladder.get("sharp_zero_reversal_threshold_k") == 3 and len(kladder.get("rows", [])) == 7, "k-threshold ladder meta")
    for row_k, (ek_lbl, eden, esub, efrac, egag, etie, egaa) in zip(
        kladder["rows"],
        (
            ("mixed_only", [8, 7], 22, "1/8", 1470, 0, 1602),
            ("0", [30, 7], 0, "23/30", 279, 0, 2793),
            ("1", [30, 8], 0, "92/105", 90, 0, 2982),
            ("2", [30, 9], 0, "69/70", 2, 0, 3070),
            ("3", [30, 10], 0, "23/21", 0, 0, 3072),
            ("14", [30, 21], 0, "23/10", 0, 0, 3072),
            ("full", [995, 1165], 0, "5359/1393", 0, 0, 3072),
        ),
    ):
        gag_c = sum(fr for (a_, b_), fr in hist21.items() if (a_ - esub) * eden[1] < b_ * eden[0])
        tie_c = sum(fr for (a_, b_), fr in hist21.items() if (a_ - esub) * eden[1] == b_ * eden[0])
        gaa_c = sum(fr for (a_, b_), fr in hist21.items() if (a_ - esub) * eden[1] > b_ * eden[0])
        min_f = min(Fraction((a_ - esub) * eden[1], b_ * eden[0]) for (a_, b_) in hist21 if b_ > 0)
        check(
            row_k["k_unmod_gag_added"] == ek_lbl
            and row_k["denominators"] == eden
            and str(min_f) == efrac == row_k["min_ratio_fraction"]
            and (gag_c, tie_c, gaa_c) == (egag, etie, egaa) == (row_k["gag_favoring_assignments"], row_k["ties"], row_k["gaa_favoring_assignments"]),
            f"k-threshold row mismatch {ek_lbl}",
        )

    uv = pb["unrestricted_variants"]
    verify_block_bitmask(uv["force_04_12352_retained"], full=True, legacy=True)
    check(uv["force_04_12352_retained"]["min_all_fraction"] == "13409/3980", "retain 12352 min_all")
    verify_block_bitmask(uv["primary_expect_le_0p001"], full=True, tight=True)
    check(uv["primary_expect_le_0p001"]["min_all_fraction"] == "4543/1124" and uv["primary_expect_le_0p001"]["all_den"] == [562, 649], "tight min_all/den")

    h = pb["five_row_printed_alternative_hierarchy"]
    verify_block_bitmask(h["0_legacy_resolve_3_ambiguous_retain_12352"], legacy=True, budget=0)
    for hk, bdg in (
        ("0_resolve_3_ambiguous_only", 0),
        ("1_plus_at_most_1_localized_change", 1),
        ("2_plus_at_most_2_localized_changes", 2),
        ("3_all_printed_alternatives", 7),
    ):
        verify_block_bitmask(h[hk], budget=bdg)
    verify_block_bitmask(h["4_any_glutamate_placement"], full=True)
    check(set(h["2_plus_at_most_2_localized_changes"]["changed_localized"]) == {"01:5725", "06:11658"}, "2-change reversal scans")

    sc_caps = pb["score_capped_printed_alternatives"]
    check(sc_caps["first_mixed_reversal_cap_fraction"] == "63/200" and sc_caps["first_mixed_reversal_trigger_scan"] == "10:7867", "first reversal cap 0.315 on 10:7867")
    exp_caps = sorted({Fraction("0.0556")} | {v[5] for k, v in scan_flags.items() if v[0] and v[4] and v[5] is not None and v[5] > Fraction("0.0556")})
    check(len(sc_caps["by_cap"]) == len(exp_caps), "score cap breakpoint count")
    for item in sc_caps["by_cap"].values():
        verify_block_bitmask(item, cap=Fraction(str(item["cap_fraction"])))
    check(sc_caps["by_cap"]["0.0556"]["min_mixed_fraction"] == "35/32" and sc_caps["by_cap"]["0.0556"]["mixed_reversals"] == 0, "cap 0.0556")
    check(sc_caps["by_cap"]["0.315"]["min_mixed_fraction"] == "7/8" and sc_caps["by_cap"]["0.315"]["mixed_reversals"] == 1, "cap 0.315")
    c315_brk = sc_caps.get("cap_0p315_reversal_breakdown", {})
    check(
        c315_brk.get("n_changed_from_exported_top") == 5
        and c315_brk.get("n_localized_changed") == 4
        and c315_brk.get("n_unresolved_changed") == 1
        and c315_brk.get("n_unresolved_unchanged") == 2
        and set(c315_brk.get("localized_changed_from_top", {})) == {"06:11658", "10:7867", "11:7891", "11:8055"}
        and set(c315_brk.get("unresolved_changed_from_top", {})) == {"07:14917"}
        and set(c315_brk.get("unresolved_unchanged_from_top", {})) == {"10:8017", "12:9094"},
        "cap 0.315 5-changed / 2-unchanged breakdown mismatch",
    )

    dels = pb["single_psm_deletions_at_0p0556_cap"]
    by_del = dels["by_deleted_scan"]
    check(dels["n_tested"] == 37 and set(by_del) == set(prim_keys), "37 single deletions coverage")
    check(dels["aggregate_reversal_scans"] == [] and dels["mixed_reversal_scans"] == ["01:5725", "07:22302", "10:7867"] and dels["zero_coordinate_loss_reversal_scans"] == ["10:7867"], "single deletion summary")
    for sk, item in by_del.items():
        verify_block_bitmask(item, drop=sk, cap=Fraction("0.0556"), require_assignment=False)

    # Complete parity check against conjecture_4_summary.json (FIX-1)
    summ = load_json(root, "results/conjecture_4_summary.json")
    spb = summ["tier1_primary_findings"]["palsa_pxd009096_blind_and_chemistry"]["palsa_exhaustive_placement_bounds"]
    check(spb["artifact"] == "results/palsa_placement_bounds.json" and spb["replay_script"] == "baselines/reproduce_conjecture_4_placements.py", "summary placement links")
    s_ex = spb["exhaustive_3072"]
    for fld in (
        "n_assignments", "distinct_site_unions", "distinct_count_pairs",
        "aggregate_reversals", "mixed_reversals", "min_all_fraction",
        "min_all_decimal", "min_mixed_fraction", "min_mixed_decimal", "n_minimizers",
    ):
        check(s_ex.get(fld) == ex3072.get(fld), f"summary exhaustive_3072.{fld} mismatch")
    s_4d = spb["four_denominators_at_minimizer"]
    for k_4d, toks in (
        ("seven_mixed_windows_pooled", ("1/8", "7/7", "0.125")),
        ("all_selected_peptide_coordinates", ("23/30", "7/7", "0.766667")),
        ("ten_hit_proteins_with_background", ("23/30", "7/21", "23/10", "2.3")),
        ("full_fixed_background", ("23/995", "7/1,165", "5359/1393", "3.847093")),
    ):
        val_4d = str(s_4d.get(k_4d, ""))
        check(all(t in val_4d for t in toks), f"summary four_denominators_at_minimizer.{k_4d} mismatch")
    s_uv = spb["unrestricted_variants"]
    check(all(t in str(s_uv.get("force_04_12352_retained", "")) for t in ("3,072", "23/995", "8/1,166", "13409/3980", "3.369095")), "summary retain_12352 mismatch")
    check(all(t in str(s_uv.get("primary_expect_le_0p001", "")) for t in ("22 scans", "128", "14/562", "4/649", "4543/1124", "4.041815", "0/4", "4/4")), "summary expect_le_0p001 mismatch")
    s_h5 = spb["five_row_printed_hierarchy"]
    for k_h5, toks in (
        ("resolve_3_ambiguous_only", ("8 assignments", "0 mixed", "28/995", "3/1,165", "6524/597", "6/8", "3/7", "7/4")),
        ("plus_at_most_1_localized_change", ("64 assignments", "0 mixed", "27/995", "4/1,165", "6291/796", "5/8", "4/7", "35/32")),
        ("plus_at_most_2_localized_changes", ("232 assignments", "6 mixed", "26/995", "5/1,165", "6058/995", "4/8", "5/7", "7/10")),
        ("all_printed_alternatives", ("1,024 assignments", "258 mixed", "24/995", "6/1,165", "932/199", "2/8", "6/7", "7/24")),
        ("any_glutamate_placement", ("3,072 assignments", "1,470 mixed", "23/995", "7/1,165", "5359/1393", "1/8", "7/7")),
    ):
        val_h5 = str(s_h5.get(k_h5, ""))
        check(all(t in val_h5 for t in toks), f"summary five_row_printed_hierarchy.{k_h5} mismatch")
    check(spb.get("zero_gag_ratio_label") == "No finite ratio (zero GAG-X)", "summary zero_gag_ratio_label")
    s_kl = spb.get("denominator_k_threshold_ladder", {})
    check(
        s_kl.get("sharp_zero_reversal_threshold_k") == 3
        and s_kl.get("k_0") == "23/30 (279 favoring GAG)"
        and s_kl.get("k_1") == "92/105 (90 favoring GAG)"
        and s_kl.get("k_2") == "69/70 (2 favoring GAG)"
        and s_kl.get("k_3") == "23/21 (0 favoring GAG)"
        and s_kl.get("k_14") == "23/10 (0 favoring GAG)"
        and s_kl.get("full") == "5359/1393 (0 favoring GAG)",
        "summary denominator_k_threshold_ladder mismatch",
    )
    s_sc = spb["score_capped_printed_alternatives"]
    for k_sc, toks in (
        ("cap_0p0556", ("64 assignments", "0 mixed", "35/32", "5/8", "4/7", "27/995", "4/1,165")),
        ("cap_0p315_trigger_10_7867", ("128 assignments", "1 mixed", "7/8", "4/8", "4/7", "26/995", "4/1,165")),
        ("cap_0p315_single_reversal_breakdown", ("5 changed", "06:11658", "10:7867", "11:7891", "11:8055", "07:14917", "2 unresolved unchanged", "10:8017", "12:9094")),
        ("all_printed", ("1,024 assignments", "258 mixed", "7/24", "2/8", "6/7", "24/995", "6/1,165")),
    ):
        val_sc = str(s_sc.get(k_sc, ""))
        check(all(t in val_sc for t in toks), f"summary score_capped_printed_alternatives.{k_sc} mismatch")
    s_dl = spb["single_psm_deletions_at_0p0556"]
    check(
        s_dl.get("n_tested") == 37
        and s_dl.get("aggregate_reversals") == 0
        and s_dl.get("mixed_reversal_scans") == ["01:5725", "07:22302", "10:7867"]
        and s_dl.get("zero_coordinate_loss_reversal_scans") == ["10:7867"],
        "summary single_psm_deletions_at_0p0556 mismatch",
    )
    s_fn = str(spb.get("source_forensics_note", ""))
    check(all(t in s_fn for t in ("2026.03 rev. 0 (fa08489)", "10:7867", "1.1990", "2.60E-02", "0.9510", "3.15E-01", "07:22302", "12:9094", "absent from the retained Comet output", "not retained on disk")), "summary source_forensics_note mismatch")

    # Cross-check source_log_verification_summary against inputs/palsa_scan_to_site_rebuilt.tsv (FIX-2 & FIX-3)
    slv = pb.get("source_log_verification_summary")
    check(isinstance(slv, dict) and slv.get("provenance_tier") == "derived_from_exported_records" and slv.get("comet_version") == "2026.03 rev. 0 (fa08489)" and slv.get("prefilter_comet_output_retained_on_disk") is False, "source_log_verification_summary meta")
    trc = slv.get("comet_export_truncation", {})
    check(
        trc.get("primary_search") == {"num_output_lines": 5, "max_expect_keep": 1.0}
        and trc.get("control_battery_search") == {"num_output_lines": 5, "max_expect_keep": 0.5}
        and trc.get("all_printed_alternatives_same_peptide_and_shift_count") is True
        and "absent from the retained Comet output" in str(trc.get("why_07_22302_has_no_exported_alternative", ""))
        and "absent from the retained Comet output" in str(trc.get("why_12_9094_has_only_two_exported_options", "")),
        "source_log_verification_summary truncation meta",
    )
    rep_scans = slv.get("repeated_window_PPROT_1279992_341_342", {}).get("scans", {})
    oth_scans = slv.get("other_key_adjustable_scans", {})
    check(set(rep_scans) == {"10:7867", "10:8017", "11:7891", "11:8055"} and set(oth_scans) == {"06:11658", "01:5725", "07:22302", "12:9094"}, "source_log_verification_summary 8 scan keys")
    exp_centroid_status = {
        "10:7867": "raw_mgf_not_retained_on_disk_verified_from_comet_logs_only",
        "11:7891": "raw_mgf_not_retained_on_disk_verified_from_comet_logs_only",
        "01:5725": "raw_mgf_not_retained_on_disk_verified_from_comet_logs_only",
        "10:8017": "curated_ions_in_targeted_4scans_forensics_json_full_peak_tsv_private_only",
        "12:9094": "curated_ions_in_targeted_4scans_forensics_json_full_peak_tsv_private_only",
        "11:8055": "sdi_audit_recorded_from_prior_mgf_raw_mgf_not_on_disk",
        "06:11658": "sdi_audit_recorded_from_prior_mgf_raw_mgf_not_on_disk",
        "07:22302": "sdi_audit_recorded_from_prior_mgf_raw_mgf_not_on_disk",
    }
    for sk, entry in {**rep_scans, **oth_scans}.items():
        r0 = next(iter(by_scan[sk].values()))[1]
        check(entry.get("charge") == int(r0["charge"]) and entry.get("unmod_competitor_rows") == 0 and entry.get("tsv_precision_exact_match") is True, f"source_log meta {sk}")
        check(entry.get("raw_ms2_centroid_status") == exp_centroid_status[sk], f"source_log raw_ms2_centroid_status {sk}")
        rk1 = entry.get("rank1")
        check(
            isinstance(rk1, dict)
            and rk1.get("modified_peptide") == r0["modified_peptide"]
            and Decimal(str(rk1.get("xcorr"))) == Decimal(r0["xcorr"])
            and Decimal(str(rk1.get("expect"))) == Decimal(r0["comet_expect"]),
            f"source_log rank1 {sk}",
        )
        rk2 = entry.get("rank2")
        if sk == "07:22302":
            check(rk2 is None and r0["alt_isomer_peptide"] == "", "source_log 07:22302 rank2 must be None")
        else:
            check(
                isinstance(rk2, dict)
                and rk2.get("modified_peptide") == r0["alt_isomer_peptide"]
                and Decimal(str(rk2.get("xcorr"))) == Decimal(r0["alt_isomer_xcorr"])
                and Decimal(str(rk2.get("expect"))) == Decimal(r0["alt_isomer_expect"]),
                f"source_log rank2 {sk}",
            )

    # Strict RFC-8259 JSON parity on ALL 16 keys emitted by baselines/reproduce_conjecture_4_placements.py (FIX-3)
    ppath = root / "baselines" / "reproduce_conjecture_4_placements.py"
    pspec = importlib.util.spec_from_file_location("cc4_placement_mod", ppath)
    check(pspec is not None and pspec.loader is not None, "could not load placement replay module")
    pmod = importlib.util.module_from_spec(pspec)
    pspec.loader.exec_module(pmod)
    replay_obj = pmod.compute_placement_bounds(root)
    raw_pjson = json.dumps(replay_obj, allow_nan=False)
    parsed_p = json.loads(raw_pjson, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"non-strict JSON constant {c}")))
    check(set(pb.keys()) - {"source_log_verification_summary"} == set(parsed_p.keys()), "placement bounds JSON top-level key set mismatch vs replay")
    for key in sorted(parsed_p.keys()):
        check(pb.get(key) == parsed_p.get(key), f"placement bounds JSON vs replay mismatch on {key}")


def run_all_checks(root: Path) -> None:
    verify_manifest_and_hygiene(root)
    res_a = verify_domain_a_fig5a(root)
    res_b = verify_domain_b_dna_phasing(root)
    res_c = verify_domain_c_dutch_blind(root)
    res_d = verify_domain_d_palsa_and_chem(root)
    res_e = verify_domain_e_gtdb90(root)
    verify_domain_f_citations_summary_and_baseline(root, res_a, res_b, res_c, res_d, res_e)
    verify_domain_g_placement_bounds(root)


def _remint_manifest(root: Path) -> None:
    entries = {}
    for sub in ("inputs", "results", "baselines"):
        for p in sorted((root / sub).rglob("*")):
            if p.is_file():
                rel = p.relative_to(root).as_posix()
                if rel != "results/sha256_manifest.json":
                    data = p.read_bytes()
                    entries[rel] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
    mpath = root / "results" / "sha256_manifest.json"
    obj = json.loads(mpath.read_text(encoding="utf-8"))
    obj["file_count"] = len(entries)
    obj["files"] = entries
    mpath.write_bytes((json.dumps(obj, indent=2) + "\n").encode("utf-8"))


def run_self_test(root: Path) -> int:
    """Execute 132 deliberate negative mutations in isolated temp copies under `python -I -O`."""
    script_path = Path(__file__).resolve()
    F_F5 = "inputs/fig5a_replicates_and_bounds.json"
    F_PK = "inputs/fig5a_scan14281_peaks.tsv"
    F_P12 = "inputs/palsa_f04_scan12352_peaks.tsv"
    F_P14 = "inputs/palsa_f07_scan14917_peaks.tsv"
    F_P72 = "inputs/dutch_scan7217_peaks.tsv"
    F_DR = "inputs/dutch_rpoa_groel_phased_reads.tsv"
    F_PL = "inputs/palsa_srr11580890_phased_loci.tsv"
    F_DB = "inputs/dutch_blind_sites_and_controls.json"
    F_PB = "inputs/palsa_blind_sites_and_controls.json"
    F_S2 = "inputs/palsa_scan_to_site_rebuilt.tsv"
    F_OP = "inputs/palsa_protein_e_opportunities.tsv"
    F_TF = "inputs/targeted_4scans_forensics.json"
    F_NL = "inputs/palsa_neutral_loss_audit.tsv"
    F_34 = "inputs/palsa_34s_ms1_envelopes.tsv"
    F_GT = "inputs/gtdb_r232_90genome_codon_trna.tsv"
    F_LN = "inputs/cross_study_lineage.tsv"
    F_CT = "results/citations_verified.json"
    F_SM = "results/conjecture_4_summary.json"
    F_PLB = "results/palsa_placement_bounds.json"
    F_MF = "results/sha256_manifest.json"
    F_BS = "baselines/reproduce_conjecture_4_bounds.py"
    F_PS = "baselines/reproduce_conjecture_4_placements.py"

    def mj(b: Path, rel: str, fn) -> None:
        p = b / rel
        o = json.loads(p.read_text(encoding="utf-8"))
        fn(o)
        p.write_bytes((json.dumps(o, separators=(",", ":"), ensure_ascii=False) + "\n").encode("utf-8"))
        _remint_manifest(b)

    def js(rel: str, path: tuple, val):
        def _m(b: Path) -> None:
            def _f(o):
                cur = o
                for k in path[:-1]:
                    cur = cur[k]
                cur[path[-1]] = val
            mj(b, rel, _f)
        return _m

    def mt(b: Path, rel: str, fn) -> None:
        p = b / rel
        p.write_bytes(("\n".join(fn(p.read_text(encoding="utf-8").splitlines())) + "\n").encode("utf-8"))
        _remint_manifest(b)

    def mc(rel: str, sub: str, col: str, val: str):
        def _m(b: Path) -> None:
            def _e(ls: list[str]) -> list[str]:
                idx, done, out = ls[0].split("\t").index(col), False, [ls[0]]
                for line in ls[1:]:
                    if not done and (not sub or sub in line):
                        c = line.split("\t")
                        c[idx] = val
                        out.append("\t".join(c))
                        done = True
                    else:
                        out.append(line)
                return out
            mt(b, rel, _e)
        return _m

    PS, DF, LM, EN, T1, P3 = "primary_scan", "dual_floor_bounds", "literal_median_50mz", "empirical_null_17shift_batteries", "tier1_primary_findings", "palsa_pxd009096_blind_and_chemistry"
    SC = ("p3d02_symmetric_codon_tables", "scan_level_rebuilt_scenarios")
    win_leak = "C:" + "\\Users\\leak"
    mutations: list[tuple[str, object]] = [
        ("01_missing_file", lambda b: (b / F_PL).unlink()),
        ("02_extra_file", lambda b: (b / "inputs/rogue_extra.tsv").write_bytes(b"a\tb\n1\t2\n")),
        ("03_bad_sha256", lambda b: (b / F_PL).write_bytes((b / F_PL).read_bytes() + b" ")),
        ("04_crlf_input", lambda b: ((b / F_PL).write_bytes((b / F_PL).read_bytes().replace(b"\n", b"\r\n")), _remint_manifest(b))),
        ("05_crlf_manifest", lambda b: (b / F_MF).write_bytes((b / F_MF).read_bytes().replace(b"\n", b"\r\n"))),
        ("06_win_path", lambda b: mt(b, F_PL, lambda ls: ls + [win_leak + "\tX\t0\t0\t0\t0\t0\t0\t0\t0\t0\tE\tK\tG"])),
        ("07_manifest_cnt", lambda b: (b / F_MF).write_bytes((json.dumps(load_json(b, F_MF) | {"file_count": 99}) + "\n").encode("utf-8"))),
        ("08_extra_res", lambda b: (b / "results/extra.json").write_bytes(b"{}\n")),
        ("09_drop_peak", lambda b: mt(b, F_PK, lambda ls: ls[:-1])),
        ("10_b4_to_hcl", lambda b: mt(b, F_PK, lambda ls: [l.replace("495.176331", "495.185233") for l in ls])),
        ("11_b5_int", lambda b: mt(b, F_PK, lambda ls: [l.replace("39406.01", "1000.00") for l in ls])),
        ("12_flank_peak", lambda b: mt(b, F_PK, lambda ls: ls[:-1] + ["controllerType=0 controllerNumber=1 scan=14281\tP00385\t366.132948\t5000.00"])),
        ("13_p10_floor", js(F_F5, (PS, "cut_evidence", 0, "noise_x4"), 908.8)),
        ("14_med50_floor", js(F_F5, (PS, "cut_evidence", 0, "noise_x4_median50"), 724.4)),
        ("15_med50_feas", js(F_F5, (PS, DF, LM, "at_3x_r4", "no_x4_feasible"), False)),
        ("16_zero_x4", js(F_F5, (PS, DF, LM, "at_3x_r4", "zero_x4_assignment", "x4"), "1/10")),
        ("17_bounds_grid", js(F_F5, (PS, "bounds_sensitivity_grid", 0, "result", "no_X4_feasible"), True)),
        ("18_rep_count", lambda b: mj(b, F_F5, lambda o: o["replicated_13_scans"].pop())),
        ("19_unmod_sleee", js(F_F5, ("pxd011738_global_scan_totals", "unmodified_sleee_found"), 1)),
        ("20_drop_d_rpoa", lambda b: mt(b, F_DR, lambda ls: [ls[0]] + ls[2:])),
        ("21_d_rpoa_ATG", lambda b: mt(b, F_DR, lambda ls: [ls[0], ls[1].replace("GAG/GAA/GAG", "GAG/ATG/GAG")] + ls[2:])),
        ("22_d_q20_spot", mc(F_DR, "raw_read_rpoa\t", "min_q_codons", "10")),
        ("23_d_asm_rpoa", mc(F_DR, "assembly_rpoa\t", "codons", "GAG/ATG/GAG")),
        ("24_d_groel_ATG", mc(F_DR, "raw_read_groel_summary\t", "atg_hits", "1")),
        ("25_p_ATG_read", mc(F_PL, "", "atg_hits", "1")),
        ("26_p_213_asm", mc(F_PL, "PPROT_0066490_RPOA_LOCUS", "n_exact_asm_nt", "0")),
        ("27_p_227_q20", mc(F_PL, "PPROT_0249225_ILEEAKEEK", "hits_q20_ecod", "10")),
        ("28_p_ttsae_tag", lambda b: mt(b, F_PL, lambda ls: [l.replace("TAG=5", "CAG=5") for l in ls])),
        ("29_d_perm_inv", js(F_DB, ("pxd011738_search_summary", "permutation_invariance_expect5e3", "strict", "spectral_scores_changed"), 1)),
        ("30_d_decoys", js(F_DB, ("dutch_decoy_ratios", "strict", "global_1pct_decoys"), 5)),
        ("31_d_isowin_b", js(F_DB, ("symmetric_contingency_tables", "isowin", "ev_1e3", "all_proteins_symmetric", "cells", "gaa_both"), 0)),
        ("32_d_rank_D", js(F_DB, ("control_battery_14shift_sample16_run1", "strict_ev1e3", "rank_ge_incl_D"), 10)),
        ("33_d_glob_341", js(F_DB, ("gaa_restriction_leakage_diagnostic", "isowin", "expect_le_4.44e-02", "unrestricted_e_x_by_codon", "unknown"), 0)),
        ("34_dprot_true", js(F_DB, ("forensic_top_discordant_gag_dprot_1351389", "true_identity"), "I18->M18[Ox]")),
        ("35_il_dy_eq", js(F_DB, ("exact_hca_dipeptide_isomers",), ["I/L + Hca == D + Y (0 mDa)"])),
        ("36_d_db_size", js(F_DB, ("proteome_blinding", "comet_66run_search_db", "total_entries"), 3799277)),
        ("37_p_rank1", js(F_PB, (EN, "Iso_JGI_July_P3D_02", 0, "t_1pct_margin"), 99)),
        ("38_fen_ctrl", lambda b: mj(b, F_PB, lambda o: [r.__setitem__("t_1pct_margin", 0) for r in o[EN]["Iso_JGI_July_E3D_05"] if r["shift_id"] == "d_p35.967"])),
        ("39_p_1e3_ctrl", lambda b: mj(b, F_PB, lambda o: [r.__setitem__("t_expect1e3_margin", 0) for r in o[EN]["Iso_JGI_July_P3D_02"] if r["shift_id"] == "e_p34.967"])),
        ("40_s123_tie", lambda b: mj(b, F_PB, lambda o: [r.__setitem__("t_1pct_margin", 1) for r in o[EN]["Iso_JGI_June_S123M_14"] if r["shift_id"] == "e_p34.967"])),
        ("41_12352_mrg", mc(F_S2, "\t12352\t", "passes_margin_0p2", "1")),
        ("42_8017_loc", mc(F_S2, "\t8017\t", "is_localized", "1")),
        ("43_palsa_opp", mc(F_OP, "PPROT_0642176\t", "n_unmod_E_GAG_1pct", "99")),
        ("44_14917_tie", js(F_TF, ("palsa_f07_14917_reverse_order", "discriminating_hits_E6_GAA"), 2)),
        ("45_7217_tie", js(F_TF, ("dutch_sample15_run2_04_7217_mox_alternative", "isobaric_placement_tie", "discriminating_hits_7217"), 3)),
        ("46_y1_hcl", js(F_PB, ("terminal_x_y1_64bit_audit", "obs_y1_mz"), 184.037112)),
        ("47_nl_SO3", mc(F_NL, "\t7829\t", "n_frag_SO3", "0")),
        ("48_cys_prot", mc(F_NL, "cysteate_pos_ctrl\t", "protein", "OTHER_PROT")),
        ("49_prec_ppm", mc(F_NL, "unmod_0s_ppm_cal\t", "prec_ppm", "19.5")),
        ("50_m2_ctrl17", mc(F_34, "ctrl_unmod_0s\t", "frac_m2_pos_core", "0.10")),
        ("51_ap200k", mc(F_34, "\t8055\t", "apex_ap0", "100000")),
        ("52_34s_vals", lambda b: mt(b, F_34, lambda ls: [l.replace("1.944600", "-2.500000").replace("1.441880", "-2.500000") for l in ls])),
        ("53_19660_core", mc(F_34, "\t19660\t", "n_scans_core", "25")),
        ("54_gtdb_6714", mc(F_GT, "\t67-14\t", "genus", "OTHER_GENUS")),
        ("55_gtdb_cass", mc(F_GT, "syntenic_carrier\t", "cassette_pair", "0")),
        ("56_gtdb_cuc", mc(F_GT, "syntenic_carrier\t", "canon_glu_cuc", "1")),
        ("57_cit_cnt", lambda b: mj(b, F_CT, lambda o: o["citations"].pop())),
        ("58_1_2pct", lambda b: mt(b, F_LN, lambda ls: [ls[0]] + [l + " ~1-2%" if "paper_suppfig9c" in l else l for l in ls[1:]])),
        ("59_tier2_72", js(F_SM, ("tier2_reported_model_summaries", "total_reported_model_runs"), 52)),
        ("60_base_inf", lambda b: ((b / F_BS).write_bytes((b / F_BS).read_bytes().replace(b"or_val = None", b"or_val = float('inf')")), _remint_manifest(b))),
        ("61_p_dedup", js(F_PB, ("palsa_dna_provenance", "dedup_reconciliation", "global_canonical_pref30_unique"), 216)),
        ("62_dfb_rcrit", js(F_F5, (PS, DF, LM, "rcrit", "3x"), 9.99)),
        ("63_prec_cal", js(F_PB, ("precursor_exact_mass_calibration", "fraction_specific_median_ppm_vs_Hca"), -5.0)),
        ("64_sum_dna49", js(F_SM, (T1, "dna_read_phasing", "dutch_rpoa_counts", "unique_molecules"), 42)),
        ("65_sum_34s", js(F_SM, (T1, P3, "ms1_34s_envelopes", "protein_medians", "exact_p"), 0.5)),
        ("66_lin_note", mc(F_LN, "paper_fig5a_rpoa_spectrum", "reconciled_audit_note", "")),
        # Rev 3 explicit negative mutations (67..80)
        ("67_12352_y4_drop", lambda b: mt(b, F_P12, lambda ls: [l.replace("476.272766", "477.272766") for l in ls])),
        ("68_12352_gyd_old", js(F_TF, ("palsa_f04_12352_legacy_gag_x_solved", "key_fragments_confirming_LGYDLTK", "int_b_GYD", "theo_mz"), 336.11895)),
        ("69_12352_9diag", js(F_TF, ("palsa_f04_12352_legacy_gag_x_solved", "n_fragments_matching_LGYDLTK"), 9)),
        ("70_14917_disc_pk", lambda b: mt(b, F_P14, lambda ls: ls[:-1] + ["521.224205\t5000.00"])),
        ("71_7217_disc_pk", lambda b: mt(b, F_P72, lambda ls: ls[:-1] + ["785.487965\t5000.00"])),
        ("72_7217_loss17", js(F_TF, ("dutch_sample15_run2_04_7217_mox_alternative", "ms2_ch3soh_envelopes", "minus_2_CH3SOH_z2", "13C3", "outside_15ppm_comparison"), False)),
        ("73_7217_stale31", js(F_TF, ("dutch_sample15_run2_04_7217_mox_alternative", "strict_vs_isowin_reconciliation", "same_scan"), "wider +-3.1 Da isowin")),
        ("74_7237_z4_row", lambda b: mj(b, F_DB, lambda o: [s.__setitem__("z", 2) for s in o["forensic_top_discordant_gag_dprot_1351389"]["scans_sample"] if s["scan"] == 7237])),
        ("75_16combo_rr", js(F_PB, SC + ("assignment_sensitivity_16_combinations", "retain_12352_least_favorable", "rate_ratio"), 12.0)),
        ("76_dual5_sub", js(F_PB, SC + ("descriptive_protein_subsets_37_primary", "dual_codon_classified_xprots", "n_proteins"), 7)),
        ("77_8360_missed", js(F_PB, ("terminal_x_y1_64bit_audit", "cterm_search_full_precision", "missed_global_1pct_cutoff"), False)),
        ("78_34s_excl8360", lambda b: mj(b, F_PB, lambda o: [r.__setitem__("med_x", 0.1) for r in o["ms1_34s_tier_and_crosswalk_summary"]["composite_4_row_subset_sensitivity"] if r["subset"] == "exclude_8360"])),
        ("79_nl_excl8360", js(F_TF, ("palsa_f04_7829_so3_confounder", "excluding_terminal_8360_neutral_loss", "H2SO3_or_SO3", "x_scans"), "0/11")),
        ("80_dutch_trans", js(F_DB, ("gaa_restriction_leakage_diagnostic", "isowin", "expect_le_1.00e-03", "gaa_restricted_outcomes", "lost"), 5)),
        # Gate 1 Rev 3 closed tamper-gap mutations (81..91)
        ("81_9094_omit_json", js(F_PB, SC + ("omit_9094_unresolved_excluded_change", "without_9094_unresolved_excluded"), [3, 2])),
        ("82_twosearch_21", js(F_PB, ("palsa_two_search_reconciliation", "control_battery_focal_search", "margin_targets_ev1e3"), 20)),
        ("83_sum_16combo", js(F_SM, (T1, P3, "p3d02_rebuilt_scan_level_codon_contingency", "assignment_sensitivity_16_combinations", "retain_12352_worst"), "28/995 vs 4/1,166 (ratio 99.99)")),
        ("84_sum_34s_4row", js(F_SM, (T1, P3, "ms1_34s_envelopes", "composite_4_row_subset_table", 1, "med_x"), 0.1234)),
        ("85_sum_unimod", js(F_SM, (T1, "dutch_pxd011738_codon_blind_search", "unimod_1384_net_formula_from_Met"), "+3O (+33.969094 Da)")),
        ("86_sum_9094_omit", js(F_SM, (T1, P3, "p3d02_rebuilt_scan_level_codon_contingency", "descriptive_protein_subsets", "omit_9094_unresolved_excluded"), "4/2 -> 9/9")),
        ("87_sum_d_trans", js(F_SM, (T1, "dutch_pxd011738_codon_blind_search", "gaa_restriction_transitions", "isowin_1pct_global"), "bogus")),
        ("88_sum_2search", js(F_SM, (T1, P3, "p3d02_17shift_empirical_null", "search_separation"), "bogus")),
        ("89_sum_8360", js(F_SM, (T1, P3, "terminal_x_y1_64bit"), "passed global 1% cutoff")),
        ("90_sum_dual5", js(F_SM, (T1, P3, "p3d02_rebuilt_scan_level_codon_contingency", "descriptive_protein_subsets", "dual_codon_5_of_10_xprots"), "99/99 vs 0/99")),
        ("91_sum_pride_lic", js(F_SM, (T1, P3, "pride_license"), "CC0")),
        ("92_sum_fails_null", js(F_SM, ("open_gaps", 2), "Dutch blind whole-soil enrichment fails empirical null controls.")),
        ("93_sum_excl_atg", js(F_SM, ("tier2_reported_model_summaries", "workflows", 1, "model_summary"), "while still excluding ATG (0/5)")),
        # Rev 4 placement bounds & semantic negative mutations (94..107)
        ("94_role_wrong_1E", mc(F_S2, "\t14917\t", "site_role_in_scan", "X")),
        ("95_dup_coord_scan", lambda b: mt(b, F_S2, lambda ls: [l.replace("PPROT_0249225:315\t315\t", "PPROT_0249225:319\t319\t") for l in ls])),
        ("96_flip_codon_rep", mc(F_S2, "PPROT_1279992:341\t341\t8\tE_unmod_on_X_pep\tGAA", "codon", "GAG")),
        ("97_changed_margin", mc(F_S2, "\t12352\t", "best_unmod_xcorr", "1.0000")),
        ("98_edited_alt_exp", lambda b: mt(b, F_S2, lambda ls: [l.replace("\t0.315\t", "\t0.0556\t") if "\t7867\t" in l else l for l in ls])),
        ("99_false_9094_3rd", js(F_PLB, ("five_row_printed_alternative_hierarchy", "0_resolve_3_ambiguous_only", "minimizing_assignment", "12:9094"), [1, 5])),
        ("100_wrong_den_995", js(F_PLB, ("exhaustive_3072_placements", "all_den"), [992, 1162])),
        ("101_wrong_den_562", js(F_PLB, ("unrestricted_variants", "primary_expect_le_0p001", "all_den"), [561, 647])),
        ("102_missing_min_asg", js(F_PLB, ("exhaustive_3072_placements", "minimizing_assignment"), {})),
        ("103_bad_hist_21", lambda b: mj(b, F_PLB, lambda o: (o["exhaustive_3072_placements"]["count_pair_histogram_21"].__setitem__("23/7", 3), o["exhaustive_3072_placements"]["count_pair_histogram_21"].__setitem__("30/0", 0)))),
        ("104_discovery_reuse", js(F_PLB, ("exhaustive_3072_placements", "all_num"), [27, 0])),
        ("105_obs_denom_995", js(F_PLB, ("observed_classification_table", "primary_37", "gaa_total_classified"), 995)),
        ("106_sum_place_min", js(F_SM, (T1, P3, "palsa_exhaustive_placement_bounds", "exhaustive_3072", "min_all_fraction"), "27/992")),
        ("107_place_scr_inf", lambda b: ((b / F_PS).write_bytes((b / F_PS).read_bytes().replace(b"round(float(min_all_f), 6)", b"float('inf')")), _remint_manifest(b))),
        # Gate 1 Rev 4 closed tamper-gap mutations (108..111)
        ("108_sum_3072_cnt", js(F_SM, (T1, P3, "palsa_exhaustive_placement_bounds", "exhaustive_3072", "n_assignments"), 1024)),
        ("109_sum_4denom", js(F_SM, (T1, P3, "palsa_exhaustive_placement_bounds", "four_denominators_at_minimizer", "full_fixed_background"), "27/992 vs 0/1,162 (bogus)")),
        ("110_src_7867_alt", js(F_PLB, ("source_log_verification_summary", "repeated_window_PPROT_1279992_341_342", "scans", "10:7867", "rank2", "expect"), "1.00E-09")),
        ("111_src_8017_tsv", js(F_PLB, ("source_log_verification_summary", "repeated_window_PPROT_1279992_341_342", "scans", "10:8017", "raw_ms2_centroid_status"), "exported_peak_tsv_on_disk")),
        # Rev 5 final scientific revision negative mutations (112..122)
        ("112_k3_thresh", js(F_PLB, ("denominator_k_threshold_ladder", "sharp_zero_reversal_threshold_k"), 2)),
        ("113_cap315_5chg", js(F_PLB, ("score_capped_printed_alternatives", "cap_0p315_reversal_breakdown", "n_changed_from_exported_top"), 7)),
        ("114_comet_absent", js(F_PLB, ("source_log_verification_summary", "comet_export_truncation", "why_07_22302_has_no_exported_alternative"), "E7 " + "failed " + "max_expect_keep=1.0")),
        ("115_iso9_prim26", js(F_SM, (T1, P3, "ms1_34s_envelopes", "exploratory_9_row_isotope_table", 0, "subset"), "all_detected_primary_26_vs_21")),
        ("116_iso12_dm2", js(F_SM, (T1, P3, "ms1_34s_envelopes", "post_12x_primary_dM2_mDa", "exact_p"), 0.5)),
        ("117_apex54_cnt", js(F_SM, (T1, P3, "ms1_34s_envelopes", "apex_ge_250k_all_categories"), 7)),
        ("118_14917_4inapp", js(F_TF, ("palsa_f07_14917_reverse_order", "probe_accounting_20ppm", "inapplicable_so3_on_sulfur_free_fragments"), 0)),
        ("119_dna_203span", mc(F_PL, "PPROT_0249225_ILEEAKEEK", "hits_q20_span", "10")),
        ("120_nist_10p91", js(F_SM, (T1, P3, "ms1_34s_envelopes", "nist_34S_vs_2x13C_fine_structure_mDa", "abs_neutral_mDa_5dp"), "2.50000")),
        ("121_paneld_pool", js(F_SM, (T1, "gtdb_r232_90genome_genomics", "pooled_whole_proteome_fractions_pct", "GAA_carrier"), 8.75)),
        ("122_infinite_str", js(F_PLB, ("zero_gag_ratio_label",), "Inf" + "inite")),
        # Gate 1 Rev 5 closed tamper-gap mutations (123..132)
        ("123_iso_p_swap_9row", js(F_SM, (T1, P3, "ms1_34s_envelopes", "exploratory_9_row_isotope_table", 4, "exact_p"), 0.001046)),
        ("124_iso_p_swap_ap250", js(F_SM, (T1, P3, "ms1_34s_envelopes", "apex_250k_only", "exact_p"), 0.001046)),
        ("125_iso_p_swap_comp", js(F_SM, (T1, P3, "ms1_34s_envelopes", "composite_above_nf", "exact_p"), 0.00055)),
        ("126_med50_r2_zero", js(F_SM, (T1, "flagship_fig5a_reconstruction", "min_x4_pct_3x_literal_median_50mz", "r_le_2"), 0.0)),
        ("127_med50_iv_lo", js(F_SM, (T1, "flagship_fig5a_reconstruction", "literal_median_3x_r4_exact_interval_x3", "lower_y6_exact"), "6339/10000")),
        ("128_med50_z0_x4", js(F_SM, (T1, "flagship_fig5a_reconstruction", "literal_median_3x_r4_zero_x4_assignment", "x4"), "1/10")),
        ("129_med50_bp_slk", js(F_SM, (T1, "flagship_fig5a_reconstruction", "literal_median_3x_r4_exact_boundary_point", "y6_slack_exact"), "-1/1000")),
        ("130_nist_signed", js(F_SM, (T1, P3, "ms1_34s_envelopes", "nist_34S_vs_2x13C_fine_structure_mDa", "signed_neutral_mDa"), -2.5)),
        ("131_sel_26_to_27", js(F_SM, (T1, P3, "ms1_34s_envelopes", "primary_37_to_26_selection", "selected_primary_rows"), 27)),
        ("132_14917_so3_id", js(F_TF, ("palsa_f07_14917_reverse_order", "probe_accounting_20ppm", "inapplicable_so3_probe_ids", 0), "E4:b4:minus_SO3")),
    ]

    passed, failed_cases = 0, []
    cli_smoke = {
        "01_missing_file", "15_med50_feas", "41_12352_mrg", "60_base_inf", "67_12352_y4_drop", "75_16combo_rr",
        "98_edited_alt_exp", "99_false_9094_3rd", "108_sum_3072_cnt", "110_src_7867_alt", "112_k3_thresh", "122_infinite_str",
        "123_iso_p_swap_9row", "126_med50_r2_zero", "130_nist_signed", "131_sel_26_to_27", "132_14917_so3_id",
    }
    with tempfile.TemporaryDirectory(prefix="cc4_r5_selftest_") as td:
        td_path = Path(td)
        for name, mut_fn in mutations:
            work = td_path / name
            for sub in ("inputs", "results", "baselines"):
                shutil.copytree(root / sub, work / sub)
            mut_fn(work)
            rejected = False
            try:
                run_all_checks(work)
            except (SystemExit, ValueError) as exc:
                rejected = not isinstance(exc, SystemExit) or exc.code not in (None, 0)
            if rejected and name in cli_smoke:
                proc = subprocess.run([sys.executable, "-I", "-O", str(script_path), "--root", str(work)], capture_output=True, text=True)
                rejected = proc.returncode != 0
            if rejected:
                passed += 1
            else:
                failed_cases.append(name)

    print(f"SELF_TEST_SUMMARY: {passed}/{len(mutations)} deliberate negative mutations rejected (python -I -O)")
    if failed_cases:
        raise SystemExit(f"SELF_TEST_FAILED: mutations unexpectedly passed: {failed_cases}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Standalone Rev 5 verifier for Claude Conjecture #4.")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent, help="Path to sanitized/ package root.")
    parser.add_argument("--self-test", action="store_true", help="Run 132 deliberate negative mutation tests.")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.self_test:
        run_all_checks(root)
        return run_self_test(root)
    run_all_checks(root)
    print("ALL_CHECKS_PASSED: Claude Conjecture #4 Rev 5 standalone verification succeeded (python -I -O, 0 errors).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
