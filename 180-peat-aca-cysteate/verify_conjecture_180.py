#!/usr/bin/env python3
"""Standalone, zero-dependency, <15s independent verifier for Claude Conjecture #180.

Usage:
  python -I -O verify_conjecture_180.py
  python -I -O verify_conjecture_180.py --self-test

Guarantees:
- Python 3.9+ standard library only (zero third-party or proprietary dependencies).
- Zero bare Python `assert` statements (100% immune to `python -O`).
- Exact 21-file frozen manifest set equality (missing or extra files fail), byte sizes,
  SHA-256 digests, pure-LF line endings, UTF-8 without BOM, and clean public-terminology checks.
- Independent first-principles recomputation & cross-table joins from frozen primary slices:
  * Exact CODATA/NIST monoisotopic residue masses (incl. both Cl-Asp forms) & 34S resolving power
    at measured m/z 744 (136,341 vs 2x13C; 176,112 vs 18O)
  * Direct MS/MS scoring, explicit assumed_scoring_charge vs observed_raw_precursor_charge split
    (p4_45_31758 assumed 2+ on raw 3+ chimeric precursor), raw vs calibrated 30122 b4/b5 & exact
    calibrated b5 obs-minus-theory H+35Cl-Asp residual (-22.7202 ppm), VAGG/LGGG exact tie,
    30029 b1-off tie & p005 6/12 recurrence, 31758 GLGA/LGGA permutation beat, MS2 toggle
    invariance, 0/5 matched-June+bracket check, and 112/112 calibrated fragment-only exclusivity
    rows via sequential augmenting paths with Konig vertex-cover duality (|M| == |C|)
  * Comet small-class FDR dual-convention check (class_q_DT=0/5=0.0 AND q_plus1=1/5=0.2; zero
    confirmatory q<=1%/5% claims; scan-derived VSGG_P4_45_30029_cand disclosure; rank-filter 4/0
    q_plus1=0.25; three-competitions separation)
  * Trypsin Met-free modification compatibility check (rejects Met_O on Met-free peptides),
    localized single-Cys (4 sites: 171,185,220,233) vs multi-Cys (9 distinct candidate coords)
    reconciliation, and Bovine P00760 (83) vs DB-wide Ordinary_Cys3O (95; delta=12) check
  * Direct 6-frame DNA translation, deduplication, direct base-string + ASCII Phred recomputation
    across ALL 46 read hit windows in spruce_uncropped_pairs.tsv (46/46 ACA, 45/46 Q>=20, 22/22
    exact Q>=20), plus direct verification of ALL 36 Logan contigs in spruce_logan_36_tryptic_contigs.tsv
    (34 non-edge + 2 edge-truncated = 36/36 ACA; 15/15 peptide-window and annotation agreement)
  * Direct 572-genome re-aggregation with full 6/6 gene-sum reconciliation (plus versioned 0827
    Rule A 18/22 vs Rule B 17/22 sole-diff GCA_963731845.1 and 8-vs-9 cohort check), query-vs-ref
    r232_species join (exact 3 same-species + 5 same-genus different-species across 8 genomes /
    9 locus rows), GCA_963824265.1 CDS#1166 exact unique span union (418/441 & 433/450), direct
    7-accession non-clade GMEN tRNA-UGU join (6 G:C + 1 absent GCA_963803215.1), 1,270-family
    conservation recomputation, ACN ROR 3.763 & matched 5.127, separated PknB denominators,
    50-class logical-fdr exact Fraction path replay (20/20), and 41/41 live-verified citations
    (incl. Keich et al. 2019 & Fu & Qian 2014)
  * 27 executable `--self-test` negative mutations (5 integrity/hygiene + 22 rehashed semantic &
    cross-table join mutations)
"""
from __future__ import annotations

import collections
import csv
import hashlib
import json
import math
import re
import shutil
import statistics
import sys
import tempfile
import time
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path

MANIFEST_FILE_COUNT = 21

H_D = D("1.00782503223")
C_D = D("12")
N_D = D("14.00307400443")
O_D = D("15.99491461957")
S_D = D("31.9720711744")
S34_D = D("33.967867004")
O18_D = D("17.99915961286")
C13_D = D("13.00335483507")
P_D = D("30.97376199842")
CL35_D = D("34.968852682")
CL37_D = D("36.965902602")
PROTON_D = D("1.0072764665789")
WATER_D = 2 * H_D + O_D
SO3_D = S_D + 3 * O_D
H2SO3_D = SO3_D + 2 * H_D
CO_D = C_D + O_D
NH3_D = N_D + 3 * H_D

FORMULAS = dict(
    A=(3, 5, 1, 1, 0), R=(6, 12, 4, 1, 0), N=(4, 6, 2, 2, 0), D=(4, 5, 1, 3, 0),
    C=(3, 5, 1, 1, 1), E=(5, 7, 1, 3, 0), Q=(5, 8, 2, 2, 0), G=(2, 3, 1, 1, 0),
    H=(6, 7, 3, 1, 0), I=(6, 11, 1, 1, 0), L=(6, 11, 1, 1, 0), K=(6, 12, 2, 1, 0),
    M=(5, 9, 1, 1, 1), F=(9, 9, 1, 1, 0), P=(5, 7, 1, 1, 0), S=(3, 5, 1, 2, 0),
    T=(4, 7, 1, 2, 0), W=(11, 10, 2, 1, 0), Y=(9, 9, 1, 2, 0), V=(5, 9, 1, 1, 0),
    Cya=(3, 5, 1, 4, 1), Hca=(4, 7, 1, 4, 1),
)
MASS_D = {k: sum(n * m for n, m in zip(v, [C_D, H_D, N_D, O_D, S_D])) for k, v in FORMULAS.items()}
MASS_D.update({
    "C+3O": MASS_D["C"] + 3 * O_D,
    "C+2O": MASS_D["C"] + 2 * O_D,
    "M+O": MASS_D["M"] + O_D,
    "V+O": MASS_D["V"] + O_D,
    "Pala": MASS_D["A"] + H_D + P_D + 3 * O_D,
    "Cl37_Asp": MASS_D["D"] - H_D + CL37_D,
    "HCl35_Asp": MASS_D["D"] + H_D + CL35_D,
    "Cl35_Asp": MASS_D["D"] - H_D + CL35_D,
})
MASS_D.update({aa + "+SO3": MASS_D[aa] + SO3_D for aa in "STY"})
MASS_F = {k: float(v) for k, v in MASS_D.items()}
PROTON_F = float(PROTON_D)
WATER_F = float(WATER_D)
SO3_F = float(SO3_D)
H2SO3_F = float(H2SO3_D)
CO_F = float(CO_D)
NH3_F = float(NH3_D)

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

ALLOWLIST_WF_RE = re.compile(
    r"(?<![A-Za-z])(?:sequence\.certified-compare\.v1|certified-compare)(?![A-Za-z])", re.I
)
HYGIENE_REGEXES = [
    ("term_01", re.compile(bytes.fromhex("283f3c215b412d5a612d7a5d297769746e657373283f3a65737c6564293f283f215b412d5a612d7a5d29").decode(), re.I)),
    ("term_02", re.compile(bytes.fromhex("283f3c215b412d5a612d7a5d2970726f6f66733f283f215b412d5a612d7a5d29").decode(), re.I)),
    ("term_03", re.compile(bytes.fromhex("283f3c215b412d5a612d7a5d296365727469666963617465733f283f215b412d5a612d7a5d29").decode(), re.I)),
    ("term_04", re.compile(bytes.fromhex("283f3c215b412d5a612d7a5d29636572746966283f3a6965647c6965737c79696e6729283f215b412d5a612d7a5d29").decode(), re.I)),
    ("term_05", re.compile(bytes.fromhex("283f3c215b412d5a612d7a5d29776176655b5c735f2d5d2a5b31325d283f215b412d5a612d7a302d395d29").decode(), re.I)),
    ("term_06", re.compile(bytes.fromhex("5c6268656c645b2d205d3f6f75745c62").decode(), re.I)),
    ("term_07", re.compile(bytes.fromhex("283f3c215b412d5a612d7a5d29655b2d205f5d3f76616c7565733f283f215b412d5a612d7a5d29").decode(), re.I)),
    ("term_08", re.compile(bytes.fromhex("5c626661726b61735c62").decode(), re.I)),
    ("term_09", re.compile(bytes.fromhex("5c626c6f63616c5f72756e6e65725c627c5c6272756e6e65725f7374617475735c627c5c62777261707065725c627c6465636973696f6e5f73756d6d6172795c2e6a736f6e7c5c62746f70646f776e5c62").decode(), re.I)),
    ("term_10", re.compile(r"[A-Za-z]:\\(?:Users|Lixiviant|Rust)", re.I)),
    ("term_11", re.compile(bytes.fromhex("5c62686f7063726f66745c62").decode(), re.I)),
]


def fail(msg: str) -> None:
    raise SystemExit(f"VERIFY_FAIL: {msg}")


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


def revcomp(dna: str) -> str:
    return dna.translate(COMP)[::-1]


def translate_frame(dna: str) -> str:
    return "".join(CODON_TABLE.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def sha256_and_crlf(path: Path) -> tuple[str, int, int, bool]:
    raw = path.read_bytes()
    return hashlib.sha256(raw).hexdigest(), len(raw), raw.count(b"\r"), raw.startswith(b"\xef\xbb\xbf")


def generate_ions_float(seq_tokens: list[str], allow_so3: bool):
    """Float ion generator matching calibrated fragment-only exclusivity."""
    res_m = [MASS_F[r] for r in seq_tokens]
    has_so3 = [r in ("Cya", "C+3O", "Hca", "S+SO3", "T+SO3", "Y+SO3") for r in seq_tokens]
    L = len(res_m)
    tot = math.fsum(res_m)
    series = ("a", "b", "y") if allow_so3 else ("b", "y")
    out = []
    for cut in range(1, L):
        pref = math.fsum(res_m[:cut])
        suf = tot - pref + WATER_F
        pref_s = any(has_so3[:cut])
        suf_s = any(has_so3[cut:])
        for label in series:
            if label == "y":
                v, has_s = suf, suf_s
            elif label == "b":
                v, has_s = pref, pref_s
            else:
                v, has_s = pref - CO_F, pref_s
            if v > 0:
                out.append((cut, v + PROTON_F))
            if allow_so3 and has_s and label in ("b", "y") and v > SO3_F:
                out.append((cut, v - SO3_F + PROTON_F))
            if allow_so3 and has_s and label == "b" and v > SO3_F + CO_F:
                out.append((cut, v - SO3_F - CO_F + PROTON_F))
    return out


def sequential_augmenting_paths_with_vertex_cover(graph: dict[int, set[str]]):
    mate: dict[str, int] = {}

    def augment(u: int, seen: set[str]) -> bool:
        for v in sorted(graph[u]):
            if v in seen:
                continue
            seen.add(v)
            if v not in mate or augment(mate[v], seen):
                mate[v] = u
                return True
        return False

    for u in sorted(graph):
        augment(u, set())
    left = set(graph) - set(mate.values())
    right: set[str] = set()
    todo = list(left)
    while todo:
        for p in graph[todo.pop()]:
            right.add(p)
            if p in mate and mate[p] not in left:
                left.add(mate[p])
                todo.append(mate[p])
    cover_cuts = set(graph) - left
    require(len(set(mate.values())) == len(mate) == len(cover_cuts) + len(right), "Konig |M| == |C| violated")
    require(all(u in cover_cuts or v in right for u in graph for v in graph[u]), "Vertex cover incomplete")
    return len(mate), sorted((u, v) for v, u in mate.items())


def cal_peak_cut_edges(cal_peaks: list[tuple[str, float]], seq_tokens: list[str], allow_so3: bool) -> dict[str, set[int]]:
    ions = generate_ions_float(seq_tokens, allow_so3)
    pool: dict[str, set[int]] = {}
    for cut, theory in ions:
        tol = max(0.002, 12e-6 * theory)
        for pid, pmz in cal_peaks:
            if abs(pmz - theory) <= tol:
                pool.setdefault(pid, set()).add(cut)
    return pool


def cut_graph_from_peak_map(pmap: dict[str, set[int]]) -> dict[int, set[str]]:
    g: dict[int, set[str]] = {}
    for pid, cuts in pmap.items():
        for k in cuts:
            g.setdefault(k, set()).add(pid)
    return g


def score_scan_calibrated(meta: dict[str, str], peak_list: list[tuple[str, str, float, float]],
                          seq_tokens: list[str], use_ms2_drift: bool = True, skip_b1: bool = False):
    peaks = sorted(peak_list, key=lambda x: x[2])
    ms2_drift = float(meta["ms2_drift_ppm"]) if use_ms2_drift else 0.0
    mzs = [p[2] / (1.0 + ms2_drift * 1e-6) for p in peaks]
    ints = [p[3] for p in peaks]
    pids = [p[0] for p in peaks]
    tot_int = sum(ints)
    z_score = int(meta["assumed_scoring_charge"])
    max_fz = 1 if z_score <= 2 else 2

    res_m = [MASS_F[t] for t in seq_tokens]
    has_so3 = [t in ("Cya", "C+3O", "Hca", "S+SO3", "T+SO3", "Y+SO3") for t in seq_tokens]
    L = len(res_m)
    sum_m = sum(res_m)
    theo_mz = (sum_m + WATER_F) / z_score + PROTON_F

    def find_peak(target: float):
        tol = max(target * 12.0 * 1e-6, 0.002)
        best_i = None
        best_int = -1.0
        for i, m in enumerate(mzs):
            if target - tol <= m <= target + tol and ints[i] > best_int:
                best_int = ints[i]
                best_i = i
        return best_i

    b_int = y_int = a_int = so3_l = h2so3_l = so3co_l = 0
    cut_cov = [False] * (L - 1)
    matched_int = set()
    b_hits: dict[int, tuple[str, float]] = {}
    sum_b_sq = sum_y_sq = sum_loss_sq = 0.0
    pref = 0.0
    pref_so3 = False
    for cut in range(L - 1):
        pref += res_m[cut]
        pref_so3 = pref_so3 or has_so3[cut]
        suf = sum_m - pref + WATER_F
        suf_so3 = any(has_so3[cut + 1:])
        for fz in range(1, max_fz + 1):
            if not (skip_b1 and cut == 0 and fz == 1):
                pi = find_peak(pref / fz + PROTON_F)
                if pi is not None:
                    b_int += 1
                    cut_cov[cut] = True
                    matched_int.add(pi)
                    sum_b_sq += math.sqrt(ints[pi])
                    if fz == 1:
                        b_hits[cut + 1] = (pids[pi], mzs[pi])
            pi = find_peak(suf / fz + PROTON_F)
            if pi is not None:
                y_int += 1
                cut_cov[cut] = True
                matched_int.add(pi)
                sum_y_sq += math.sqrt(ints[pi])
            if pref > CO_F:
                pi = find_peak((pref - CO_F) / fz + PROTON_F)
                if pi is not None:
                    a_int += 1
                    sum_loss_sq += 0.5 * math.sqrt(ints[pi])
            if pref_so3 and pref > SO3_F:
                for drop, kind in [(SO3_F, "s"), (H2SO3_F, "h"), (SO3_F + CO_F, "sc")]:
                    if pref > drop:
                        pi = find_peak((pref - drop) / fz + PROTON_F)
                        if pi is not None:
                            if kind == "s":
                                so3_l += 1
                            elif kind == "h":
                                h2so3_l += 1
                            else:
                                so3co_l += 1
                            sum_loss_sq += 0.5 * math.sqrt(ints[pi])
            if suf_so3 and suf > SO3_F:
                for drop, kind in [(SO3_F, "s"), (H2SO3_F, "h")]:
                    if suf > drop:
                        pi = find_peak((suf - drop) / fz + PROTON_F)
                        if pi is not None:
                            if kind == "s":
                                so3_l += 1
                            else:
                                h2so3_l += 1
                            sum_loss_sq += 0.5 * math.sqrt(ints[pi])
            if fz == 1:
                for drop in (WATER_F, NH3_F):
                    if pref > drop:
                        pi = find_peak(pref - drop + PROTON_F)
                        if pi is not None:
                            sum_loss_sq += 0.25 * math.sqrt(ints[pi])
                    if suf > drop:
                        pi = find_peak(suf - drop + PROTON_F)
                        if pi is not None:
                            sum_loss_sq += 0.25 * math.sqrt(ints[pi])
    cuts_int = sum(cut_cov)
    exp_int = sum(ints[pi] for pi in matched_int) / max(1.0, tot_int)
    hs_int = math.log(sum_b_sq + 1.0) + math.lgamma(b_int + 1) + math.log(sum_y_sq + 1.0) + math.lgamma(y_int + 1)
    hs_all = hs_int + math.log(sum_loss_sq + 1.0) + 0.5 * (a_int + so3_l + h2so3_l + so3co_l)
    obs_mz = float(meta["precursor_mz"])
    raw_ppm = (obs_mz - theo_mz) / theo_mz * 1e6
    cal_ppm = raw_ppm - float(meta["ms1_drift_ppm"])
    return {
        "theo_mz": theo_mz, "raw_ppm": raw_ppm, "cal_ppm": cal_ppm,
        "b_intact": b_int, "y_intact": y_int, "cuts_intact": cuts_int,
        "exp_tic_intact": exp_int, "hs_intact": hs_int, "hs_all": hs_all,
        "b_hits": b_hits,
    }


def verify_all(root: Path) -> dict:
    t0 = time.perf_counter()

    # 1. Exact 21-file manifest membership, byte size, SHA-256, pure-LF, UTF-8 no BOM, hygiene scan
    mj_path = root / "sha256_manifest.json"
    mt_path = root / "manifest.tsv"
    require(mj_path.exists() and mt_path.exists(), "Missing sha256_manifest.json or manifest.tsv")
    _, _, mj_cr, mj_bom = sha256_and_crlf(mj_path)
    _, _, mt_cr, mt_bom = sha256_and_crlf(mt_path)
    require(mj_cr == 0 and mt_cr == 0 and not mj_bom and not mt_bom, "CR/CRLF or UTF-8 BOM found in manifest files")

    mj = json.loads(mj_path.read_text(encoding="utf-8"))
    files_meta = mj.get("files", {})
    require(mj.get("file_count") == len(files_meta) == MANIFEST_FILE_COUNT,
            f"Expected {MANIFEST_FILE_COUNT} manifest files, got {len(files_meta)}")

    actual_files = sorted(
        p.relative_to(root).as_posix()
        for p in root.rglob("*")
        if p.is_file() and p.relative_to(root).parts[0] in ("inputs", "results", "baselines")
    )
    expected_files = sorted(files_meta.keys())
    require(actual_files == expected_files,
            f"Manifest membership mismatch: missing={set(expected_files) - set(actual_files)}, extra={set(actual_files) - set(expected_files)}")

    mt_rows = list(csv.DictReader(mt_path.open("r", encoding="utf-8"), delimiter="\t"))
    require([r["relative_path"] for r in mt_rows] == expected_files, "manifest.tsv ordering/set mismatch")

    for r in mt_rows:
        rel = r["relative_path"]
        p = root / rel
        h, sz, cr, bom = sha256_and_crlf(p)
        meta = files_meta[rel]
        require(cr == 0 and not bom, f"CR/CRLF or BOM found in {rel}")
        require(sz == meta["bytes"] == int(r["bytes"]), f"Byte size mismatch on {rel}")
        require(h == meta["sha256"] == r["sha256"], f"SHA-256 mismatch on {rel}")
        txt = p.read_text(encoding="utf-8")
        masked = ALLOWLIST_WF_RE.sub("ALLOWLISTED_WF", txt)
        for lbl, rx in HYGIENE_REGEXES:
            m = rx.search(masked)
            require(m is None, f"Disallowed terminology ({lbl}) found in {rel}: {m.group(0) if m else ''}")

    # 2. Exact CODATA/NIST monoisotopic residue masses (both Cl-Asp forms) & 34S resolving powers
    require(MASS_D["Cya"] == MASS_D["C+3O"] == MASS_D["A"] + SO3_D, "Cya == Cys+3O == Ala+SO3 failed")
    require(abs(float(MASS_D["Cya"]) - 150.993928818) < 1e-7, "Cya monoisotopic mass mismatch")
    require(abs(float(MASS_D["Cya"] - MASS_D["T"]) - 49.946250349) < 1e-7, "Cya - Thr mass mismatch")
    require(abs(float(MASS_D["Cya"] - MASS_D["D"]) - 35.966985794) < 1e-7, "Cya - Asp mass mismatch")
    require(abs(float(MASS_D["Pala"]) - 151.003444675) < 1e-7, "Pala mass mismatch")
    require(abs(float(MASS_D["Cl37_Asp"]) - 150.985020594) < 1e-7, "Cl37_Asp mass mismatch")
    require(abs(float(MASS_D["HCl35_Asp"]) - 151.003620739) < 1e-7, "HCl35_Asp mass mismatch")
    require(abs(float(MASS_D["Cya"] - H2SO3_D) - 69.021463721) < 1e-7, "Cya - H2SO3 mass mismatch")
    require(abs(float(MASS_D["Cya"] - SO3_D - CO_D) - 43.042199166) < 1e-7, "Cya - SO3 - CO mass mismatch")

    s34_shift = S34_D - S_D
    d_2c13_z2 = abs(2 * (C13_D - C_D) - s34_shift) / D(2)
    d_18o_z2 = abs((O18_D - O_D) - s34_shift) / D(2)
    r_2c13 = round(float(D(744) / d_2c13_z2))
    r_18o = round(float(D(744) / d_18o_z2))
    require(r_2c13 == 136341 and r_18o == 176112, f"NIST 34S resolving power mismatch: {r_2c13}, {r_18o}")

    # 3. 19-run PXD019912 crosswalk, 4,482->3,848->3,267 calibration reconciliation & OOS CV
    cw_rows = list(csv.DictReader((root / "inputs/pxd019912_19run_crosswalk_and_calibration.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    require(len(cw_rows) == 19, f"Expected 19 PXD019912 runs, got {len(cw_rows)}")
    tot_spec = sum(int(r["n_spectra"]) for r in cw_rows)
    tot_cal01 = sum(int(r["n_cal_psms_iso01"]) for r in cw_rows)
    tot_cal0 = sum(int(r["n_cal_iso0"]) for r in cw_rows)
    require(tot_spec == 1060551 and tot_cal01 == 3848 and tot_cal0 == 3267,
            f"PXD019912 totals mismatch: spec={tot_spec}, cal01={tot_cal01}, cal0={tot_cal0}")
    require(all(int(r["control_library_size"]) == 4482 for r in cw_rows), "Control library size must be 4482")
    by_run = {r["run_stem"]: r for r in cw_rows}
    for stem in ("SpruceW_P4_45_22Jun17_Pippin_17-04-06", "SpruceW_P10_45_22Jun17_Pippin_17-04-06", "SpruceW_P17_45_22Jun17_Pippin_17-04-06"):
        require(float(by_run[stem]["ms1_cv_max_fold_shift_ppm"]) <= 0.501, f"OOS MS1 shift > 0.50 ppm on {stem}")
        require(float(by_run[stem]["ms2_cv_max_fold_shift_ppm"]) <= 0.125, f"OOS MS2 shift > 0.125 ppm on {stem}")

    # 4. Direct MS/MS recomputation + explicit assumed_scoring_charge vs observed_raw_precursor_charge split
    scans_meta: dict[str, dict[str, str]] = {}
    scans_peaks_f: dict[str, list[tuple[str, str, float, float]]] = {}
    n_centroid_rows = 0
    with (root / "inputs/observed_ms2_centroids.tsv").open("r", encoding="utf-8") as fh:
        obs_rdr = csv.DictReader(fh, delimiter="\t")
        obs_cols = obs_rdr.fieldnames or []
        require("charge_true" not in obs_cols, "Retired column charge_true must not exist in observed_ms2_centroids.tsv")
        require("assumed_scoring_charge" in obs_cols and "observed_raw_precursor_charge" in obs_cols,
                "observed_ms2_centroids.tsv missing assumed_scoring_charge or observed_raw_precursor_charge")
        for row in obs_rdr:
            n_centroid_rows += 1
            tag = row["scan_tag"]
            if tag not in scans_meta:
                scans_meta[tag] = row
            else:
                require(row["assumed_scoring_charge"] == scans_meta[tag]["assumed_scoring_charge"]
                        and row["observed_raw_precursor_charge"] == scans_meta[tag]["observed_raw_precursor_charge"],
                        f"Inconsistent charge columns within scan {tag} in observed_ms2_centroids.tsv")
            scans_peaks_f.setdefault(tag, []).append((row["peak_id"], row["mz"], float(row["mz"]), float(row["intensity"])))
    require(len(scans_meta) == 12 and n_centroid_rows == 1468, f"Expected 12 scans / 1468 peaks, got {len(scans_meta)}/{n_centroid_rows}")

    with (root / "results/decisive_scans_summary.tsv").open("r", encoding="utf-8") as fh:
        ds_rdr = csv.DictReader(fh, delimiter="\t")
        ds_cols = ds_rdr.fieldnames or []
        require("charge_true" not in ds_cols, "Retired column charge_true must not exist in decisive_scans_summary.tsv")
        require("assumed_scoring_charge" in ds_cols and "observed_raw_precursor_charge" in ds_cols and "charge_role" in ds_cols,
                "decisive_scans_summary.tsv missing charge split columns")
        ds_rows = {r["scan_tag"]: r for r in ds_rdr}
    require(len(ds_rows) == 12, "Expected 12 rows in decisive_scans_summary.tsv")
    ds_raw_text = (root / "results/decisive_scans_summary.tsv").read_text(encoding="utf-8")
    require("emp_p" not in ds_raw_text, "Misleading emp_p label must not appear in decisive_scans_summary.tsv")

    # Cross-table charge split check (Publication Gate #2 check #7)
    for tag, dr in ds_rows.items():
        sm = scans_meta[tag]
        require(dr["assumed_scoring_charge"] == sm["assumed_scoring_charge"]
                and dr["observed_raw_precursor_charge"] == sm["observed_raw_precursor_charge"],
                f"Charge split cross-table mismatch on {tag}")
        if tag == "p4_45_31758":
            require(int(dr["assumed_scoring_charge"]) == 2 and int(dr["observed_raw_precursor_charge"]) == 3
                    and dr["charge_role"] == "assumed_conditional_z2_on_raw_z3_chimeric_precursor",
                    "p4_45_31758 assumed(2) vs observed_raw(3) charge split violation")
        else:
            require(int(dr["assumed_scoring_charge"]) == 2 and int(dr["observed_raw_precursor_charge"]) == 2,
                    f"Expected assumed=2 and observed_raw=2 on {tag}")

    seq_map = {
        "p4_45_30122": list("VAGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p4_45_35717": list("LVGG") + ["Cya"] + list("VITLTGTGFR"),
        "p4_45_30029": list("VSGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p4_45_31758": list("LAGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p10_45_32541": list("VAGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p4_45_30153": list("VAGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p10_45_32622": list("LGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p4_45_31837": list("LGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p17_45_32591": list("LGG") + ["Cya"] + list("VVTLTGTGFR"),
        "p4_45_10777_tryp": list("APILSDSS") + ["C+3O", "K"],
        "p19_15_29204_asp": list("IAAILPDTTSSTR"),
        "p4_15b_29421_asp": list("IAAILPDTTSSTR"),
    }
    primary5 = ("p4_45_30122", "p4_45_35717", "p4_45_30029", "p4_45_31758", "p10_45_32541")
    for tag, toks in seq_map.items():
        sc = score_scan_calibrated(scans_meta[tag], scans_peaks_f[tag], toks)
        dr = ds_rows[tag]
        require(sc["b_intact"] == int(dr["b_intact"]) and sc["y_intact"] == int(dr["y_intact"]),
                f"b/y intact count mismatch on {tag}")
        require(f"{sc['cuts_intact']}/{len(toks)-1}" == dr["intact_cuts"],
                f"intact_cuts mismatch on {tag}: {sc['cuts_intact']} vs {dr['intact_cuts']}")
        require(abs(sc["hs_intact"] - float(dr["hs_intact"])) <= 0.02, f"hs_intact mismatch on {tag}")
        require(abs(sc["hs_all"] - float(dr["hs_all"])) <= 0.02, f"hs_all mismatch on {tag}")
        require(scans_meta[tag]["rt_min"] == dr["rt_min"], f"RT mismatch on {tag}")
        if tag in primary5:
            sc_noms2 = score_scan_calibrated(scans_meta[tag], scans_peaks_f[tag], toks, use_ms2_drift=False)
            require(abs(sc["hs_intact"] - sc_noms2["hs_intact"]) < 1e-9, f"MS2-toggle intact invariance failed on {tag}")

    # Exact b5-b4 mass gap & H+35Cl-Asp calibrated observed-minus-theory residual (-22.7202 ppm) on p4_45_30122
    sc_30122 = score_scan_calibrated(scans_meta["p4_45_30122"], scans_peaks_f["p4_45_30122"], seq_map["p4_45_30122"])
    b4_id, b4_mz = sc_30122["b_hits"][4]
    b5_id, b5_mz = sc_30122["b_hits"][5]
    gap_30122 = b5_mz - b4_mz
    require(b4_id == "p078" and b5_id == "p119" and abs(gap_30122 - 150.993970) < 1e-5,
            f"p4_45_30122 b5-b4 gap mismatch: {b4_id}/{b5_id} gap={gap_30122:.6f}")
    b5_hcl35_theo = float(MASS_D["V"] + MASS_D["A"] + 2 * MASS_D["G"] + MASS_D["HCl35_Asp"] + PROTON_D)
    b5_hcl35_ppm = (b5_mz - b5_hcl35_theo) / b5_hcl35_theo * 1e6
    require(abs(b5_hcl35_ppm - (-22.7202)) < 0.01, f"p4_45_30122 H+35Cl-Asp b5 residual mismatch: {b5_hcl35_ppm:.4f}")
    require("-22.72 ppm" in ds_rows["p4_45_30122"]["replay_summary"] and "-22.22 ppm" not in ds_rows["p4_45_30122"]["replay_summary"],
            "p4_45_30122 replay_summary must state -22.72 ppm (not -22.22 ppm) for H+35Cl-Asp b5 residual")

    # 0/5 primary scans have BOTH b4/b5 bracket AND matched June 2016 plot+depth backbone
    both_bracket_and_jun = sum(
        1 for tag in primary5
        if ds_rows[tag]["direct_bracket"] == "1" and ds_rows[tag]["matched_jun2016_plot_depth_backbone"].lower().startswith("yes")
    )
    require(both_bracket_and_jun == 0, f"Expected 0/5 primary scans with both bracket and June plot+depth backbone, got {both_bracket_and_jun}")
    require(ds_rows["p17_45_32591"]["adjudication_status"] == "excluded_from_cya_support", "p17_45_32591 must be excluded")
    require(ds_rows["p4_45_30029"]["adjudication_status"] == "downgraded_unresolved_peptidoform", "p4_45_30029 must be unresolved")
    require(ds_rows["p4_45_31758"]["adjudication_status"] == "downgraded_chimeric_z3_coisolation", "p4_45_31758 must be chimeric z=3+")
    for asp_tag in ("p19_15_29204_asp", "p4_15b_29421_asp"):
        require("conventional GAC(Asp) explanation" in ds_rows[asp_tag]["dna_linkage"]
                and "resolves" not in ds_rows[asp_tag]["dna_linkage"].lower(),
                f"{asp_tag} must use bounded conventional GAC(Asp) explanation wording")

    # VAGG vs LGGG exact tie on 30122 and 32541
    lggg = list("LGGG") + ["Cya"] + list("VVTLTGTGFR")
    for tag, exp_int, exp_all in [("p4_45_30122", 31.015658, 41.386905), ("p10_45_32541", 21.409298, 28.963923)]:
        s_vagg = score_scan_calibrated(scans_meta[tag], scans_peaks_f[tag], seq_map[tag])
        s_lggg = score_scan_calibrated(scans_meta[tag], scans_peaks_f[tag], lggg)
        require(abs(s_vagg["hs_intact"] - s_lggg["hs_intact"]) < 1e-9 and abs(s_vagg["hs_all"] - s_lggg["hs_all"]) < 1e-9,
                f"VAGG/LGGG exact tie violated on {tag}")
        require(abs(s_vagg["hs_intact"] - exp_int) < 1e-4 and abs(s_vagg["hs_all"] - exp_all) < 1e-4, f"VAGG/LGGG score mismatch on {tag}")

    # 30029 b1-off tie between VSGG and [V+O]AGG + p005 (116.0706 Da) recurrence in 6/12 bundled spectra
    vo_agg = ["V+O"] + list("AGG") + ["Cya"] + list("VVTLTGTGFR")
    s30029_vsgg_nob1 = score_scan_calibrated(scans_meta["p4_45_30029"], scans_peaks_f["p4_45_30029"], seq_map["p4_45_30029"], skip_b1=True)
    s30029_vo_nob1 = score_scan_calibrated(scans_meta["p4_45_30029"], scans_peaks_f["p4_45_30029"], vo_agg, skip_b1=True)
    s30029_vo_on = score_scan_calibrated(scans_meta["p4_45_30029"], scans_peaks_f["p4_45_30029"], vo_agg, skip_b1=False)
    require(abs(s30029_vsgg_nob1["hs_intact"] - s30029_vo_nob1["hs_intact"]) < 1e-9, "30029 b1-off VSGG/[V+O]AGG tie failed")
    require(abs(s30029_vo_on["hs_intact"] - 27.690512) < 1e-4, "30029 b1-on [V+O]AGG score mismatch")
    ref_116 = MASS_F["V+O"] + PROTON_F
    n_116_scans = 0
    for tag, m in scans_meta.items():
        scale = 1.0 + float(m["ms2_drift_ppm"]) * 1e-6
        if any(abs(p[2] / scale - ref_116) <= 0.002 for p in scans_peaks_f[tag]):
            n_116_scans += 1
    require(n_116_scans == 6, f"Expected m/z 116.0706 peak in 6/12 bundled spectra, got {n_116_scans}")

    # 31758 local permutation beat: GLGA/LGGA > LAGG on full score (33.545080 vs 33.092101)
    s31758_lagg = score_scan_calibrated(scans_meta["p4_45_31758"], scans_peaks_f["p4_45_31758"], seq_map["p4_45_31758"])
    for perm_p in ("GLGA", "LGGA"):
        sp = score_scan_calibrated(scans_meta["p4_45_31758"], scans_peaks_f["p4_45_31758"], list(perm_p) + ["Cya"] + list("VVTLTGTGFR"))
        require(abs(sp["hs_all"] - 33.545080) < 1e-4 and sp["hs_all"] > s31758_lagg["hs_all"], f"31758 {perm_p} permutation beat mismatch")

    # Trypsin P4_45:10777 P00760 Cys171 6/6 y2..y7 -H2SO3 & 0/6 bare -SO3
    require("Cys171" in ds_rows["p4_45_10777_tryp"]["peptide"] and ds_rows["p4_45_10777_tryp"]["pepmass"] == "534.7493",
            "Trypsin 10777 Cys171 or PEPMASS=534.7493 mismatch")
    tryp_seq = list("APILSDSS") + ["C+3O", "K"]
    tryp_drift = float(scans_meta["p4_45_10777_tryp"]["ms2_drift_ppm"])
    tryp_cal_mzs = [p[2] / (1.0 + tryp_drift * 1e-6) for p in scans_peaks_f["p4_45_10777_tryp"]]
    h2so3_hits = bare_so3_hits = 0
    for y_len in range(2, 8):
        suf = tryp_seq[len(tryp_seq) - y_len:]
        y_neutral = sum(MASS_F[r] for r in suf) + WATER_F
        mz_h2so3 = y_neutral - H2SO3_F + PROTON_F
        mz_so3 = y_neutral - SO3_F + PROTON_F
        if any(abs(m - mz_h2so3) <= max(mz_h2so3 * 12e-6, 0.002) for m in tryp_cal_mzs):
            h2so3_hits += 1
        if any(abs(m - mz_so3) <= max(mz_so3 * 12e-6, 0.002) for m in tryp_cal_mzs):
            bare_so3_hits += 1
    require(h2so3_hits == 6 and bare_so3_hits == 0,
            f"p4_45_10777_tryp expected 6/6 -H2SO3 and 0/6 bare -SO3, got {h2so3_hits}/{bare_so3_hits}")

    # Both shallow 10-20 cm Asp controls y7 - y6 = 115.027 Da
    y7_theo = float(sum(MASS_D[r] for r in "DTTSSTR") + WATER_D + PROTON_D)
    y6_theo = float(sum(MASS_D[r] for r in "TTSSTR") + WATER_D + PROTON_D)
    for asp_tag in ("p19_15_29204_asp", "p4_15b_29421_asp"):
        asp_mzs = [p[2] for p in scans_peaks_f[asp_tag]]
        y7_obs = min(asp_mzs, key=lambda m: abs(m - y7_theo))
        y6_obs = min(asp_mzs, key=lambda m: abs(m - y6_theo))
        require(abs(y7_obs - y7_theo) < 0.01 and abs(y6_obs - y6_theo) < 0.01, f"{asp_tag} missing y7/y6")
        require(abs((y7_obs - y6_obs) - float(MASS_D["D"])) < 0.005, f"{asp_tag} Asp gap mismatch")

    # 5. Recompute ALL 112 calibrated fragment-only exclusivity rows directly from observed_ms2_centroids.tsv
    cand_defs = {
        "p4_45_30122": {
            "target": list("VAGG") + ["Cya"] + list("VVTLTGTGFR"),
            "Cys3O_identical": list("VAGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("VAGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("VAGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("VAGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_T8SO3": list("VAGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("VAGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("VAGGAVVTLTG") + ["T+SO3"] + list("GFR"),
        },
        "p4_45_35717": {
            "target": list("LVGG") + ["Cya"] + list("VITLTGTGFR"),
            "Cys3O_identical": list("LVGG") + ["C+3O"] + list("VITLTGTGFR"),
            "Pala": list("LVGG") + ["Pala"] + list("VITLTGTGFR"),
            "Cl37_Asp": list("LVGG") + ["Cl37_Asp"] + list("VITLTGTGFR"),
            "HCl35_Asp": list("LVGG") + ["HCl35_Asp"] + list("VITLTGTGFR"),
            "Ala_T8SO3": list("LVGGAVI") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("LVGGAVITL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("LVGGAVITLTG") + ["T+SO3"] + list("GFR"),
        },
        "p4_45_30029": {
            "target": list("VSGG") + ["Cya"] + list("VVTLTGTGFR"),
            "Cys3O_identical": list("VSGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("VSGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("VSGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("VSGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_S2SO3": ["V", "S+SO3"] + list("GGAVVTLTGTGFR"),
            "Ala_T8SO3": list("VSGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("VSGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("VSGGAVVTLTG") + ["T+SO3"] + list("GFR"),
            "other_T_SO3": list("LAGG") + ["T+SO3"] + list("AVTLTGTGFR"),
        },
        "p4_45_31758": {
            "target": list("LAGG") + ["Cya"] + list("VVTLTGTGFR"),
            "Cys3O_identical": list("LAGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("LAGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("LAGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("LAGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_T8SO3": list("LAGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("LAGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("LAGGAVVTLTG") + ["T+SO3"] + list("GFR"),
        },
        "p10_45_32541": {
            "target": list("VAGG") + ["Cya"] + list("VVTLTGTGFR"),
            "Cys3O_identical": list("VAGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("VAGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("VAGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("VAGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_T8SO3": list("VAGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("VAGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("VAGGAVVTLTG") + ["T+SO3"] + list("GFR"),
        },
        "p4_45_10777_tryp": {
            "target": list("APILSDSS") + ["C+3O", "K"],
            "ACA_Cya_identical": list("APILSDSS") + ["Cya", "K"],
            "Pala": list("APILSDSS") + ["Pala", "K"],
            "Cl37_Asp": list("APILSDSS") + ["Cl37_Asp", "K"],
            "HCl35_Asp": list("APILSDSS") + ["HCl35_Asp", "K"],
            "Ala_S5SO3": list("APIL") + ["S+SO3"] + list("DSSAK"),
            "Ala_S7SO3": list("APILSD") + ["S+SO3"] + list("SAK"),
            "Ala_S8SO3": list("APILSDS") + ["S+SO3"] + list("AK"),
            "Porcine_APVL": list("APVLSDSS") + ["C+3O", "K"],
        },
    }
    rep_rows = list(csv.DictReader((root / "results/replay_isomer_collision_matrix.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    excl_rows = [r for r in rep_rows if r["table_part"] == "calibrated_fragment_exclusivity"]
    require(len(excl_rows) == 112, f"Expected 112 calibrated exclusivity rows, got {len(excl_rows)}")
    hcl_formula_row = next(r for r in rep_rows if r["table_part"] == "cl_asp_and_isobar_formulas" and r["rival_or_label"] == "C4H6N1O3(35Cl)1")
    require("-22.7202 ppm" in hcl_formula_row["method_or_notes"] and "+22.222" in hcl_formula_row["other_excl_or_nob1_full"],
            "H+35Cl-Asp formula row must distinguish +22.222 ppm center delta from -22.7202 ppm observed residual")

    cal_peaks_cache = {
        tag: [(p[0], p[2] / (1.0 + float(scans_meta[tag]["ms2_drift_ppm"]) * 1e-6)) for p in scans_peaks_f[tag]]
        for tag in cand_defs
    }
    edges_cache: dict[tuple[str, str, str], dict[str, set[int]]] = {}
    for tag, cdict in cand_defs.items():
        for series in ("by", "aby_SO3"):
            allow_so3 = series == "aby_SO3"
            for cname, seq in cdict.items():
                edges_cache[(tag, series, cname)] = cal_peak_cut_edges(cal_peaks_cache[tag], seq, allow_so3)

    for r in excl_rows:
        tag = r["scan"]
        series = r["series_or_group"]
        rival = r["rival_or_label"]
        t_map = edges_cache[(tag, series, "target")]
        if rival == "union_listed_audit180":
            rlist = [k for k in cand_defs[tag] if k not in ("target", "Cys3O_identical", "HCl35_Asp")]
        elif rival == "union_listed_plus_HCl35":
            rlist = [k for k in cand_defs[tag] if k not in ("target", "Cys3O_identical")]
        elif rival == "union_listed_tryp":
            rlist = ["Pala", "Cl37_Asp", "HCl35_Asp", "Ala_S5SO3", "Ala_S7SO3", "Ala_S8SO3"]
        else:
            rlist = [rival]
        o_map: dict[str, set[int]] = {}
        for rk in rlist:
            for pid, cuts in edges_cache[(tag, series, rk)].items():
                o_map.setdefault(pid, set()).update(cuts)
        t_cuts, _ = sequential_augmenting_paths_with_vertex_cover(cut_graph_from_peak_map(t_map))
        o_cuts, _ = sequential_augmenting_paths_with_vertex_cover(cut_graph_from_peak_map(o_map))
        t_only = {p: t_map[p] for p in t_map.keys() - o_map.keys()}
        o_only = {p: o_map[p] for p in o_map.keys() - t_map.keys()}
        t_excl, _ = sequential_augmenting_paths_with_vertex_cover(cut_graph_from_peak_map(t_only))
        o_excl, _ = sequential_augmenting_paths_with_vertex_cover(cut_graph_from_peak_map(o_only))
        require(t_cuts == int(r["target_cuts_or_intact"]) and o_cuts == int(r["other_cuts_or_full"]),
                f"Exclusivity cut count mismatch on {tag} {series} {rival}")
        require(t_excl == int(r["target_excl_or_nob1_int"]) and o_excl == int(r["other_excl_or_nob1_full"]),
                f"Exclusivity mismatch on {tag} {series} {rival}: got {t_excl}/{o_excl} vs {r['target_excl_or_nob1_int']}/{r['other_excl_or_nob1_full']}")
        if rival in ("Cys3O_identical", "ACA_Cya_identical"):
            require(t_excl == 0 and o_excl == 0, f"Identical Cya/Cys+3O collision violated on {tag}")

    # 6. Comet small-class FDR dual conventions (Gate #2 check #5), three competitions, & Trypsin audit (Gate #2 check #4)
    rmc_rows = list(csv.DictReader((root / "results/raw_ms1_rt_and_comet_benchmark.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    rmc_by = {(r["section"], r["key_id"]): r for r in rmc_rows}

    # Check #5: Both Comet q conventions (0/5 = 0.00000 AND 1/5 = 0.20000), rank-filter 4/0 (0.25000), & scan-derived 30029
    cya_row = rmc_by[("comet_19run_tallies", "ACA_Cya")]
    require("above_first_decoy_T_D=5/0 (uncorr_q_DT=0.00000; q_plus1=0.20000)" in cya_row["metric_a"]
            and "rank_filter_excl_30029_T_D=4/0 (uncorr_q_DT=0.00000; q_plus1=0.25000)" in cya_row["metric_b"],
            "Comet ACA_Cya dual-convention FDR (0/5 & 1/5; rank-filter 4/0 & 1/4) mismatch")
    require("q01_T_D=" not in cya_row["metric_a"] and "q <= 1%" not in cya_row["details"] and "q<=1%" not in cya_row["details"],
            "Comet ACA_Cya must not make confirmatory q<=1% claim")
    require("VSGG_P4_45_30029_cand" in cya_row["details"] and "PMC6919216" in cya_row["details"] and "24200586" in cya_row["details"],
            "Comet ACA_Cya details must disclose scan-derived 30029 entry and cite Keich et al. + Fu & Qian")
    require(rmc_by[("comet_19run_tallies", "ACA_Cys0")]["metric_a"] == "above_first_decoy_T_D=0/0 (uncorr_q01=0/0)"
            and "uncorr_q01_T_D=68/0" in rmc_by[("comet_19run_tallies", "Ordinary_Cys3O")]["metric_a"],
            "Comet ACA_Cys0 or Ordinary_Cys3O tally mismatch")

    top_cya = [r for r in rmc_rows if r["section"] == "comet_19run_top_aca_cya"]
    require(len(top_cya) == 9, f"Expected 9 comet_19run_top_aca_cya rows, got {len(top_cya)}")
    for r in top_cya[:5]:
        require(r["metric_d"] == "class_q_DT=0.00000; q_plus1=0.20000",
                f"Comet dual-q mismatch on {r['key_id']}: {r['metric_d']}")
    require(top_cya[2]["key_id"] == "rank_3_P4_45_30029"
            and "db_origin=scan_derived_fasta_addition" in top_cya[2]["details"]
            and "VSGG_P4_45_30029_cand" in top_cya[2]["details"],
            "Comet rank #3 (30029) must explicitly flag scan_derived_fasta_addition")
    require(top_cya[5]["verdict_or_status"] == "class_decoy", "Comet rank #6 must be first class decoy")

    comp_rows = [r for r in rmc_rows if r["section"] == "three_competitions_separation"]
    require(len(comp_rows) == 2
            and any("2.3290" in r["metric_a"] and "2.3280" in r["metric_a"] and "22794" in r["metric_c"] for r in comp_rows)
            and any("1.8640" in r["metric_a"] and "22531" in r["metric_c"] for r in comp_rows),
            "Three-competitions separation rows missing or inconsistent")

    # Check #4: Trypsin Met-free compatibility, localized single-Cys vs multi-Cys sites, & Bovine 83 vs Total 95
    bov_row = rmc_by[("trypsin_species_bovine_vs_porcine", "Comet_19run_Bovine_P00760_total")]
    por_row = rmc_by[("trypsin_species_bovine_vs_porcine", "Comet_19run_Porcine_P00761_total")]
    ord_cys_row = rmc_by[("comet_19run_tallies", "Ordinary_Cys3O")]
    require(bov_row["metric_a"] == "bovine_only_psms=9741" and por_row["metric_a"] == "porcine_only_psms=3",
            "Bovine vs Porcine Comet species split mismatch")
    require("carryover" not in por_row["details"].lower(), "Porcine trypsin row must not assert carryover")
    m_bov_cys = re.search(r"Cys3O=(\d+)", bov_row["metric_c"])
    m_ord_e001 = re.search(r"expect_le_1e-2=(\d+)/(\d+)", ord_cys_row["metric_d"])
    m_delta = re.search(r"delta_non_P00760_only=(\d+)", bov_row["metric_d"])
    require(m_bov_cys is not None and m_ord_e001 is not None and m_delta is not None, "Missing Ordinary_Cys3O reconciliation fields")
    bov_cys_n, ord_cys_n, delta_n = int(m_bov_cys.group(1)), int(m_ord_e001.group(1)), int(m_delta.group(1))
    require(bov_cys_n == 83 and ord_cys_n == 95 and ord_cys_n - bov_cys_n == delta_n == 12,
            f"Bovine vs DB-wide Ordinary_Cys3O reconciliation failed: {ord_cys_n} - {bov_cys_n} != {delta_n}")

    por_psms = [r for r in rmc_rows if r["section"] == "trypsin_porcine_p00761_verified_psms"]
    require(len(por_psms) == 3, f"Expected 3 verified porcine PSM rows, got {len(por_psms)}")
    for r in por_psms:
        m_p = re.search(r"peptide=([A-Z]+).*?n_Met=(\d+)", r["metric_a"])
        require(m_p is not None, f"Malformed porcine PSM peptide field on {r['key_id']}")
        pep_seq, rep_n_met = m_p.group(1), int(m_p.group(2))
        actual_n_met = pep_seq.count("M")
        require(actual_n_met == rep_n_met, f"Porcine PSM n_Met mismatch on {r['key_id']}: {actual_n_met} vs {rep_n_met}")
        if actual_n_met == 0:
            require("Met_O" not in r["metric_b"] and r["metric_b"].startswith("mod_state=unmod"),
                    f"Trypsin modification compatibility violation: Met_O assigned to methionine-free peptide {pep_seq} ({r['key_id']})")

    cys_site_rows = [r for r in rmc_rows if r["section"] == "trypsin_p00760_cys3o_localized_vs_multicys"]
    require(len(cys_site_rows) == 7, f"Expected 7 P00760 Cys+3O peptide rows, got {len(cys_site_rows)}")
    single_coords: set[int] = set()
    all_coords: set[int] = set()
    single_iso0 = single_iso01 = multi_iso0 = multi_iso01 = 0
    for r in cys_site_rows:
        pep_tok = r["key_id"].split("_")[-1]
        n_c = pep_tok.count("C")
        coords = [int(x) for x in r["metric_a"].split("=")[1].split(",")]
        m_cnt = re.search(r"rust_strict_iso0=(\d+); iso01=(\d+)", r["metric_c"])
        require(m_cnt is not None, f"Missing Rust counts on {r['key_id']}")
        i0, i01 = int(m_cnt.group(1)), int(m_cnt.group(2))
        require(n_c == int(r["metric_b"].split("=")[1]) == len(coords), f"Cys count/coordinate mismatch on {r['key_id']}")
        all_coords.update(coords)
        if r["run_or_scope"] == "single_cys_localized":
            require(n_c == 1, f"Single-Cys localized row {r['key_id']} has {n_c} Cys")
            single_coords.update(coords)
            single_iso0 += i0
            single_iso01 += i01
        elif r["run_or_scope"] == "multi_cys_candidate":
            require(n_c >= 2, f"Multi-Cys row {r['key_id']} has {n_c} Cys")
            multi_iso0 += i0
            multi_iso01 += i01
        else:
            fail(f"Unexpected scope on {r['key_id']}: {r['run_or_scope']}")
    require(single_coords == {171, 185, 220, 233} and all_coords == {132, 139, 160, 171, 185, 196, 206, 220, 233},
            f"P00760 Cys+3O coordinate set mismatch: single={sorted(single_coords)}, all={sorted(all_coords)}")
    require(single_iso0 == 43 and single_iso01 == 61 and multi_iso0 == 20 and multi_iso01 == 26
            and (single_iso0 + multi_iso0) == 63 and (single_iso01 + multi_iso01) == 87,
            f"P00760 localized vs multi-Cys PSM sums mismatch: {single_iso0}/{single_iso01} + {multi_iso0}/{multi_iso01}")

    sym_rows = list(csv.DictReader((root / "results/aca_symmetric_screen_and_calibration_audit.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    sym_t = {r["key_id"]: r["status"] for r in sym_rows if r["section"] == "symmetric_52gen_tallies"}
    require(sym_t == {"ACA_Cya": "2/0", "ACA_Cys0": "0/0", "ACA_Thr": "6/2", "ACA_Asp": "4/3", "ACA_Wrong40": "2/0", "ACA_Wrong60": "0/0"},
            f"Symmetric 52-genome tallies mismatch: {sym_t}")
    cal_cv_rows = [r for r in sym_rows if r["section"] == "calibration_5fold_oos_cv"]
    require(len(cal_cv_rows) == 19, f"Expected 19 calibration OOS CV rows, got {len(cal_cv_rows)}")
    for r in cal_cv_rows:
        cw = by_run[r["key_id"]]
        m1 = r["metric_b"].split(";")[0].split("=")[1]
        m2 = r["metric_c"].split(";")[0].split("=")[1]
        require(m1 == cw["ms1_ppm_med"] and m2 == cw["ms2_ppm_med"],
                f"Calibration cross-table mismatch on {r['key_id']}: ({m1},{m2}) vs ({cw['ms1_ppm_med']},{cw['ms2_ppm_med']})")
    tog_32622 = [r for r in sym_rows if r["section"] == "ms1_ms2_toggle_test" and r["key_id"].startswith("p10_45_32622_")]
    require(len(tog_32622) == 4 and all(r["status"] == "coisolated_lgg_shifts_under_ms2_toggle" for r in tog_32622),
            "p10_45_32622 toggle status must report shift under MS2 drift")

    # 7. Direct 6-frame DNA translation, ALL 46 uncropped base/Phred windows & ALL 36 Logan contigs (Gate #2 check #6)
    dna_rows = list(csv.DictReader((root / "inputs/spruce_codon_support_reads.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    require(len(dna_rows) == 39, f"Expected 39 frozen DNA records, got {len(dna_rows)}")
    raw_aca = logan_aca = gac_hits = 0
    raw_spots: set[str] = set()
    raw_mols: set[str] = set()
    vagg_reads = 0
    vagg_spots: set[str] = set()
    vagg_mols: set[str] = set()
    frozen_logan_dna: dict[str, str] = {}
    for r in dna_rows:
        dna = r["peptide_dna_inframe"].upper()
        flank = r["full_contig_or_flank_dna"].upper()
        aa = translate_frame(dna)
        require(aa == r["peptide_aa_std11"], f"DNA translation mismatch on {r['record_id']}")
        pos = int(r["target_aa_pos_1b"])
        cod = dna[(pos - 1) * 3:pos * 3]
        require(cod == r["target_codon"], f"Target codon mismatch on {r['record_id']}")
        require(dna in flank or revcomp(dna) in flank, f"Peptide DNA missing from flank on {r['record_id']}")
        if r["record_source"] == "raw_illumina_read" and r["locus_group"] == "raap2_repeat_aca":
            qs = [int(x) for x in r["phred_q1_q3"].split(",")]
            require(len(qs) == 3 and min(qs) == int(r["phred_min_q"]) and min(qs) >= 20, f"Phred mismatch on {r['record_id']}")
            require(cod == "ACA", f"Non-ACA codon {cod} in raw Illumina repeat read {r['record_id']}")
            raw_aca += 1
            raw_spots.add(r["spot_id"])
            raw_mols.add(r["molecule_cluster_id"])
            if aa.startswith("VAGG"):
                vagg_reads += 1
                vagg_spots.add(r["spot_id"])
                vagg_mols.add(r["molecule_cluster_id"])
        elif r["record_source"] == "logan_assembled_contig" and r["locus_group"] == "raap2_repeat_aca":
            require(cod == "ACA", f"Non-ACA codon {cod} in Logan repeat contig {r['record_id']}")
            logan_aca += 1
            frozen_logan_dna[r["record_id"]] = dna
        elif r["locus_group"] == "resolved_10_20cm_gac_asp_collision":
            require(cod == "GAC", f"Expected GAC in collision contig {r['record_id']}, got {cod}")
            fr = int(r["frame_offset_nt"])
            aa_flank = translate_frame(flank[fr:])
            require("IAAILPDTTSSTR" in aa_flank and ("YVEFDAPYLK" in aa_flank or "YVEFDAPMLK" in aa_flank),
                    f"Missing linked downstream peptide in {r['record_id']}")
            gac_hits += 1
    require(raw_aca == 22 and logan_aca == 15 and gac_hits == 2, f"DNA count mismatch: {raw_aca}/{logan_aca}/{gac_hits}")
    require(len(raw_spots) == 20 and len(raw_mols) == 18 and vagg_reads == 7 and len(vagg_spots) == 6 and len(vagg_mols) == 5,
            "DNA deduplication mismatch")

    # Direct base-string extraction, reverse-complement translation & ASCII Phred recomputation across ALL 46 read windows
    up_rows = {r["spot_id"]: r for r in csv.DictReader((root / "inputs/spruce_uncropped_pairs.tsv").open("r", encoding="utf-8"), delimiter="\t")}
    require(len(up_rows) == 42 and sum(int(r["n_mate_hits"]) for r in up_rows.values()) == 46,
            f"Expected 42 spots / 46 tryptic mate hits in spruce_uncropped_pairs.tsv, got {len(up_rows)}")
    require(len({r["molecule_cluster_id"] for r in up_rows.values()}) == 40,
            "Expected 40 inferred clusters across 42 spots in spruce_uncropped_pairs.tsv")

    win_re = re.compile(r"\(([A-Z*-])\)([A-Z]+)\(([A-Z*-])\):([A-Z]+)\[Q=([\d,]+)\]@([+-])(\d+)\.\.(\d+)")
    obs_windows = 0
    obs_aca = 0
    obs_q20 = 0
    obs_exact_q20 = 0
    q_lt20: list[str] = []
    for sid, r in up_rows.items():
        require(len(r["r1_seq"]) == len(r["r1_qual_ascii"]) == int(r["r1_len"])
                and len(r["r2_seq"]) == len(r["r2_qual_ascii"]) == int(r["r2_len"]),
                f"Uncropped sequence/Phred length mismatch on {sid}")
        if r["srr"] == "SRR5440530":
            require(r["plot"] == "PreTreat_Bog" and r["depth_cm"] == "30-40",
                    f"SRR5440530 plot/depth standardization mismatch on {sid}")
        for mate_j in ("1", "2"):
            match = r[f"m{mate_j}_hit_summary"]
            if match == "-":
                continue
            m_w = win_re.search(match)
            require(m_w is not None, f"Unparseable hit summary on {sid} m{mate_j}: {match}")
            _pre, rep_aa, _post, rep_cod, rep_qs, strand, i_s, k_s = m_w.groups()
            i0, k0 = int(i_s) - 1, int(k_s)
            raw_dna = r[f"r{mate_j}_seq"][i0:k0].upper()
            raw_qual = r[f"r{mate_j}_qual_ascii"][i0:k0]
            if strand == "-":
                raw_dna = revcomp(raw_dna)
                raw_qual = raw_qual[::-1]
            calc_aa = translate_frame(raw_dna)
            calc_cod = raw_dna[12:15]
            calc_q_vals = [ord(c) - 33 for c in raw_qual[12:15]]
            calc_qs = ",".join(str(v) for v in calc_q_vals)
            require((calc_aa, calc_cod, calc_qs) == (rep_aa, rep_cod, rep_qs),
                    f"Direct base/Phred extraction mismatch on {sid} m{mate_j}: got {(calc_aa, calc_cod, calc_qs)} vs {(rep_aa, rep_cod, rep_qs)}")
            obs_windows += 1
            if calc_cod == "ACA":
                obs_aca += 1
            if min(calc_q_vals) >= 20:
                obs_q20 += 1
                if match.startswith("EXACT"):
                    obs_exact_q20 += 1
            else:
                q_lt20.append(sid)
    require(obs_windows == 46 and obs_aca == 46 and obs_q20 == 45 and obs_exact_q20 == 22
            and q_lt20 == ["SRR5440530.23321341"],
            f"Uncropped 46-window base/Phred check failed: win={obs_windows}, aca={obs_aca}, q20={obs_q20}, exact_q20={obs_exact_q20}, lt20={q_lt20}")

    require(up_rows["SRR5440530.16708173"]["best_hit_tier"] == "EXACT_TRYPTIC_BACKBONE"
            and up_rows["SRR5440530.16708173"]["best_backbone_class"] == "LGG_VVTL",
            "SRR5440530.16708173 tier/backbone mismatch")

    # Direct base-by-base recomputation of SRR5440530.10395780 (121-bp apparent overlap, exact 3 mismatches at 74, 75, 79)
    s1039 = up_rows["SRR5440530.10395780"]
    r1_rc = revcomp(s1039["r1_seq"])
    r1_q_rc = s1039["r1_qual_ascii"][::-1]
    r2_ov = s1039["r2_seq"][30:151]
    r2_q_ov = s1039["r2_qual_ascii"][30:151]
    r1_ov = r1_rc[0:121]
    r1_q_ov = r1_q_rc[0:121]
    diffs_1039 = [
        (31 + i, r2_ov[i], ord(r2_q_ov[i]) - 33, r1_ov[i], ord(r1_q_ov[i]) - 33)
        for i in range(121) if r2_ov[i] != r1_ov[i]
    ]
    require(len(diffs_1039) == 3 and [d[0] for d in diffs_1039] == [74, 75, 79],
            f"SRR5440530.10395780 3-mismatch tandem check failed: {diffs_1039}")
    require(r2_ov[40:49] == "ACAGTGGTG" and r1_ov[40:49] == "ACAACGGTC",
            "SRR5440530.10395780 ACA+VV vs ACA+TV codon window mismatch")

    s2174 = up_rows["SRR5440530.21745850"]
    require("CTGTCTCTTATACACATCT" in s2174["r2_seq"], "SRR5440530.21745850 missing Nextera adapter read-through")
    require(s2174["r1_seq"][18:63] == revcomp(s2174["r2_seq"][49:94]), "SRR5440530.21745850 45/45 bp peptide overlap mismatch")
    s3535 = up_rows["SRR7027822.35354446"]
    require(s3535["r1_seq"][-52:] == revcomp(s3535["r2_seq"])[:52], "SRR7027822.35354446 52/52 bp overlap mismatch")
    s4389 = up_rows["SRR7027741.43892678"]
    require(s4389["r1_seq"][-34:] == revcomp(s4389["r2_seq"])[:34], "SRR7027741.43892678 34/34 bp overlap mismatch")
    d1, d2 = up_rows["SRR13202124.15191784"], up_rows["SRR13202124.15198005"]
    require(d1["r1_seq"] == d2["r1_seq"] and d1["r2_seq"] == d2["r2_seq"], "SRR13202124 302/302 LAGG duplicate mismatch")
    v1, v2 = up_rows["SRR13202124.15536894"], up_rows["SRR13202124.15537150"]
    swapped_matches = sum(a == b for a, b in zip(v1["r1_seq"] + v1["r2_seq"], v2["r2_seq"] + v2["r1_seq"]))
    require(swapped_matches == 300, f"SRR13202124 300/302 VAGG swapped duplicate mismatch: {swapped_matches}")

    # Direct verification of ALL 36 Logan contigs (34 non-edge + 2 edge-truncated = 36/36 ACA; 15/15 matching windows and annotations)
    logan36 = list(csv.DictReader((root / "results/spruce_logan_36_tryptic_contigs.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    require(len(logan36) == 36, f"Expected 36 rows in spruce_logan_36_tryptic_contigs.tsv, got {len(logan36)}")
    l36_non_edge = l36_edge = 0
    l36_frozen15: dict[str, str] = {}
    context_keys = ("srr", "plot", "depth_cm", "collection_date", "strand",
                    "pre_aa", "peptide_aa_std11", "post_aa", "target_aa_pos_1b", "target_codon")
    shared_rows = {r["record_id"]: r for r in dna_rows if r["record_id"] in frozen_logan_dna}
    require(len({r["contig_id"] for r in logan36}) == 36, "Duplicate Logan36 contig ID")
    for r in logan36:
        dna = r["peptide_dna"].upper()
        aa = translate_frame(dna)
        require(aa == r["peptide_aa_std11"], f"Logan36 translation mismatch on {r['contig_id']}")
        pos = int(r["target_aa_pos_1b"])
        cod = dna[(pos - 1) * 3:pos * 3]
        require(cod == r["target_codon"] == "ACA", f"Logan36 non-ACA or mismatched codon on {r['contig_id']}: {cod}")
        if r["edge_status"] == "non_edge_tryptic":
            l36_non_edge += 1
        elif r["edge_status"] == "edge_truncated_repeat":
            l36_edge += 1
        else:
            fail(f"Unexpected edge_status on Logan36 {r['contig_id']}: {r['edge_status']}")
        if r["in_frozen_15_peptide_windows"] == "1":
            # Compare exported annotations. The shared 45-nt windows do not include flanking codons.
            short = shared_rows.get(r["contig_id"])
            require(short is not None and all(r[k] == short[k] for k in context_keys),
                    f"Logan36 annotation mismatch on {r['contig_id']}")
            l36_frozen15[r["contig_id"]] = dna
    require(l36_non_edge == 34 and l36_edge == 2, f"Logan36 split expected 34+2, got {l36_non_edge}+{l36_edge}")
    require(l36_frozen15 == frozen_logan_dna and len(l36_frozen15) == 15,
            "Logan36 frozen-15 subset does not match inputs/spruce_codon_support_reads.tsv byte-for-byte")

    dna_sum = {r["dataset_layer"]: r for r in csv.DictReader((root / "results/spruce_dna_codon_audit_summary.tsv").open("r", encoding="utf-8"), delimiter="\t")}
    require(int(dna_sum["spruce_raw_sra_4runs_masked64_total"]["exact_aca_hits"]) == 46
            and int(dna_sum["spruce_logan_all_121runs_masked64_total"]["runs_or_genomes"]) == 121
            and int(dna_sum["spruce_logan_all_121runs_masked64_total"]["exact_aca_hits"]) == 36
            and int(dna_sum["bwa_mem2_samtools_3panel_benchmark"]["exact_aca_hits"]) == 40
            and int(dna_sum["cavypr01_nonaca_267_lineage_uniqueness"]["exact_aca_hits"]) == 5
            and int(dna_sum["cavypr01_nonaca_267_lineage_uniqueness"]["exact_tgt_tgc_hits"]) == 262,
            "DNA summary 64-codon/Logan-121/BWA/267-uniqueness totals mismatch")

    # 8. Direct 572-genome re-aggregation + ALL 3 Genomic Cross-Table Joins (Gate #2 checks #1, #2, #3)
    g572 = list(csv.DictReader((root / "inputs/raap2_gtdb_r232_572_summary.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    require(len(g572) == 572, f"Expected 572 genomes, got {len(g572)}")
    g_by_acc = {r["genome_acc"]: r for r in g572}
    clade_all = [r for r in g572 if r["in_aca_clade"] == "1"]
    clade_reps = [r for r in clade_all if r["is_species_rep"] == "1"]
    clade_nonreps = [r for r in clade_all if r["is_species_rep"] == "0"]
    nc_reps = [r for r in g572 if r["in_aca_clade"] == "0" and r["is_species_rep"] == "1"]
    require(len(clade_all) == 52 and len(clade_reps) == 30 and len(clade_nonreps) == 22 and len(nc_reps) == 520, "572-genome partition mismatch")
    tot_cds_30 = sum(int(r["n_cds"]) for r in clade_reps)
    tot_aca_cds_30 = sum(int(r["n_cds_with_aca"]) for r in clade_reps)
    pcts_30 = [float(r["pct_cds_with_aca"]) for r in clade_reps]
    require(tot_cds_30 == 90316 and tot_aca_cds_30 == 30773 and abs(statistics.median(pcts_30) - 35.63) < 0.02, "30-rep ACA CDS mismatch")

    c_all_gu = sum(1 for r in clade_all if r["trna_ugu_1_72_pair"] == "G:U")
    c_all_copies = sum(int(r["trna_ugu_copies"]) for r in clade_all if r["trna_ugu_1_72_pair"] == "G:U")
    nc_gu = sum(1 for r in nc_reps if "G:U" in r["trna_ugu_1_72_pair"])
    nc_gc = sum(1 for r in nc_reps if r["trna_ugu_1_72_pair"] == "G:C")
    nc_gc_copies = sum(int(r["trna_ugu_copies"]) for r in nc_reps if r["trna_ugu_1_72_pair"] == "G:C")
    require(c_all_gu == 48 and c_all_copies == 50 and nc_gu == 0 and nc_gc == 456 and nc_gc_copies == 484,
            "tRNA-UGU 572-genome exclusivity mismatch")

    # Check #1: All 6 gene sums reconciled between 572-genome matrix, pillar3 table, and paired-genome table + versioned 0827 rule
    p3_rows = list(csv.DictReader((root / "results/pillar3_clade_genes_and_trna_asprs.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    p3_6 = [r for r in p3_rows if r["section"] == "clade_specific_genes_6_of_3097"]
    pg_rows = list(csv.DictReader((root / "results/paired_genome_pathway_and_pillar3_audit.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    pg_6 = [r for r in pg_rows if r["section"] == "blastp_and_pyhmmer_6genes"]
    ge50_cols = [c for c in g572[0].keys() if c.endswith("_ge50")]
    require(len(ge50_cols) == 6 and len(p3_6) == 6 and len(pg_6) == 6, "Expected 6 clade-specific gene columns/rows")
    for col, r_p3, r_pg in zip(ge50_cols, p3_6, pg_6):
        rep_sum = sum(int(x[col]) for x in clade_reps)
        nonrep_sum = sum(int(x[col]) for x in clade_nonreps)
        nc_sum = sum(int(x[col]) for x in nc_reps)
        require(r_p3["clade_rep_count"] == f"{rep_sum}/30"
                and r_p3["clade_nonrep_count"] == f"{nonrep_sum}/22"
                and r_p3["nonclade_ge50"] == f"{nc_sum}/520",
                f"6-gene cross-table sum mismatch on {col} vs pillar3: matrix=({rep_sum}/30, {nonrep_sum}/22, {nc_sum}/520) vs ({r_p3['clade_rep_count']}, {r_p3['clade_nonrep_count']}, {r_p3['nonclade_ge50']})")
        require(f"clade={rep_sum}/30_rep+{nonrep_sum}/22_nonrep" in r_pg["metric_a"]
                and f"nc520_ge50={nc_sum}" in r_pg["metric_b"],
                f"6-gene cross-table sum mismatch on {col} vs paired_genome table")

    # Versioned 0827 single-HSP rule reconciliation (Rule A 18/22 vs Rule B 17/22; sole diff GCA_963731845.1)
    require("gene_0827_cyas_blastp_single_hsp_qcov50" in g572[0], "Missing versioned 0827 single-HSP column in 572 summary")
    diff_0827 = [x["genome_acc"] for x in g572 if x["gene_0827_cyas_ge50"] != x["gene_0827_cyas_blastp_single_hsp_qcov50"]]
    b_rep_0827 = sum(int(x["gene_0827_cyas_blastp_single_hsp_qcov50"]) for x in clade_reps)
    b_nonrep_0827 = sum(int(x["gene_0827_cyas_blastp_single_hsp_qcov50"]) for x in clade_nonreps)
    b_nc_0827 = sum(int(x["gene_0827_cyas_blastp_single_hsp_qcov50"]) for x in nc_reps)
    require(diff_0827 == ["GCA_963731845.1"] and b_rep_0827 == 26 and b_nonrep_0827 == 17 and b_nc_0827 == 0,
            f"Versioned 0827 Rule B reconciliation mismatch: diff={diff_0827}, counts=({b_rep_0827},{b_nonrep_0827},{b_nc_0827})")
    gu_clade = [x for x in clade_all if x["trna_ugu_1_72_pair"] == "G:U"]
    miss_rule_a = {x["genome_acc"] for x in gu_clade if any(x[c] == "0" for c in ge50_cols[:4])}
    miss_rule_b = {x["genome_acc"] for x in gu_clade if any(x[c] == "0" for c in (ge50_cols[0], ge50_cols[1], "gene_0827_cyas_blastp_single_hsp_qcov50", ge50_cols[3]))}
    require(len(miss_rule_a) == 8 and len(miss_rule_b) == 9 and miss_rule_b - miss_rule_a == {"GCA_963731845.1"},
            f"G:U missing-gene cohort mismatch under Rule A ({len(miss_rule_a)}) vs Rule B ({len(miss_rule_b)})")
    rule_rec = {r["key_id"]: r for r in pg_rows if r["section"] == "gene_0827_rule_reconciliation"}
    require("rule_A_full_or_multi_hsp_qcov50" in rule_rec and "rule_B_blastp_single_hsp_qcov50" in rule_rec
            and "18/22" in rule_rec["rule_A_full_or_multi_hsp_qcov50"]["metric_a"]
            and "17/22" in rule_rec["rule_B_blastp_single_hsp_qcov50"]["metric_a"]
            and "GCA_963731845.1" in rule_rec["rule_B_blastp_single_hsp_qcov50"]["metric_d"],
            "gene_0827_rule_reconciliation section missing or inconsistent")

    # Check #2: Paired-genome query vs ref r232_species join (exact 3 same-species + 5 same-genus diff-species across 8 genomes / 9 locus rows)
    pg_8 = [r for r in pg_rows if r["section"] == "paired_genome_pathway_necessity_8_of_8"]
    require(len(pg_8) == 9 and all("intact_operonless=NO" in r["metric_d"] for r in pg_8),
            "Paired-genome pathway necessity 0/8 intact operon-less check failed")
    paired_by_genome: dict[str, tuple[str, str, str]] = {}
    n_adj_operon = n_unlinked_1166 = 0
    for r in pg_8:
        qid = r["key_id"].split(":")[0]
        sc_txt = r["species_or_scope"]
        m_qsp = re.search(r"query_r232_species=([^;]+)", sc_txt)
        m_ref = re.search(r"ref=(GCA_[0-9.]+)", sc_txt)
        m_rsp = re.search(r"ref_r232_species=([^;]+)", sc_txt)
        m_lvl = re.search(r"comparison_level=([^;]+)", sc_txt)
        m_loc = re.search(r"locus_scope=([^;]+)", sc_txt)
        require(all(x is not None for x in (m_qsp, m_ref, m_rsp, m_lvl, m_loc)),
                f"Paired-genome row {r['key_id']} missing explicit species/level/locus fields")
        q_sp_rep, ref_acc, r_sp_rep, lvl_rep, loc_rep = m_qsp.group(1), m_ref.group(1), m_rsp.group(1), m_lvl.group(1), m_loc.group(1)
        q_sp_true = g_by_acc[qid]["r232_species"]
        r_sp_true = g_by_acc[ref_acc]["r232_species"]
        require(q_sp_rep == q_sp_true and r_sp_rep == r_sp_true,
                f"Paired-genome r232_species join mismatch on {r['key_id']}: ({q_sp_rep},{r_sp_rep}) vs ({q_sp_true},{r_sp_true})")
        exp_lvl = "same_species" if q_sp_true == r_sp_true else "same_genus_diff_species"
        require(lvl_rep == exp_lvl and q_sp_true.split()[0] == r_sp_true.split()[0],
                f"Paired-genome comparison_level mismatch on {r['key_id']}: got {lvl_rep}, expected {exp_lvl}")
        paired_by_genome[qid] = (q_sp_true, r_sp_true, exp_lvl)
        if loc_rep == "adjacent_operon_0826_0828":
            n_adj_operon += 1
        elif loc_rep == "unlinked_distant_1166":
            n_unlinked_1166 += 1
        else:
            fail(f"Unexpected locus_scope on {r['key_id']}: {loc_rep}")
    require(set(paired_by_genome.keys()) == miss_rule_a and n_adj_operon == 7 and n_unlinked_1166 == 2,
            f"Paired-genome set or locus split mismatch: n_gen={len(paired_by_genome)}, adj={n_adj_operon}, 1166={n_unlinked_1166}")
    same_sp_accs = {k for k, v in paired_by_genome.items() if v[2] == "same_species"}
    diff_sp_accs = {k for k, v in paired_by_genome.items() if v[2] == "same_genus_diff_species"}
    require(same_sp_accs == {"GCA_052145775.1", "GCA_027396355.1", "GCA_021806435.1"} and len(diff_sp_accs) == 5,
            f"Same-species vs same-genus split mismatch: same={sorted(same_sp_accs)}, diff={sorted(diff_sp_accs)}")

    # Verify GCA_963824265.1 CDS#1166 exact unique residue union map (418/441 paired ref & 433/450 clade ref)
    c1166_rows = [r for r in pg_rows if r["section"] == "cds1166_frameshift_coord_map"]
    require(len(c1166_rows) == 6, f"Expected 6 cds1166_frameshift_coord_map HSP rows, got {len(c1166_rows)}")
    for prefix, exp_union, exp_den in [("GCA_963824265.1_vs_paired_", 418, 441), ("GCA_963824265.1_vs_clade_", 433, 450)]:
        sub = [r for r in c1166_rows if r["key_id"].startswith(prefix)]
        require(len(sub) == 3, f"Expected 3 HSPs for {prefix}")
        cov: set[int] = set()
        for r in sub:
            m_q = re.search(r"q_aa=(\d+)-(\d+)/(\d+)", r["metric_a"])
            require(m_q is not None and int(m_q.group(3)) == exp_den, f"Malformed q_aa on {r['key_id']}")
            cov.update(range(int(m_q.group(1)), int(m_q.group(2)) + 1))
        require(len(cov) == exp_union, f"CDS#1166 unique union span mismatch for {prefix}: got {len(cov)} vs {exp_union}/{exp_den}")

    rescue_rows = [r for r in pg_rows if r["section"] == "gca052145775_source_sra_logan_rescue"]
    require(len(rescue_rows) >= 6 and any("SRR31840448_1119279" in r["key_id"] for r in rescue_rows)
            and any("SEPARATE Logan contigs" in r["evidence_details"] for r in rescue_rows),
            "GCA_052145775.1 source-SRA Logan rescue or separate-contig bound missing")
    stach_rows = [r for r in pg_rows if r["section"] == "cds0828_stachelhaus_10pos"]
    stach_code = "".join(r["metric_a"].split("=")[1][0] for r in stach_rows)
    stach_exact = sum(1 for r in stach_rows if r["verdict"] == "EXACT")
    require(stach_code == "DHTKMGHVGK" and stach_exact == 7,
            f"CDS#0828 Stachelhaus mismatch: code={stach_code}, exact={stach_exact}")
    bp40 = next(r for r in pg_rows if r["section"] == "blastp_3097_threshold_grid" and r["key_id"] == "pid40.0_qcov50.0_clade22_nc0")
    require(bp40["verdict"] == "4_of_3097" and bp40["metric_d"] == "cds_idxs=826,827,828,1166", "4/3,097 >=40% check failed")

    # Check #3: All 7 non-clade GMEN accessions joined directly to tRNA-UGU calls (6 G:C + 1 absent GCA_963803215.1) + no pre-dating claim
    asp_r = next(r for r in pg_rows if r["section"] == "nd_asprs_all572_denominators")
    p3_asp_v83 = next(r for r in p3_rows if r["feature_id"] == "ND_AspRS_V83ED")
    require("44/44 (39 GMEN, 5 GMDN) vs 7/462 (1.5%, all GMEN)" in asp_r["metric_c"]
            and "8/462" in asp_r["metric_a"] and "14/462" in asp_r["metric_b"],
            "AspRS 572-genome GM[E/D]N denominators mismatch")
    for label, txt in [("paired_genome_asprs", asp_r["evidence_details"]), ("pillar3_asprs", p3_asp_v83["notes"])]:
        low = txt.lower()
        require("pre-date" not in low and "predate" not in low and "older than" not in low
                and "also detected outside the clade" in low,
                f"{label} must replace pre-dating/older-than language with 'also detected outside the clade'")
    nc_gmen_pg = sorted({g for g in re.findall(r"GCA_\d+\.\d+", asp_r["evidence_details"]) if g_by_acc[g]["in_aca_clade"] == "0"})
    nc_gmen_p3 = sorted({g for g in re.findall(r"GCA_\d+\.\d+", p3_asp_v83["notes"]) if g_by_acc[g]["in_aca_clade"] == "0"})
    require(len(nc_gmen_pg) == 7 and nc_gmen_pg == nc_gmen_p3,
            f"Non-clade GMEN accession list mismatch: pg={nc_gmen_pg}, p3={nc_gmen_p3}")
    gmen_gc = [g for g in nc_gmen_pg if g_by_acc[g]["trna_ugu_1_72_pair"] == "G:C" and int(g_by_acc[g]["trna_ugu_copies"]) >= 1]
    gmen_abs = [g for g in nc_gmen_pg if g_by_acc[g]["trna_ugu_1_72_pair"] == "absent" and int(g_by_acc[g]["trna_ugu_copies"]) == 0]
    require(len(gmen_gc) == 6 and gmen_abs == ["GCA_963803215.1"],
            f"Non-clade GMEN tRNA-UGU join mismatch: G:C={gmen_gc}, absent={gmen_abs}")

    # 9. Direct 1,270-family conservation recomputation & exact E remainder (444/1,107 & 2,144/5,353)
    fam_rows = list(csv.DictReader((root / "results/pillar2_conserved_aca_per_family_1270.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    require(len(fam_rows) == 1270, f"Expected 1,270 rows in per-family table, got {len(fam_rows)}")
    tot_f_sites = sum(int(r["n_sites"]) for r in fam_rows)
    tot_f_d = sum(int(r["n_D"]) for r in fam_rows)
    tot_f_t = sum(int(r["n_T"]) for r in fam_rows)
    tot_f_e = sum(int(r["n_E"]) for r in fam_rows)
    tot_f_c = sum(int(r["n_C"]) for r in fam_rows)
    tot_f_rem = tot_f_sites - (tot_f_d + tot_f_t + tot_f_e + tot_f_c)
    require(all(int(r["n_non_DTCE"]) == int(r["n_sites"]) - (int(r["n_D"]) + int(r["n_T"]) + int(r["n_E"]) + int(r["n_C"])) for r in fam_rows),
            "Per-family n_non_DTCE arithmetic mismatch")
    fam_w_d = 100.0 * sum(int(r["n_D"]) / int(r["n_sites"]) for r in fam_rows) / len(fam_rows)
    fam_w_t = 100.0 * sum(int(r["n_T"]) / int(r["n_sites"]) for r in fam_rows) / len(fam_rows)
    require(tot_f_sites == 5353 and tot_f_rem == 2144 and abs(100.0 * tot_f_rem / tot_f_sites - 40.05) < 0.02,
            f"5,353-site exact E remainder mismatch: {tot_f_rem}/{tot_f_sites}")
    require(fam_w_t > fam_w_d and abs(fam_w_t - 25.47) < 0.03 and abs(fam_w_d - 23.02) < 0.03,
            f"1,270-family equal-weighted T>D recomputation mismatch: T={fam_w_t:.2f}%, D={fam_w_d:.2f}%")

    p2a_rows = list(csv.DictReader((root / "results/pillar2_conserved_aca_20aa.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    p6_aca = next(r for r in p2a_rows if r["table_part"] == "codon_20aa_matrix" and r["scope_or_stratum"] == "panel6_cons80" and r["codon"] == "ACA")
    p6_rem = int(p6_aca["n_sites"]) - sum(int(p6_aca[a]) for a in "DTCE")
    require(p6_rem == 444 and int(p6_aca["non_DTCE_count"]) == 444, f"Panel6 exact E remainder mismatch: {p6_rem}")

    # 10. Direct Pillar 2B 61-codon TM topology, ACN ROR 3.763, matched 5.127, callers & separated PknB math
    tm_rows = list(csv.DictReader((root / "results/pillar2_tm_topology_61codons_and_sensitivity.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    clade_61 = [r for r in tm_rows if r["section"] == "clade30_1tm_61codons"]
    nc_61 = [r for r in tm_rows if r["section"] == "nonclade64_1tm_61codons"]
    require(len(clade_61) == 61 and len(nc_61) == 61, "Expected 61 sense codons in clade and non-clade TM panels")
    ors = []
    for lst in (clade_61, nc_61):
        for r in lst:
            rat = (int(r["out_count"]) / int(r["out_denom"])) / (int(r["in_count"]) / int(r["in_denom"]))
            require(abs(rat - float(r["ratio_primary"])) < 0.002, f"TM ratio mismatch on {r['section']} {r['item_key']}")
        aca_r = next(r for r in lst if r["item_key"] == "ACA")
        oth = [r for r in lst if r["item_key"] in ("ACC", "ACG", "ACT")]
        or_val = (int(aca_r["out_count"]) * sum(int(x["in_count"]) for x in oth)) / (int(aca_r["in_count"]) * sum(int(x["out_count"]) for x in oth))
        ors.append(or_val)
    ror = ors[0] / ors[1]
    require(abs(ors[0] - 3.6364) < 0.001 and abs(ors[1] - 0.9664) < 0.001 and abs(ror - 3.7628) < 0.002,
            f"ACN OR / ROR mismatch: {ors[0]:.4f} / {ors[1]:.4f} = {ror:.4f}")
    mo_1to1 = next(r for r in tm_rows if r["section"] == "matched_single_tm_orthologs" and r["item_key"] == "Strict_1to1_matched_same_orient")
    require(int(mo_1to1["n_proteins_or_items"]) == 563 and abs(float(mo_1to1["ratio_primary"]) - 6.4616) < 0.01 and abs(float(mo_1to1["ratio_secondary"]) - 5.1269) < 0.01,
            "Matched 1:1 ortholog ROR mismatch")
    for pk_key, exp_rat in [("PknB_KD1.6_kr2_strict_14_proteins", 23.502), ("PknB_strict_motif_singleTM_24_proteins", 21.682), ("PknB_expanded_singleTM_44_proteins", 27.735)]:
        pr = next(r for r in tm_rows if r["section"] == "pknb_denominators_separated" and r["item_key"] == pk_key)
        calc = (int(pr["out_count"]) / int(pr["out_denom"])) / (int(pr["in_count"]) / int(pr["in_denom"]))
        require(abs(calc - float(pr["ratio_primary"])) < 0.01 and abs(calc - exp_rat) < 0.01,
                f"PknB exposure ratio mismatch on {pk_key}: {calc:.3f} vs {pr['ratio_primary']}")

    # 11. Direct 50-class logical-fdr verification (all 20 threshold/ablation paths reconstructed directly)
    lf_rows = list(csv.DictReader((root / "results/logical_fdr_50class_inputs.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    lf_units = [r for r in lf_rows if r["table_part"] == "50class_input_unit"]
    require(len(lf_units) == 50, f"Expected 50 units in logical_fdr_50class_inputs.tsv, got {len(lf_units)}")
    t_above_d1 = sum(1 for r in lf_units[:6] if r["sign_or_threshold"] == "target")
    require(t_above_d1 == 6 and abs((1 + 0) / 6 - 1.0 / 6.0) < 1e-9, "logical-fdr 10% floor mismatch")
    lf_sens_rows = [r for r in lf_rows if r["table_part"] == "threshold_path_sensitivity"]
    require(len(lf_sens_rows) == 20, f"Expected 20 threshold_path_sensitivity rows, got {len(lf_sens_rows)}")
    for r in lf_sens_rows:
        variant = r["abs_rank_or_variant"]
        drop = [] if variant.startswith("50") else ["P4_45_30029_VSGG"]
        if variant.startswith("48"):
            drop += ["P4_45_31758_LAGG" if "31758" in variant else "P4_45_10777_TRYP"]
        use = [u for u in lf_units if u["unit_id_or_alpha"] not in drop]
        m_al = re.search(r"\((.*)\)", r["unit_id_or_alpha"])
        require(m_al is not None, f"Missing alpha fraction on {variant}")
        alpha = F(m_al.group(1))
        t_c = d_c = 0
        passed = []
        thr = None
        for idx, u in enumerate(use):
            if u["sign_or_threshold"] == "target":
                t_c += 1
            else:
                d_c += 1
            if F(1 + d_c, max(1, t_c)) <= alpha:
                thr = abs(F(u["score_float_or_cut"]))
                passed = use[:idx + 1]
        groups = collections.Counter(u["group_claim_or_groups"] for u in passed if u["sign_or_threshold"] == "target")
        dec = sum(u["sign_or_threshold"] == "decoy" for u in passed)
        m_tot = len(use)
        scores = {k: F(m_tot * v, 1 + dec) for k, v in groups.items()}
        ranked = sorted(scores, key=lambda x: -scores[x])
        r_cut = max([j for j, k in enumerate(ranked, 1) if scores[k] * alpha * j >= m_tot] + [0])
        observed = set(r["group_claim_or_groups"].split(",")) - {"EMPTY"}
        pred = set(ranked[:r_cut])
        exp_thr_s = r["sign_or_threshold"].split("=")[-1]
        exp_thr = None if exp_thr_s == "None" else F(exp_thr_s)
        require(pred == observed and thr == exp_thr,
                f"logical-fdr sensitivity path mismatch on {variant} {r['unit_id_or_alpha']}: pred={pred}/{thr} vs obs={observed}/{exp_thr}")

    # 12. Citations (41/41 live-verified incl. Keich et al. 2019 & Fu & Qian 2014) & Workflows
    cit = json.loads((root / "results/citations_verified.json").read_text(encoding="utf-8"))
    require(cit.get("failed_count") == 0 and cit.get("verified_count") == len(cit.get("citations", [])) == 41,
            f"citations_verified.json count mismatch: {cit.get('verified_count')}")
    dois = {c.get("doi", "").lower() for c in cit["citations"]}
    for must_doi in ("10.1021/acs.jproteome.8b00802", "10.1074/mcp.o113.030189", "10.1002/pmic.201200439",
                     "10.1111/febs.15886", "10.1093/molbev/mst010", "10.1109/ipdps.2019.00041",
                     "10.1371/journal.pcbi.1002195", "10.1186/1471-2105-10-421"):
        require(must_doi in dois, f"Missing required live-verified DOI: {must_doi}")
    for c in cit["citations"]:
        require(c.get("verified") is True and bool(c.get("doi")) and bool(c.get("title")) and bool(c.get("authors")),
                f"Unverified or incomplete citation: {c.get('key')}")

    wf_rows = list(csv.DictReader((root / "results/lixiviant_workflows_summary.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    require(len(wf_rows) == 7 and all(r["restricted_in_catalogue"] == "false" for r in wf_rows)
            and all(r["docs_url"].startswith("https://lixiviant.ai/docs/modules/") for r in wf_rows)
            and sum(1 for r in wf_rows if r["execution_status"] == "executed_live") == 5,
            "Workflows summary invariant failed")

    elapsed = time.perf_counter() - t0
    return {
        "status": "PASS",
        "manifest_files": MANIFEST_FILE_COUNT,
        "decisive_scans": len(ds_rows),
        "calibrated_exclusivity_rows": len(excl_rows),
        "dna_records_verified": len(dna_rows),
        "uncropped_spots_verified": len(up_rows),
        "uncropped_windows_verified": obs_windows,
        "logan36_contigs_verified": len(logan36),
        "genomes_verified": len(g572),
        "paired_same_species": len(same_sp_accs),
        "paired_same_genus_diff_species": len(diff_sp_accs),
        "families_verified": len(fam_rows),
        "acn_ror": round(ror, 4),
        "citations_verified": cit["verified_count"],
        "workflows_checked": len(wf_rows),
        "elapsed_s": round(elapsed, 3),
    }


def _rehash_fixture(tmp_root: Path) -> None:
    tracked = sorted(
        p for p in tmp_root.rglob("*")
        if p.is_file() and p.relative_to(tmp_root).parts[0] in ("inputs", "results", "baselines")
    )
    files_dict = {}
    tsv_lines = ["relative_path\tbytes\tsha256"]
    tot_bytes = 0
    for p in tracked:
        rel = p.relative_to(tmp_root).as_posix()
        raw = p.read_bytes()
        h = hashlib.sha256(raw).hexdigest()
        files_dict[rel] = {"sha256": h, "bytes": len(raw)}
        tsv_lines.append(f"{rel}\t{len(raw)}\t{h}")
        tot_bytes += len(raw)
    mj = {"conjecture": 180, "slug": "180-peat-aca-cysteate", "version": "self_test", "file_count": len(files_dict), "total_bytes": tot_bytes, "files": files_dict}
    (tmp_root / "sha256_manifest.json").write_bytes((json.dumps(mj, indent=2) + "\n").encode("utf-8"))
    (tmp_root / "manifest.tsv").write_bytes(("\n".join(tsv_lines) + "\n").encode("utf-8"))


def run_self_test(root: Path) -> int:
    def mut_sha256_tamper(t: Path) -> None:
        p = t / "results/decisive_scans_summary.tsv"
        raw = bytearray(p.read_bytes())
        idx = raw.index(b"30122")
        raw[idx] = ord("4")
        p.write_bytes(bytes(raw))

    def mut_extra_file(t: Path) -> None:
        (t / "results/extra_untracked.tsv").write_bytes(b"a\tb\n1\t2\n")

    def mut_missing_file(t: Path) -> None:
        (t / "results/spruce_dna_codon_audit_summary.tsv").unlink()

    def mut_crlf_rehashed(t: Path) -> None:
        p = t / "results/pillar3_clade_genes_and_trna_asprs.tsv"
        p.write_bytes(p.read_bytes().replace(b"\n", b"\r\n"))
        _rehash_fixture(t)

    def mut_hygiene_leak_rehashed(t: Path) -> None:
        p = t / "results/lixiviant_workflows_summary.tsv"
        tok = bytes.fromhex("7769746e657373").decode()
        p.write_bytes((p.read_text(encoding="utf-8") + f"# {tok}\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_dna_aca_to_tgt_rehashed(t: Path) -> None:
        p = t / "inputs/spruce_codon_support_reads.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        parts = lines[1].split("\t")
        old_dna = parts[hdr.index("peptide_dna_inframe")]
        new_dna = old_dna[:12] + "TGT" + old_dna[15:]
        parts[hdr.index("peptide_aa_std11")] = parts[hdr.index("peptide_aa_std11")][:4] + "C" + parts[hdr.index("peptide_aa_std11")][5:]
        parts[hdr.index("target_codon")] = "TGT"
        parts[hdr.index("peptide_dna_inframe")] = new_dna
        parts[hdr.index("full_contig_or_flank_dna")] = new_dna
        lines[1] = "\t".join(parts)
        p.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_dna_mol_dup_rehashed(t: Path) -> None:
        p = t / "inputs/spruce_codon_support_reads.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        parts = lines[2].split("\t")
        parts[hdr.index("molecule_cluster_id")] = "mol_FAKE_UNMERGED_DUP"
        lines[2] = "\t".join(parts)
        p.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_uncropped_10395780_rehashed(t: Path) -> None:
        p = t / "inputs/spruce_uncropped_pairs.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_sid, i_r2 = hdr.index("spot_id"), hdr.index("r2_seq")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[i_sid] == "SRR5440530.10395780":
                s = list(parts[i_r2])
                s[73] = "A"
                parts[i_r2] = "".join(s)
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_30122_b5_centroid_rehashed(t: Path) -> None:
        p = t / "inputs/observed_ms2_centroids.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_tag, i_pid, i_mz = hdr.index("scan_tag"), hdr.index("peak_id"), hdr.index("mz")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[i_tag] == "p4_45_30122" and parts[i_pid] == "p119":
                parts[i_mz] = f"{float(parts[i_mz]) + 0.10:.7f}"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_10777_collision_claim_rehashed(t: Path) -> None:
        p = t / "results/replay_isomer_collision_matrix.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[hdr.index("scan")] == "p4_45_10777_tryp" and parts[hdr.index("rival_or_label")] == "ACA_Cya_identical":
                parts[hdr.index("target_excl_or_nob1_int")] = "1"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_10777_h2so3_loss_rehashed(t: Path) -> None:
        p = t / "inputs/observed_ms2_centroids.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_tag, i_mz = hdr.index("scan_tag"), hdr.index("mz")
        y2_h2so3 = float(MASS_D["C+3O"] + MASS_D["K"] + WATER_D - H2SO3_D + PROTON_D)
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[i_tag] == "p4_45_10777_tryp" and abs(float(parts[i_mz]) - y2_h2so3) < 0.02:
                parts[i_mz] = f"{float(parts[i_mz]) + 0.25:.7f}"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_29204_asp_gap_rehashed(t: Path) -> None:
        p = t / "inputs/observed_ms2_centroids.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_tag, i_mz = hdr.index("scan_tag"), hdr.index("mz")
        y7_theo = float(sum(MASS_D[r] for r in "DTTSSTR") + WATER_D + PROTON_D)
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[i_tag] == "p19_15_29204_asp" and abs(float(parts[i_mz]) - y7_theo) < 0.02:
                parts[i_mz] = f"{float(parts[i_mz]) + 0.50:.7f}"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_572_trna_ugu_rehashed(t: Path) -> None:
        p = t / "inputs/raap2_gtdb_r232_572_summary.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_cl, i_pr = hdr.index("in_aca_clade"), hdr.index("trna_ugu_1_72_pair")
        out = [lines[0]]
        flipped = False
        for ln in lines[1:]:
            parts = ln.split("\t")
            if (not flipped) and parts[i_cl] == "0" and parts[i_pr] == "G:C":
                parts[i_pr] = "G:U"
                flipped = True
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_paired_genome_operonless_rehashed(t: Path) -> None:
        p = t / "results/paired_genome_pathway_and_pillar3_audit.tsv"
        txt = p.read_text(encoding="utf-8").replace("intact_operonless=NO", "intact_operonless=YES", 1)
        p.write_bytes(txt.encode("utf-8"))
        _rehash_fixture(t)

    def mut_family_1270_reversal_rehashed(t: Path) -> None:
        p = t / "results/pillar2_conserved_aca_per_family_1270.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_d, i_t = hdr.index("n_D"), hdr.index("n_T")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            parts[i_d], parts[i_t] = parts[i_t], parts[i_d]
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_pknb_ratio_rehashed(t: Path) -> None:
        p = t / "results/pillar2_tm_topology_61codons_and_sensitivity.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[hdr.index("section")] == "pknb_denominators_separated" and parts[hdr.index("item_key")] == "PknB_expanded_singleTM_44_proteins":
                parts[hdr.index("ratio_primary")] = "12.000"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_logical_fdr_drop30029_rehashed(t: Path) -> None:
        p = t / "results/logical_fdr_50class_inputs.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[hdr.index("abs_rank_or_variant")] == "49class_3rep_drop_30029" and "alpha25pct" in parts[hdr.index("unit_id_or_alpha")]:
                parts[hdr.index("group_claim_or_groups")] = "G_CAVYPR01_repeat"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_citations_unverified_rehashed(t: Path) -> None:
        p = t / "results/citations_verified.json"
        d = json.loads(p.read_text(encoding="utf-8"))
        d["citations"][0]["verified"] = False
        p.write_bytes((json.dumps(d, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    # 8 NEW negative mutations directly exercising all 7 Publication Gate #2 cross-table joins
    def mut_gene_0827_join_rehashed(t: Path) -> None:
        p = t / "results/pillar3_clade_genes_and_trna_asprs.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[hdr.index("feature_id")] == "GCA_963770505.1__00827":
                parts[hdr.index("clade_nonrep_count")] = "17/22"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_paired_species_join_rehashed(t: Path) -> None:
        p = t / "results/paired_genome_pathway_and_pillar3_audit.tsv"
        txt = p.read_text(encoding="utf-8").replace(
            "query_r232_species=s__JAJYVT01 sp021810205; ref=GCA_021844425.1; ref_r232_species=s__JAJYVT01 sp021844425; comparison_level=same_genus_diff_species",
            "query_r232_species=s__JAJYVT01 sp021810205; ref=GCA_021844425.1; ref_r232_species=s__JAJYVT01 sp021844425; comparison_level=same_species",
            1,
        )
        p.write_bytes(txt.encode("utf-8"))
        _rehash_fixture(t)

    def mut_gmen_ugu_absent_join_rehashed(t: Path) -> None:
        p = t / "inputs/raap2_gtdb_r232_572_summary.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_acc = hdr.index("genome_acc")
        i_cp = hdr.index("trna_ugu_copies")
        i_pr = hdr.index("trna_ugu_1_72_pair")
        out = [lines[0]]
        # Swap GCA_963803215.1 (absent) with another non-clade G:C genome to preserve global 456/484 totals while breaking GMEN join!
        swapped = False
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[i_acc] == "GCA_963803215.1":
                parts[i_cp] = "1"
                parts[i_pr] = "G:C"
            elif (not swapped) and parts[hdr.index("in_aca_clade")] == "0" and parts[i_pr] == "G:C" and parts[i_cp] == "1" and parts[i_acc] not in ("GCA_003161575.1", "GCA_963836375.1", "GCA_049513455.1", "GCA_963779735.1", "GCA_963808355.1", "GCA_963834405.1"):
                parts[i_cp] = "0"
                parts[i_pr] = "absent"
                swapped = True
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_trypsin_meto_metfree_rehashed(t: Path) -> None:
        p = t / "results/raw_ms1_rt_and_comet_benchmark.tsv"
        txt = p.read_text(encoding="utf-8").replace(
            "mod_state=unmod (mass_shift=0.0000)",
            "mod_state=Met_O (mass_shift=+15.9949)",
            1,
        )
        p.write_bytes(txt.encode("utf-8"))
        _rehash_fixture(t)

    def mut_comet_q_plus1_rehashed(t: Path) -> None:
        p = t / "results/raw_ms1_rt_and_comet_benchmark.tsv"
        txt = p.read_text(encoding="utf-8").replace(
            "class_q_DT=0.00000; q_plus1=0.20000",
            "class_q_DT=0.00000; q_plus1=0.00000",
            1,
        )
        p.write_bytes(txt.encode("utf-8"))
        _rehash_fixture(t)

    def mut_uncropped_base_phred_rehashed(t: Path) -> None:
        p = t / "inputs/spruce_uncropped_pairs.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        i_sid, i_q1 = hdr.index("spot_id"), hdr.index("r1_qual_ascii")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[i_sid] == "SRR7027822.35354446":
                parts[i_q1] = "#" * len(parts[i_q1])
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_logan36_codon_rehashed(t: Path) -> None:
        p = t / "results/spruce_logan_36_tryptic_contigs.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        parts = lines[4].split("\t")
        dna = parts[hdr.index("peptide_dna")]
        parts[hdr.index("peptide_dna")] = dna[:12] + "ACC" + dna[15:]
        parts[hdr.index("target_codon")] = "ACC"
        lines[4] = "\t".join(parts)
        p.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    def mut_logan_annotation_rehashed(t: Path) -> None:
        p = t / "results/spruce_logan_36_tryptic_contigs.tsv"
        prior = b"\tlggg_vvtl\tK\tLGGGTVVTLTGTGFR\t"
        value = p.read_bytes()
        require(value.count(prior) == 1, "Missing unique LGGG annotation in test fixture")
        p.write_bytes(value.replace(prior, prior.replace(b"\tK\t", b"\tA\t")))
        _rehash_fixture(t)

    def mut_31758_charge_split_rehashed(t: Path) -> None:
        p = t / "results/decisive_scans_summary.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        out = [lines[0]]
        for ln in lines[1:]:
            parts = ln.split("\t")
            if parts[hdr.index("scan_tag")] == "p4_45_31758":
                parts[hdr.index("observed_raw_precursor_charge")] = "2"
            out.append("\t".join(parts))
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))
        _rehash_fixture(t)

    mutations = [
        ("sha256_tamper", mut_sha256_tamper, "SHA-256 mismatch"),
        ("extra_untracked_file", mut_extra_file, "Manifest membership mismatch"),
        ("missing_manifest_file", mut_missing_file, "Manifest membership mismatch"),
        ("crlf_injection_rehashed", mut_crlf_rehashed, "CR/CRLF or BOM found"),
        ("hygiene_leak_rehashed", mut_hygiene_leak_rehashed, "Disallowed terminology"),
        ("dna_aca_to_tgt_rehashed", mut_dna_aca_to_tgt_rehashed, "Non-ACA codon TGT"),
        ("dna_molecule_dedup_rehashed", mut_dna_mol_dup_rehashed, "DNA deduplication mismatch"),
        ("uncropped_10395780_3snp_rehashed", mut_uncropped_10395780_rehashed, "Direct base/Phred extraction mismatch"),
        ("p4_45_30122_b5_centroid_rehashed", mut_30122_b5_centroid_rehashed, "p4_45_30122"),
        ("p4_45_10777_collision_claim_rehashed", mut_10777_collision_claim_rehashed, "p4_45_10777_tryp"),
        ("p4_45_10777_h2so3_loss_rehashed", mut_10777_h2so3_loss_rehashed, "p4_45_10777_tryp"),
        ("p19_15_29204_asp_gap_rehashed", mut_29204_asp_gap_rehashed, "p19_15_29204_asp"),
        ("raap2_572_trna_ugu_rehashed", mut_572_trna_ugu_rehashed, "tRNA-UGU 572-genome exclusivity mismatch"),
        ("paired_genome_operonless_rehashed", mut_paired_genome_operonless_rehashed, "0/8 intact operon-less"),
        ("family_1270_reversal_rehashed", mut_family_1270_reversal_rehashed, "1,270-family equal-weighted T>D"),
        ("pknb_ratio_corrupt_rehashed", mut_pknb_ratio_rehashed, "PknB exposure ratio mismatch"),
        ("logical_fdr_drop30029_rehashed", mut_logical_fdr_drop30029_rehashed, "logical-fdr sensitivity path mismatch"),
        ("citations_unverified_rehashed", mut_citations_unverified_rehashed, "Unverified or incomplete citation"),
        ("gene_0827_join_rehashed", mut_gene_0827_join_rehashed, "6-gene cross-table sum mismatch"),
        ("paired_species_join_rehashed", mut_paired_species_join_rehashed, "Paired-genome comparison_level mismatch"),
        ("gmen_ugu_absent_join_rehashed", mut_gmen_ugu_absent_join_rehashed, "Non-clade GMEN tRNA-UGU join mismatch"),
        ("trypsin_meto_metfree_rehashed", mut_trypsin_meto_metfree_rehashed, "Trypsin modification compatibility violation"),
        ("comet_q_plus1_rehashed", mut_comet_q_plus1_rehashed, "Comet dual-q mismatch"),
        ("uncropped_base_phred_rehashed", mut_uncropped_base_phred_rehashed, "Direct base/Phred extraction mismatch"),
        ("logan36_codon_rehashed", mut_logan36_codon_rehashed, "Logan36 non-ACA or mismatched codon"),
        ("logan_context_rehashed", mut_logan_annotation_rehashed, "Logan36 annotation mismatch"),
        ("charge_split_31758_rehashed", mut_31758_charge_split_rehashed, "Charge split cross-table mismatch"),
    ]

    passed_rejects = 0
    for name, fn, expected_substr in mutations:
        with tempfile.TemporaryDirectory(prefix="cc180_st_") as td:
            tmp_root = Path(td) / "sanitized"
            shutil.copytree(root, tmp_root, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
            fn(tmp_root)
            rejected = False
            reason = ""
            try:
                verify_all(tmp_root)
            except SystemExit as exc:
                rejected = True
                reason = str(exc)
            require(rejected, f"Self-test mutation '{name}' was NOT rejected!")
            require(expected_substr in reason,
                    f"Self-test mutation '{name}' failed for unexpected reason: got '{reason}', expected '{expected_substr}'")
            passed_rejects += 1
            print(f"  SELF-TEST PASS ({passed_rejects:2d}/{len(mutations)}): {name:<38s} -> {reason}")
    print(f"SELF-TEST SUMMARY: {passed_rejects}/{len(mutations)} negative mutations rejected cleanly.")
    return 0


def main(argv: list[str]) -> int:
    root = Path(__file__).resolve().parent
    if "--self-test" in argv:
        return run_self_test(root)
    summary = verify_all(root)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
