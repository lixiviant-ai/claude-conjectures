#!/usr/bin/env python3
"""Standalone offline verifier for Claude Conjecture #163 (YgiB tail mass audit).

Runs cleanly under `python -B -I -O verify_conjecture_163.py` using Python >=3.10
standard library only. Zero external packages, zero network calls, zero bare asserts.
"""
from __future__ import annotations

import argparse
import bisect
import collections
import csv
import hashlib
import io
import itertools
import json
import shutil
import statistics
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

# Support isolated mode (-I) by explicitly prepending script directory to sys.path.
script_root = Path(__file__).resolve().parent
if str(script_root) not in sys.path:
    sys.path.insert(0, str(script_root))

from baselines import chain_math, konig, localization
from baselines.chain_math import CheckError, require

allowed_top_files = {
    "verify_conjecture_163.py",
    "sha256_manifest.json",
    "README.md",
    "DATA_PROVENANCE.md",
}
allowed_top_dirs = {"inputs", "results", "baselines", "figures"}
allowed_figure_exts = {".png", ".svg", ".pdf", ".webp", ".json"}
manifest_dirs = ("inputs", "results", "baselines")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_json(path: Path) -> object:
    return json.loads(path.read_text(encoding="utf-8"))


def emit(quiet: bool, msg: str) -> None:
    if not quiet:
        print(msg)


def lin_quantile(vals: list[float], p: float) -> float:
    s = sorted(vals)
    k = (len(s) - 1) * p
    f = int(k)
    c = min(f + 1, len(s) - 1)
    return s[f] + (s[c] - s[f]) * (k - f)


def short_scan_key(uid: str) -> str:
    return uid.replace("Ecoli_FAIMS_AC_", "")


def verify_manifest_and_hygiene(root: Path, quiet: bool) -> None:
    """Block 1: Exact manifest membership, SHA-256, LF hygiene, and public-folder allowlist."""
    emit(quiet, "\n[Block 1] Manifest integrity & public-folder hygiene [checked_against_stored_summary]")
    for p in root.rglob("*"):
        if p.name == "__pycache__" or p.suffix == ".pyc":
            raise CheckError(f"disallowed bytecode artifact present: {p.relative_to(root)}")

    for entry in sorted(root.iterdir()):
        if entry.is_dir():
            require(entry.name in allowed_top_dirs, f"unexpected top-level directory: {entry.name}")
            if entry.name == "figures":
                for fp in entry.rglob("*"):
                    if fp.is_file():
                        require(
                            fp.suffix.lower() in allowed_figure_exts and fp.name.count(".") == 1,
                            f"disallowed file inside figures/: {fp.relative_to(root)}",
                        )
        elif entry.is_file():
            require(entry.name in allowed_top_files, f"unexpected rogue top-level file: {entry.name}")

    manifest_path = root / "sha256_manifest.json"
    require(manifest_path.is_file(), "missing sha256_manifest.json")
    manifest_raw = manifest_path.read_bytes()
    require(b"\r\n" not in manifest_raw, "CRLF detected in sha256_manifest.json")
    manifest = json.loads(manifest_raw.decode("utf-8"))
    files_map = manifest.get("files")
    require(isinstance(files_map, dict) and len(files_map) > 0, "invalid manifest files map")

    discovered: set[str] = set()
    for dname in manifest_dirs:
        sub = root / dname
        require(sub.is_dir(), f"missing required directory: {dname}")
        for fp in sorted(sub.rglob("*")):
            if fp.is_file():
                discovered.add(fp.relative_to(root).as_posix())

    expected = set(files_map.keys())
    missing = sorted(expected - discovered)
    extra = sorted(discovered - expected)
    require(not missing, f"manifest files missing: {missing[:5]}")
    require(not extra, f"unlisted files outside manifest: {extra[:5]}")

    for rel in sorted(expected):
        fp = root / rel
        raw = fp.read_bytes()
        entry = files_map[rel]
        require(len(raw) == int(entry["bytes"]), f"byte size mismatch for {rel}: {len(raw)} != {entry['bytes']}")
        digest = sha256_bytes(raw)
        require(digest == entry["sha256"], f"SHA-256 mismatch for {rel}: {digest} != {entry['sha256']}")
        if fp.suffix in (".py", ".tsv", ".json", ".md", ".txt"):
            require(b"\r\n" not in raw, f"CRLF line ending detected in {rel}")

    sources = load_json(root / "inputs" / "2000to20000_sources.json")
    require(isinstance(sources, dict) and len(sources) == 10, "expected 10 upstream source SHA-256s")
    for k, v in sources.items():
        require(isinstance(v, str) and len(v) == 64, f"invalid source sha256 for {k}")

    diff_rows = load_tsv(root / "results" / "native_vs_observations_diff.tsv")
    require(len(diff_rows) == 25, f"expected 25 native diff rows, got {len(diff_rows)}")
    for r in diff_rows:
        require(
            int(r["count_match"]) == 1
            and int(r["dropped_native_count"]) == 0
            and int(r["extra_obs_count"]) == 0
            and float(r["max_ppm"]) == 0.0
            and float(r["selected_ppm_diff"]) == 0.0,
            f"non-zero native centroid diff on {r['run']}:{r['scan']}",
        )

    prov_rows = load_tsv(root / "results" / "native_mzml_provenance.tsv")
    require(len(prov_rows) == 8, f"expected 8 native mzML provenance rows, got {len(prov_rows)}")
    for r in prov_rows:
        require(len(r["sha256"]) == 64 and int(r["bytes"]) > 100_000_000, f"invalid mzML provenance row: {r['run']}")
    tot_ms1 = sum(int(r["n_ms1"]) for r in prov_rows)
    tot_ms2 = sum(int(r["n_ms2"]) for r in prov_rows)
    require(tot_ms1 == 28332 and tot_ms2 == 562935, f"Abele mzML scan totals mismatch: ms1={tot_ms1}, ms2={tot_ms2}")

    meta25 = load_tsv(root / "results" / "native_scan_metadata_25.tsv")
    abele_25 = load_json(root / "inputs" / "abele_25_native_spectra.json")
    require(len(meta25) == 25 and len(abele_25) == 25, "expected 25 Abele metadata & spectra rows")
    abele_map = {(r["run"], int(r["scan"])): r for r in abele_25}
    for r in meta25:
        sp = abele_map[(r["run"], int(r["scan"]))]
        require(
            r["spd"] == sp["spd"]
            and r["species"] == sp["species"]
            and int(r["obs_n"]) == int(sp["n"])
            and int(r["obs_z"]) == int(sp["z"])
            and int(r["native_peaks_total"]) == len(sp["mz"]),
            f"native_scan_metadata_25 mismatch on {r['run']}:{r['scan']}",
        )

    emit(
        quiet,
        f"  [PASS][checked_against_stored_summary] {len(expected)} manifest files exact SHA-256 & LF; "
        f"10 upstream sources pinned; 8 Abele mzML runs (562,935 MS2) & 25/25 native spectra 0.0 ppm exact",
    )


def verify_ec_splits_and_b2_screen(root: Path, quiet: bool) -> None:
    """Block 2: EC 780/781 continuous & discrete oxygen bounds, 25-scan B2 audit & symmetric two-cut sensitivity."""
    emit(quiet, "\n[Block 2] E. cloacae 780/781 oxygen bounds, 25-scan B2 & symmetric two-cut sensitivity [computed_from_native_peaks]")
    abele_25 = load_json(root / "inputs" / "abele_25_native_spectra.json")
    require(isinstance(abele_25, list) and len(abele_25) == 25, "expected 25 Abele spectra")
    by_key = {(r["run"], int(r["scan"])): r for r in abele_25}

    ec_run = "BBM_429_P110_31_MIA_009"
    ec_mzs_frac: dict[int, list[Fraction]] = {}
    for scan_num, fname in [(780, "abele_priority5_peaks_ec780.tsv"), (781, "abele_priority5_peaks_ec781.tsv")]:
        pk_rows = load_tsv(root / "inputs" / fname)
        spec_row = by_key[(ec_run, scan_num)]
        require(len(pk_rows) == len(spec_row["mz"]), f"peak count mismatch for EC {scan_num}")
        mzs_tsv = [Fraction(r["mz"]) for r in pk_rows]
        mzs_json = [Fraction(v) for v in spec_row["mz"]]
        require(mzs_tsv == sorted(mzs_tsv), f"unsorted peaks in EC {scan_num}")
        for a, b in zip(mzs_tsv, mzs_json):
            require(abs(float(a) - float(b)) < 1e-8, f"mz mismatch between TSV and JSON in EC {scan_num}")
        ec_mzs_frac[scan_num] = mzs_tsv

    splits_rows = load_tsv(root / "results" / "native_ec780_781_splits.tsv")
    require(len(splits_rows) == 8, f"expected 8 rows in native_ec780_781_splits.tsv, got {len(splits_rows)}")
    for r in splits_rows:
        sc = int(r["scan"])
        tol = int(r["ppm"])
        n_rep = 3 if sc == 780 else 4
        mzs_f = ec_mzs_frac[sc]
        ref_ev = chain_math.evaluate_cuts(mzs_f, n_rep, chain_math.reference_mask(n_rep), tol, charges=(1, 2))
        alt_ev = chain_math.evaluate_cuts(mzs_f, n_rep, chain_math.swap_repeat2_mask(n_rep), tol, charges=(1, 2))
        ref_key = [(a, b, q, t, h) for a, b, q, t, h, _ in ref_ev]
        alt_key = [(a, b, q, t, h) for a, b, q, t, h, _ in alt_ev]
        sides, pairs = chain_math.score_cuts(ref_ev)
        swap_same = int(ref_key == alt_key)
        spans = chain_math.displacement_intervals(mzs_f, n_rep, tol, charges=(1, 2))
        b_zero = chain_math.interval_support(spans, Fraction(0))
        b_outer = chain_math.max_off_center_support(spans)
        blk = chain_math.enumerate_oxygen_masks(mzs_f, n_rep, tol, unrestricted=False)
        allm = chain_math.enumerate_oxygen_masks(mzs_f, n_rep, tol, unrestricted=True)

        require(swap_same == 1, f"repeat-2 oxygen swap tie broken on EC {sc} at {tol} ppm")
        require(b_zero > b_outer, f"continuous common-displacement dominance failed on EC {sc} at {tol} ppm")
        require(r["primary_charge_range"] == "1+,2+", f"unexpected primary_charge_range on EC {sc}")
        require(
            len(mzs_f) == int(r["native_peaks"])
            and sides == int(r["matched_sides"])
            and pairs == int(r["complete_1plus_pairs"])
            and swap_same == int(r["swap2_identical"])
            and b_zero == int(r["B_score_zero"])
            and b_outer == int(r["B_max_outer"])
            and blk["count"] == int(r["block_count"])
            and blk["max"] == int(r["block_max"])
            and blk["maximizers"] == int(r["block_maximizers"])
            and blk["identical_count"] == int(r["block_identical_count"])
            and blk["identical_masks"] == r["block_identical_masks"]
            and allm["count"] == int(r["all_count"])
            and allm["max"] == int(r["all_max"])
            and allm["maximizers"] == int(r["all_maximizers"])
            and allm["identical_count"] == int(r["all_identical_count"])
            and allm["identical_masks"] == r["all_identical_masks"],
            f"recomputed splits mismatch on EC {sc} at {tol} ppm",
        )

    # Four neutral losses and one water addition across charges 1..4 (3+, 4+ numerical only)
    losses = [
        ("intact", Fraction(0)),
        ("-H2O", -chain_math.water_mass),
        ("-NH3", -chain_math.nh3_mass),
        ("-2H2O", -2 * chain_math.water_mass),
        ("-H2O-NH3", -chain_math.water_mass - chain_math.nh3_mass),
        ("+H2O", chain_math.water_mass),
    ]
    for sc, n_rep in [(780, 3), (781, 4)]:
        mzs_f = ec_mzs_frac[sc]
        for mk in (chain_math.reference_mask(n_rep), chain_math.swap_repeat2_mask(n_rep)):
            for loss_name, dm in losses:
                ev = chain_math.evaluate_cuts(mzs_f, n_rep, mk, 20, charges=(1, 2, 3, 4), loss_dm=dm)
                b2_hits = [x for x in ev if x[0] == "B2"]
                require(len(b2_hits) == 0, f"unexpected B2 hit in EC {sc} ({loss_name}): {b2_hits}")

    b2_rows = load_tsv(root / "results" / "native_b2_all25_scans.tsv")
    require(len(b2_rows) == 100, f"expected 100 rows in native_b2_all25_scans.tsv, got {len(b2_rows)}")
    zero_b2_scans: set[tuple[str, int]] = set()
    for r in b2_rows:
        key = (r["run"], int(r["scan"]))
        spec = by_key[key]
        mzs_f = [Fraction(v) for v in spec["mz"]]
        n_rep = int(spec["n"])
        tol = int(r["ppm"])
        ref12 = chain_math.evaluate_cuts(mzs_f, n_rep, chain_math.reference_mask(n_rep), tol, charges=(1, 2))
        alt12 = chain_math.evaluate_cuts(mzs_f, n_rep, chain_math.swap_repeat2_mask(n_rep), tol, charges=(1, 2))
        ref14 = chain_math.evaluate_cuts(mzs_f, n_rep, chain_math.reference_mask(n_rep), tol, charges=(1, 2, 3, 4))
        alt14 = chain_math.evaluate_cuts(mzs_f, n_rep, chain_math.swap_repeat2_mask(n_rep), tol, charges=(1, 2, 3, 4))
        same12 = int([(a, b, q, t, h) for a, b, q, t, h, _ in ref12] == [(a, b, q, t, h) for a, b, q, t, h, _ in alt12])
        same14 = int([(a, b, q, t, h) for a, b, q, t, h, _ in ref14] == [(a, b, q, t, h) for a, b, q, t, h, _ in alt14])
        ref_b2 = [x for x in ref14 if x[0] == "B2"]
        alt_b2 = [x for x in alt14 if x[0] == "B2"]
        require(
            same12 == int(r["swap2_same_12"])
            and same14 == int(r["swap2_same_14"])
            and (len(ref_b2) > 0) == bool(r["ref_B2_hits_1to4"])
            and (len(alt_b2) > 0) == bool(r["swap_B2_hits_1to4"]),
            f"B2 25-scan audit mismatch on {key} at {tol} ppm",
        )
        if tol == 20 and len(ref_b2) == 0 and len(alt_b2) == 0:
            zero_b2_scans.add(key)
    require(len(zero_b2_scans) == 24, f"expected 24/25 zero-B2 scans, got {len(zero_b2_scans)}")

    pk_lookup = {}
    for sc, fname in [
        (780, "abele_priority5_peaks_ec780.tsv"),
        (781, "abele_priority5_peaks_ec781.tsv"),
        (882, "abele_priority5_peaks_ec882.tsv"),
        (794, "abele_priority5_peaks_kp794.tsv"),
        (797, "abele_priority5_peaks_kp797.tsv"),
    ]:
        rows_p = load_tsv(root / "inputs" / fname)
        pk_lookup[sc] = ([float(x["mz"]) for x in rows_p], [float(x["intensity"]) for x in rows_p])

    matched_rows = load_tsv(root / "results" / "native_ec780_781_matched_ions.tsv")
    require(len(matched_rows) == 42, f"expected 42 rows in native_ec780_781_matched_ions.tsv, got {len(matched_rows)}")
    for r in matched_rows:
        sc = int(r["scan"])
        require(r["cut"] != "B2", f"unexpected B2 row in native_ec780_781_matched_ions.tsv: {r}")
        m_p, i_p = pk_lookup[sc]
        t_mz = float(r["theory_mz"])
        ni = min(range(len(m_p)), key=lambda idx: abs(m_p[idx] - t_mz))
        ppm_calc = (m_p[ni] / t_mz - 1.0) * 1e6
        rk_calc = 1 + sum(1 for v in i_p if v > i_p[ni])
        require(
            abs(m_p[ni] - float(r["observed_mz"])) < 1e-4
            and abs(ppm_calc - float(r["ppm"])) < 0.05
            and rk_calc == int(r["rank"]),
            f"native_ec780_781_matched_ions mismatch on scan {sc} {r['cut']} {r['side']}",
        )

    deep_rows = load_tsv(root / "results" / "native_b2_deep_losses_780_781_797.tsv")
    require(len(deep_rows) == 44, f"expected 44 rows in native_b2_deep_losses_780_781_797.tsv, got {len(deep_rows)}")
    loss_map = dict(losses)
    kp797_within20 = 0
    for r in deep_rows:
        sc = int(r["scan"])
        sp = by_key[(r["run"], sc)]
        n_rep = int(sp["n"])
        prec_z = int(sp["z"])
        m_p, i_p = pk_lookup[sc]
        mk = chain_math.reference_mask(n_rep) if r["model"] == "reference" else chain_math.swap_repeat2_mask(n_rep)
        b2_mass = next(m_val for lbl, side_lbl, m_val in chain_math.cuts(n_rep, mk) if lbl == "B2" and side_lbl == r["side"])
        t_calc = float((b2_mass + loss_map[r["loss"]]) / int(r["z"]) + chain_math.proton_mass)
        t_mz = float(r["theory_mz"])
        ni = min(range(len(m_p)), key=lambda idx: abs(m_p[idx] - t_mz))
        ppm_calc = (m_p[ni] / t_mz - 1.0) * 1e6
        rk_calc = 1 + sum(1 for v in i_p if v > i_p[ni])
        rel_bpi_calc = 100.0 * i_p[ni] / max(i_p)
        sn_med_calc = i_p[ni] / statistics.median(i_p)
        exp_cscope = "primary_le_precursor_z" if int(r["z"]) <= prec_z else "numerical_only_gt_precursor_z"
        exp_mclass = "intact" if r["loss"] == "intact" else ("water_addition" if r["loss"] == "+H2O" else "neutral_loss")
        require(
            int(r["n"]) == n_rep
            and abs(t_calc - t_mz) < 1e-5
            and abs(m_p[ni] - float(r["nearest_mz"])) < 1e-4
            and abs(ppm_calc - float(r["error_ppm"])) < 0.05
            and abs(i_p[ni] - float(r["intensity"])) < 0.02
            and rk_calc == int(r["rank"])
            and abs(rel_bpi_calc - float(r["rel_pct_bpi"])) < 0.002
            and abs(sn_med_calc - float(r["sn_vs_median"])) < 0.02
            and r["charge_scope"] == exp_cscope
            and r["mass_change_class"] == exp_mclass,
            f"native_b2_deep_losses mismatch on scan {sc} {r['model']} {r['side']} {r['loss']} z={r['z']}",
        )
        if sc in (780, 781):
            require(abs(float(r["error_ppm"])) > 1000.0, f"unexpected near-B2 hit on EC {sc}: {r['error_ppm']} ppm")
        elif sc == 797 and abs(float(r["error_ppm"])) <= 20.0:
            kp797_within20 += 1
    require(kp797_within20 == 2, f"expected exactly 2 KP 797 B2 deep rows <=20 ppm, got {kp797_within20}")

    sweep_rows = load_tsv(root / "results" / "native_all_smgg34_ms2_across_8runs.tsv")
    require(len(sweep_rows) == 30, f"expected 30 rows in native_all_smgg34_ms2_across_8runs.tsv, got {len(sweep_rows)}")
    in_obs = [r for r in sweep_rows if int(r["in_observations_json"]) == 1]
    not_obs = [r for r in sweep_rows if int(r["in_observations_json"]) == 0]
    require(len(in_obs) == 25 and len(not_obs) == 5, f"expected 25 in-obs + 5 late scans, got {len(in_obs)}+{len(not_obs)}")
    require(all(float(r["rt"]) > 20.0 and not r["ref_B2_10ppm_1to4"] for r in not_obs), "unexpected early missed scan or B2 hit in 8-run sweep")
    b2_sweep = [r for r in sweep_rows if r["ref_B2_10ppm_1to4"]]
    require(len(b2_sweep) == 1 and int(b2_sweep[0]["scan"]) == 797, f"expected only KP 797 with ref B2 in 8-run sweep, got {len(b2_sweep)}")

    # Symmetric two-cut internal-ion sensitivity recomputed from all 25 native Abele spectra
    s_f = float(chain_math.spermidine_mass)
    r_f = float(chain_math.repeat_mass)
    m_smgg = float(chain_math.smgg_mass)
    cap_f = s_f - float(chain_math.water_mass)
    o_f = float(chain_math.mass_o)
    p_f = float(chain_math.proton_mass)
    iso_f = float(chain_math.iso_step)

    def chain_nodes(n_rep: int, mk: tuple[int, ...]):
        for j in range(1, 2 * n_rep + 1):
            val = m_smgg + cap_f + (j // 2) * r_f - (0.0 if j % 2 else s_f) + o_f * (sum(mk[:j]) - j // 2)
            yield ("A" if j % 2 else "B") + str(j // 2), val

    b_pref = [("b" + str(i), sum(konig.aa_mass_f[ch] for ch in "SMGG"[:i])) for i in (1, 2, 3)]
    calc_sens = []
    calc_diff = []
    for sp in abele_25:
        x = [float(v) for v in sp["mz"]]
        n_rep = int(sp["n"])
        z = int(sp["z"])
        sc = int(sp["scan"])
        total = m_smgg + cap_f + r_f * n_rep
        ref_mk = (0,) + (1, 0) * n_rep
        alt_mk = (0, 1, 0, 0, 1) + (1, 0) * (n_rep - 2)
        pinfo = pk_lookup.get(sc) if sc in (780, 781, 882, 794, 797) else None
        p_med = statistics.median(pinfo[1]) if pinfo is not None else None

        def hit_set(mk, tol_ppm, internal):
            nodes = list(chain_nodes(n_rep, mk))
            if internal:
                nodes = b_pref + nodes
            outer = [(u + "-0", v) for u, v in nodes] + [("T-" + u, total - v) for u, v in nodes]
            if internal:
                outer += [(u + "-" + a1, v - b) for (a1, b), (u, v) in itertools.combinations(nodes, 2)]
            out = set()
            for name, m_v in outer:
                for q in range(1, z + 1):
                    t_v = p_f + m_v / q
                    if 100.0 <= t_v <= 1800.0:
                        for idx in konig.find_mz_range(x, t_v, tol_ppm):
                            out.add((name, q, idx, round(t_v, 7)))
            return out

        for tol in (5, 10, 15, 20):
            for two in (False, True):
                left = hit_set(ref_mk, tol, two)
                right = hit_set(alt_mk, tol, two)
                lp = {j for _, _, j, _ in left}
                rp = {j for _, _, j, _ in right}
                calc_sens.append((sp["run"], sc, n_rep, z, tol, int(two), len(lp), len(rp), len(left - right), len(right - left)))
                for mdl, own, rival_p in (("ref", left - right, rp), ("swap", right - left, lp)):
                    for name, q, idx, t_v in sorted(own):
                        rk = (1 + sum(1 for v in pinfo[1] if v > pinfo[1][idx])) if pinfo is not None else None
                        rmed = (pinfo[1][idx] / p_med) if pinfo is not None and p_med else None
                        calc_diff.append((
                            sp["run"], sc, n_rep, z, tol, int(two), mdl, name, q, idx,
                            t_v, x[idx], round((x[idx] / t_v - 1.0) * 1e6, 4),
                            int(bool(konig.find_mz_range(x, t_v + iso_f / q, tol))),
                            int(idx not in rival_p), rk, len(x), rmed,
                        ))

    sens_rows = load_tsv(root / "results" / "native_symmetric_twocut_sensitivity.tsv")
    diff_twocut = load_tsv(root / "results" / "native_symmetric_twocut_differences.tsv")
    require(len(sens_rows) == 200 and len(sens_rows) == len(calc_sens), f"symmetric two-cut sensitivity row count mismatch: {len(sens_rows)}")
    require(len(diff_twocut) == 71 and len(diff_twocut) == len(calc_diff), f"symmetric two-cut differences row count mismatch: {len(diff_twocut)}")
    for r, c in zip(sens_rows, calc_sens):
        got = (
            r["run"], int(r["scan"]), int(r["repeats"]), int(r["z"]), int(r["ppm"]), int(r["expanded"]),
            int(r["ref_peaks"]), int(r["swap_peaks"]), int(r["ref_unique_assignments"]), int(r["swap_unique_assignments"]),
        )
        require(got == c, f"native_symmetric_twocut_sensitivity mismatch: {got} != {c}")
    for r, c in zip(diff_twocut, calc_diff):
        require(
            r["run"] == c[0]
            and int(r["scan"]) == c[1]
            and int(r["repeats"]) == c[2]
            and int(r["z"]) == c[3]
            and int(r["ppm"]) == c[4]
            and int(r["expanded"]) == c[5]
            and r["model"] == c[6]
            and r["cut"] == c[7]
            and int(r["charge"]) == c[8]
            and int(r["index"]) == c[9]
            and abs(float(r["theory"]) - c[10]) < 1e-6
            and abs(float(r["mz"]) - c[11]) < 1e-6
            and abs(float(r["ppm_error"]) - c[12]) < 1e-3
            and int(r["plus_one"]) == c[13]
            and int(r["exclusive_peak"]) == c[14]
            and ((c[15] is None and r["rank"] == "") or (c[15] is not None and int(r["rank"]) == c[15]))
            and int(r["total_peaks"]) == c[16]
            and ((c[17] is None and r["ratio_median"] == "") or (c[17] is not None and abs(float(r["ratio_median"]) - c[17]) < 0.002)),
            f"native_symmetric_twocut_differences mismatch on {r['run']}:{r['scan']} {r['cut']}",
        )
    # Lock key symmetric two-cut outcomes: KP 797 loses exclusive under expanded=1; KP 794 gains peak 126 (B2-b2 1+)
    kp794_10_exp = next(r for r in sens_rows if int(r["scan"]) == 794 and int(r["ppm"]) == 10 and int(r["expanded"]) == 1)
    require(int(kp794_10_exp["ref_peaks"]) == 25 and int(kp794_10_exp["swap_peaks"]) == 24, "KP 794 expanded 25 vs 24 peak check failed")
    kp794_b2b2 = [r for r in diff_twocut if int(r["scan"]) == 794 and r["cut"] == "B2-b2" and int(r["charge"]) == 1 and int(r["exclusive_peak"]) == 1]
    require(len(kp794_b2b2) == 4 and all(int(r["index"]) == 126 and int(r["rank"]) == 114 and int(r["plus_one"]) == 0 for r in kp794_b2b2), "KP 794 B2-b2 peak 126 invariant broken")
    kp797_exp_excl = [r for r in diff_twocut if int(r["scan"]) == 797 and int(r["expanded"]) == 1 and int(r["exclusive_peak"]) == 1]
    require(len(kp797_exp_excl) == 0, "KP 797 should have zero exclusive peaks under symmetric two-cut expansion")
    ec_exp_ties = [r for r in sens_rows if int(r["scan"]) in (780, 781) and int(r["expanded"]) == 1]
    require(all(int(r["ref_peaks"]) == int(r["swap_peaks"]) for r in ec_exp_ties), "EC 780/781 tie broken under symmetric two-cut expansion")

    emit(
        quiet,
        "  [PASS][computed_from_native_peaks] EC 780 (2/8 block, 2-6/35 all) & EC 781 (2-4/16 block, 2-12/126 all) exact; "
        "42 matched ions, 44 deep B2 rows, 24/25 zero-B2, 200 two-cut sensitivity & 71 difference rows exact (KP 797 loses exclusive, KP 794 gains peak 126)",
    )


def verify_kp797_hostile_audit(root: Path, quiet: bool) -> None:
    """Block 3: K. pneumoniae 797 singlet rank/median/zero-isotope & exact two-cut A3-B1 invariance."""
    emit(quiet, "\n[Block 3] K. pneumoniae 797 B2 singlet & swap-invariant A3-B1 audit [computed_from_native_peaks]")
    pk_rows = load_tsv(root / "inputs" / "abele_priority5_peaks_kp797.tsv")
    require(len(pk_rows) == 70, f"expected 70 native peaks in KP 797, got {len(pk_rows)}")
    mzs = [float(r["mz"]) for r in pk_rows]
    ints = [float(r["intensity"]) for r in pk_rows]
    med_int = statistics.median(ints)
    bpi = max(ints)

    target_b2 = float(chain_math.spermidine_mass + 2 * chain_math.repeat_mass + chain_math.proton_mass)
    idx = min(range(len(mzs)), key=lambda i: abs(mzs[i] - target_b2))
    obs_mz = mzs[idx]
    obs_int = ints[idx]
    ppm = (obs_mz / target_b2 - 1.0) * 1e6
    rank = 1 + sum(1 for v in ints if v > obs_int)
    rel_pct = 100.0 * obs_int / bpi
    sn_med = obs_int / med_int

    require(abs(ppm) < 2.0, f"KP 797 632.481 peak drifted: {ppm:+.3f} ppm")
    require(rank == 43 and sn_med < 1.0 and abs(sn_med - 0.818) < 0.005, f"KP 797 rank/median mismatch: rank={rank}, sn={sn_med:.4f}")

    iso_f = float(chain_math.iso_step)
    for z_ch in (1, 2, 3):
        iso_t = obs_mz + iso_f / z_ch
        lo = bisect.bisect_left(mzs, iso_t * (1.0 - 20e-6))
        hi = bisect.bisect_right(mzs, iso_t * (1.0 + 20e-6))
        require(lo == hi, f"unexpected M+1 isotope at z={z_ch}+ for KP 797 632.481 peak")

    a3_b1_ref = chain_math.two_cut_a3_minus_b1_neutral(4, chain_math.reference_mask(4))
    a3_b1_swap = chain_math.two_cut_a3_minus_b1_neutral(4, chain_math.swap_repeat2_mask(4))
    s_plus_2r = chain_math.spermidine_mass + 2 * chain_math.repeat_mass
    require(a3_b1_ref == s_plus_2r and a3_b1_swap == s_plus_2r, "A3 - B1 exact formula invariance violated under repeat-2 swap")

    audit_rows = load_tsv(root / "results" / "native_kp797_deep_audit.tsv")
    b2_row = next(r for r in audit_rows if r["ion_label"].startswith("B2_chain_ref_1+"))
    require(
        int(b2_row["rank"]) == rank
        and int(b2_row["total_peaks"]) == len(pk_rows)
        and abs(float(b2_row["sn_vs_median"]) - sn_med) < 0.002
        and abs(float(b2_row["rel_pct_bpi"]) - rel_pct) < 0.002
        and b2_row["iso_1plus"] == "none"
        and b2_row["iso_2plus"] == "none"
        and b2_row["iso_3plus"] == "none",
        "native_kp797_deep_audit.tsv mismatch against native peaks",
    )
    emit(
        quiet,
        f"  [PASS][computed_from_native_peaks] KP 797 632.481079 ({ppm:+.3f} ppm): rank {rank}/70, "
        f"{rel_pct:.3f}% BPI, {sn_med:.3f}x median, 0 isotopes (1+/2+/3+); exact A3-B1 == S+2R invariant under swap",
    )


def verify_kp794_and_ec882_balance(root: Path, quiet: bool) -> None:
    """Block 4: K. pneumoniae 794 dual terminal mass balance & E. cloacae 38-SPD scan 882."""
    emit(quiet, "\n[Block 4] K. pneumoniae 794 terminal localization balance & E. cloacae 882 [computed_from_native_peaks]")
    pk794 = load_tsv(root / "inputs" / "abele_priority5_peaks_kp794.tsv")
    require(len(pk794) == 136, f"expected 136 peaks in KP 794, got {len(pk794)}")
    mzs_f = [Fraction(r["mz"]) for r in pk794]
    mzs = [float(r["mz"]) for r in pk794]
    ints = [float(r["intensity"]) for r in pk794]
    med_int = statistics.median(ints)
    iso_f = float(chain_math.iso_step)

    bal_rows = load_tsv(root / "results" / "native_kp794_balance_audit.tsv")
    require(len(bal_rows) == 2, "expected 2 rows in native_kp794_balance_audit.tsv")

    for k, row in zip((2, 3), bal_rows):
        b_neu = chain_math.smgg_mass - chain_math.water_mass - (4 - k) * chain_math.aa_masses["G"]
        y_neu = chain_math.smgg_mass + chain_math.shift_4rep - b_neu
        tb = b_neu + chain_math.proton_mass
        ty = y_neu / 3 + chain_math.proton_mass
        bh = chain_math.hits_frac(mzs_f, tb, 10)
        yh = chain_math.hits_frac(mzs_f, ty, 10)
        require(len(bh) == 1 and len(yh) == 1, f"missing b{k}/y{4-k} complement in KP 794")
        bi, yi = bh[0], yh[0]
        add_da = mzs_f[bi] + 3 * mzs_f[yi] - 4 * chain_math.proton_mass - chain_math.smgg_mass
        diff_da = add_da - chain_math.shift_4rep
        require(abs(float(diff_da)) < 0.001, f"KP 794 shift balance off by {float(diff_da):+.6f} Da")
        b_rank = 1 + sum(1 for v in ints if v > ints[bi])
        y_rank = 1 + sum(1 for v in ints if v > ints[yi])
        for step in (1, 2) if k == 3 else (1, 2, 3):
            iso_t = mzs[yi] + step * iso_f / 3.0
            lo = bisect.bisect_left(mzs, iso_t * (1.0 - 15e-6))
            hi = bisect.bisect_right(mzs, iso_t * (1.0 + 15e-6))
            require(hi > lo, f"missing 3+ M+{step} isotope on KP 794 y{4-k}")
        require(
            abs(float(add_da) - float(row["reconstructed_add_Da"])) < 1e-5
            and b_rank == int(row["b_rank"])
            and y_rank == int(row["y_rank"]),
            f"KP 794 balance table mismatch for break {row['break']}",
        )
        if k == 2:
            require(y_rank == 1, f"expected KP 794 y2 3+ rank 1, got {y_rank}")
        else:
            require(y_rank == 6 and b_rank == 84 and ints[bi] < med_int, "KP 794 SMG/G rank check failed")

    pk882 = load_tsv(root / "inputs" / "abele_priority5_peaks_ec882.tsv")
    require(len(pk882) == 19, f"expected 19 peaks in EC 882, got {len(pk882)}")
    mzs882 = [float(r["mz"]) for r in pk882]
    ints882 = [float(r["intensity"]) for r in pk882]
    ty2 = float((chain_math.smgg_mass - (chain_math.smgg_mass - chain_math.water_mass - 2 * chain_math.aa_masses["G"]) + chain_math.shift_4rep) / 3 + chain_math.proton_mass)
    ty1 = float((chain_math.smgg_mass - (chain_math.smgg_mass - chain_math.water_mass - chain_math.aa_masses["G"]) + chain_math.shift_4rep) / 3 + chain_math.proton_mass)
    i_y2 = min(range(len(mzs882)), key=lambda i: abs(mzs882[i] - ty2))
    ppm_y2 = (mzs882[i_y2] / ty2 - 1.0) * 1e6
    rank_y2 = 1 + sum(1 for v in ints882 if v > ints882[i_y2])
    require(abs(ppm_y2) < 2.0 and rank_y2 == 1, f"EC 882 y2 3+ check failed: ppm={ppm_y2:+.2f}, rank={rank_y2}")
    for step in (1, 2):
        it = mzs882[i_y2] + step * iso_f / 3.0
        require(any(abs((x / it - 1.0) * 1e6) <= 15.0 for x in mzs882), f"EC 882 missing y2 3+ M+{step}")
    require(not any(abs((x / ty1 - 1.0) * 1e6) <= 10.0 for x in mzs882), "unexpected y1 3+ <=10 ppm in EC 882")

    emit(
        quiet,
        "  [PASS][computed_from_native_peaks] KP 794 SM/GG=1099.780604 Da (y2 rk 1, 4-pk 3+ ladder) & "
        "SMG/G=1099.780924 Da (y1 rk 6, b3 rk 84 sub-median); EC 882 y2 rk 1 (3-pk 3+ ladder, no y1 <=10 ppm)",
    )


def verify_xic_and_abele_denominators(root: Path, quiet: bool) -> None:
    """Block 5: Full XIC display-field derivation, 9 within-run apex pairs, KP ratio summary & Abele SPD denominators."""
    emit(quiet, "\n[Block 5] XIC full display-field recomputation, 9 within-run apex pairs, KP ratio & Abele SPD denominators [computed_from_native_peaks]")
    xic_raw = load_tsv(root / "inputs" / "abele_xic_smgg_all8runs.tsv")
    require(len(xic_raw) > 1000, f"unexpectedly small XIC trace table: {len(xic_raw)} rows")

    by_rt: dict[tuple[str, str], list[dict[str, str]]] = collections.defaultdict(list)
    traces: dict[tuple[str, int], dict[int, dict[int, tuple[float, float, float]]]] = collections.defaultdict(
        lambda: collections.defaultdict(dict)
    )
    for r in xic_raw:
        m1 = float(r["M1_iso_intensity"])
        if m1 > 0.0:
            by_rt[(r["run"], r["target_label"])].append(r)
            if int(r["n_repeats"]) in (3, 4):
                sc = int(r["ms1_scan"])
                tr_map = traces[(r["run"], int(r["z"]))][int(r["n_repeats"])]
                require(sc not in tr_map, f"duplicate MS1 scan {sc} in XIC input")
                tr_map[sc] = (float(r["intensity"]), float(r["rt"]), m1)

    # Probe #4 guard: derive EVERY display column of native_xic_coelution_summary.tsv directly from xic_raw!
    xic_sum = load_tsv(root / "results" / "native_xic_coelution_summary.tsv")
    require(len(xic_sum) == 31, f"expected 31 XIC summary rows, got {len(xic_sum)}")
    for row in xic_sum:
        key = (row["run"], row["target"])
        pts = by_rt.get(key, [])
        require(len(pts) == int(row["n_ms1_with_M1"]), f"XIC point count mismatch for {key}")
        ap = max(pts, key=lambda r: float(r["intensity"]))
        m0 = float(ap["intensity"])
        m1 = float(ap["M1_iso_intensity"])
        rt_ap = float(ap["rt"])
        ppm_ap = float(ap["ppm"])
        above = [float(r["rt"]) for r in pts if float(r["intensity"]) >= 0.5 * m0]
        flo, fhi = min(above), max(above)
        fsec = (fhi - flo) * 60.0
        require(
            int(ap["ms1_scan"]) == int(row["apex_ms1_scan"])
            and abs(rt_ap - float(row["apex_rt_min"])) < 1e-4
            and abs(m0 - float(row["apex_M0_int"])) < 0.2
            and abs(m1 - float(row["apex_M1_int"])) < 0.2
            and abs((m1 / m0) - float(row["M1_M0_ratio"])) < 0.002
            and abs(ppm_ap - float(row["apex_ppm"])) < 0.02
            and abs(flo - float(row["fwhm_lo_min"])) < 1e-4
            and abs(fhi - float(row["fwhm_hi_min"])) < 1e-4
            and abs(fsec - float(row["fwhm_sec"])) < 0.02,
            f"XIC summary display-field mismatch for {key}: M0={m0:.1f} vs {row['apex_M0_int']}, M1={m1:.1f} vs {row['apex_M1_int']}",
        )

    # Recompute all 9 within-run same-charge apex pairs directly from xic_raw
    man = load_tsv(root / "results" / "abele_diversity_manifest.tsv")
    require(len(man) == 1020, f"expected 1020 manifest rows, got {len(man)}")
    run_info = {r["run"]: (r["ground_truth_species"], r["spd"]) for r in man}

    def xic_cent(xs: dict[int, tuple[float, float, float]]) -> float:
        return sum(i * t for i, t, _ in xs.values()) / sum(i for i, _, _ in xs.values())

    pair_rows = load_tsv(root / "results" / "native_xic_within_run_apex_pairs.tsv")
    expected_pairs = []
    for (run, z), tr in sorted(traces.items()):
        if len(tr) != 2:
            continue
        u, v = tr[3], tr[4]
        i = max(u, key=lambda sc: u[sc][0])
        j = max(v, key=lambda sc: v[sc][0])
        i1 = max(u, key=lambda sc: u[sc][2])
        j1 = max(v, key=lambda sc: v[sc][2])
        both = sorted(u.keys() & v.keys())
        m0_d = round((u[i][1] - v[j][1]) * 60.0, 5)
        m1_d = round((u[i1][1] - v[j1][1]) * 60.0, 5)
        cent_d = round((xic_cent(u) - xic_cent(v)) * 60.0, 5)
        order = "n3_earlier" if m0_d < 0 else ("n3_later" if m0_d > 0 else "tied")
        sp_name, spd_val = run_info[run]
        expected_pairs.append((run, sp_name, spd_val, z, len(u), len(v), len(both), i, j, u[i][0], v[j][0], m0_d, m1_d, cent_d, order))
    require(len(pair_rows) == 9 and len(expected_pairs) == 9, f"expected 9 within-run apex pairs, got {len(pair_rows)}")
    for r, exp in zip(pair_rows, expected_pairs):
        require(
            r["run"] == exp[0]
            and r["species"] == exp[1]
            and r["spd"] == exp[2]
            and int(r["charge"]) == exp[3]
            and int(r["N3"]) == exp[4]
            and int(r["N4"]) == exp[5]
            and int(r["common"]) == exp[6]
            and int(r["scan3"]) == exp[7]
            and int(r["scan4"]) == exp[8]
            and abs(float(r["height3"]) - exp[9]) < 0.05
            and abs(float(r["height4"]) - exp[10]) < 0.05
            and abs(float(r["M0_delta_s"]) - exp[11]) < 1e-4
            and abs(float(r["M1_delta_s"]) - exp[12]) < 1e-4
            and abs(float(r["centroid_delta_s"]) - exp[13]) < 1e-4
            and r["M0_order"] == exp[14],
            f"native_xic_within_run_apex_pairs mismatch on {r['run']} z={r['charge']}",
        )
    n_earlier = sum(1 for r in pair_rows if r["M0_order"] == "n3_earlier")
    n_later = sum(1 for r in pair_rows if r["M0_order"] == "n3_later")
    n_tied = sum(1 for r in pair_rows if r["M0_order"] == "tied")
    require((n_earlier, n_later, n_tied) == (5, 3, 1), f"expected 5 earlier / 3 later / 1 tied, got {(n_earlier, n_later, n_tied)}")

    # Recompute all 8 rows of native_xic_kp_ratio_summary.tsv directly from xic_raw
    kp_rows = load_tsv(root / "results" / "native_xic_kp_ratio_summary.tsv")
    require(len(kp_rows) == 8, f"expected 8 rows in native_xic_kp_ratio_summary.tsv, got {len(kp_rows)}")
    for r in kp_rows:
        m1_req = int(r["M1_required"])
        thresh = float(r["min_both_exclusive"])
        lo, hi = int(r["scan_lo"]), int(r["scan_hi"])
        tr_kp = [
            {
                int(x["ms1_scan"]): float(x["intensity"])
                for x in xic_raw
                if x["run"] == "BBM_440_P110_31_MIA_004_30"
                and x["z"] == "2"
                and int(x["n_repeats"]) == n_rep
                and float(x["intensity"]) > thresh
                and (not m1_req or float(x["M1_iso_intensity"]) > 0.0)
                and lo <= int(x["ms1_scan"]) <= hi
            }
            for n_rep in (3, 4)
        ]
        sc = sorted(tr_kp[0].keys() & tr_kp[1].keys())
        y = [tr_kp[0][s] / tr_kp[1][s] for s in sc]
        inc = sum(b > a for a, b in zip(y, y[1:]))
        require(
            len(sc) == int(r["N"])
            and sc[0] == int(r["first"])
            and sc[-1] == int(r["last"])
            and abs(y[0] - float(r["first_ratio"])) < 1e-6
            and abs(y[-1] - float(r["last_ratio"])) < 1e-6
            and abs((max(y) / min(y)) - float(r["fold_range"])) < 1e-5
            and sc[y.index(max(y))] == int(r["max_scan"])
            and sc[y.index(min(y))] == int(r["min_scan"])
            and inc == int(r["increases"]),
            f"native_xic_kp_ratio_summary mismatch for filter {(m1_req, thresh, lo, hi)}",
        )

    # Recompute Abele 14/38/80-SPD denominator summary + conditional 318/296 bookkeeping identity
    denom_rows = load_tsv(root / "results" / "abele_spd_denominator_summary.tsv")
    require(len(denom_rows) == 3, "expected 3 SPD denominator rows")
    for dr in denom_rows:
        spd = dr["spd"]
        sub = [r for r in man if r["spd"] == spd]
        qc = [r for r in sub if int(r["is_qc"]) == 1]
        non_qc = [r for r in sub if int(r["is_qc"]) == 0]
        uniq_strains = {(r["ground_truth_species"], r["ground_truth_strain"]) for r in non_qc}
        uniq_species = {r["ground_truth_species"] for r in non_qc}
        n_excl_ww = sum(1 for r in non_qc if "wrong_well" not in r["status_flags"])
        n_excl_both = sum(1 for r in non_qc if "wrong_well" not in r["status_flags"] and "no_ref_genome" not in r["status_flags"])
        require(
            len(sub) == int(dr["sheet_runs"])
            and sum(int(r["in_ftp_raw"]) for r in sub) == int(dr["ftp_raw_files"])
            and sum(int(r["in_ccms_peak_mzml"]) for r in sub) == int(dr["ccms_peak_mzml_files"])
            and len(qc) == int(dr["qc_runs"])
            and sum(int(r["in_ccms_peak_mzml"]) for r in qc) == int(dr["qc_with_mzml"])
            and len(non_qc) == int(dr["non_qc_runs"])
            and sum(int(r["in_ccms_peak_mzml"]) for r in non_qc) == int(dr["non_qc_with_mzml"])
            and len(uniq_strains) == int(dr["unique_non_qc_strains"])
            and len(uniq_species) == int(dr["unique_non_qc_species"])
            and n_excl_ww == int(dr["non_qc_excl_wrong_well"])
            and n_excl_both == int(dr["non_qc_excl_wrong_well_and_noref"])
            and sum(int(r["in_metadata_xlsx"]) for r in sub) == int(dr["in_metadata_xlsx"]),
            f"Abele SPD denominator mismatch for {spd}",
        )
    r38 = next(r for r in denom_rows if r["spd"] == "38_SPD")
    g38 = [r for r in man if r["spd"] == "38_SPD"]
    qc_lbls = {(r["ground_truth_species"], r["ground_truth_strain"]) for r in g38 if int(r["is_qc"]) == 1}
    non_qc_lbls = {(r["ground_truth_species"], r["ground_truth_strain"]) for r in g38 if int(r["is_qc"]) == 0}
    require(len(qc_lbls) == 1 and len(non_qc_lbls) == 317 and not (qc_lbls & non_qc_lbls), "38-SPD label disjointness broken")
    sols = [q for q in range(24) if 318 - q + int(q > 0) == 296]
    require(
        sols == [23]
        and int(r38["ftp_raw_files"]) == 340
        and int(r38["non_qc_runs"]) == 317
        and int(r38["non_qc_excl_wrong_well"]) == 315
        and int(r38["non_qc_excl_wrong_well_and_noref"]) == 312
        and int(r38["ccms_peak_mzml_files"]) == 332
        and int(r38["non_qc_with_mzml"]) == 309
        and int(r38["bookkeeping_318_296_qc_solution"]) == 23
        and int(r38["bookkeeping_318_296_non_qc_runs"]) == 295
        and int(r38["bookkeeping_omitted_vs_309_mzml"]) == 14,
        "Abele 38_SPD canonical denominator or bookkeeping identity mismatch",
    )

    emit(
        quiet,
        "  [PASS][computed_from_native_peaks] XIC 31 summary rows (all 10 fields derived), 9 apex pairs (5 earlier / 3 later / 1 tied), "
        "8 KP ratio rows (46 scans 0.903->0.405, 12.012x 707..769, 16/33 rising); 1,020-run SPD manifest & 318/296 bookkeeping (q=23, 295 non-QC, 14 omitted) exact",
    )


def verify_masses_b6_and_paired_shift(root: Path, quiet: bool) -> None:
    """Block 6: YgiB masses, 412 calibrants, 6-window x 4-model paired shifts, and long-form comparison."""
    emit(quiet, "\n[Block 6] YgiB masses, 412 MS1 calibrants, paired shift bounds & 4-model long-form comparison [computed_from_native_peaks]")
    pinned = load_json(root / "inputs" / "pinned_constants_and_sequences.json")
    aa_in = {k: Fraction(v) for k, v in pinned["amino_acid_masses_da"].items()}
    h_in = Fraction(pinned["atomic_masses_da"]["H"])
    o_in = Fraction(pinned["atomic_masses_da"]["O"])
    p_in = Fraction(pinned["atomic_masses_da"]["proton"])
    w_in = 2 * h_in + o_in

    def exact_mass(seq: str) -> Fraction:
        return w_in + sum((aa_in[c] for c in seq), Fraction(0))

    seq38 = pinned["ygib_sequences"]["c_terminal_38mer"]
    seq44_pkt = pinned["ygib_sequences"]["c_terminal_44mer_reference_pktama"]
    seq44_lkt = pinned["ygib_sequences"]["c_terminal_44mer_observed_ilktama"]
    seq44_pktafa = "PKTAFA" + seq38
    m38 = exact_mass(seq38)
    m44_pkt = exact_mass(seq44_pkt)
    m44_lkt = exact_mass(seq44_lkt)
    m44_pktafa = exact_mass(seq44_pktafa)
    require(abs(float(m38) - 3814.869033429) < 1e-7, f"38-mer neutral mass mismatch: {float(m38)}")
    require(abs(float(m44_pkt) - 4414.179151079) < 1e-7, f"PKTAMA 44-mer mass mismatch: {float(m44_pkt)}")
    require(abs(float(m44_lkt) - 4430.210451143) < 1e-7, f"[I/L]KTAMA 44-mer mass mismatch: {float(m44_lkt)}")
    require(abs(float(m44_pkt - m38) - 599.310117650) < 1e-7, "PKTAMA increment mismatch")
    require(abs(float(m44_lkt - m38) - 615.341417714) < 1e-7, "[I/L]KTAMA increment mismatch")

    b6_lkt = exact_mass("LKTAMA") - w_in + p_in
    b6_pkt = exact_mass("PKTAMA") - w_in + p_in
    b6_pktox = b6_pkt + o_in
    require(abs(float(b6_lkt) - 616.348694) < 1e-5, f"b6_LKTAMA 1+ mismatch: {float(b6_lkt)}")
    require(abs(float(b6_pktox) - 616.312309) < 1e-5, f"b6_PKTAMoxA 1+ mismatch: {float(b6_pktox)}")

    kline_specs = load_json(root / "inputs" / "kline_14_recovered_native_spectra.json")
    kline_by_uid = {r["scan_uid"]: r for r in kline_specs}
    iso_f = float(chain_math.iso_step)
    for uid, require_iso in [
        ("Ecoli_FAIMS_AC_bio2_tech1_scan1376", False),
        ("Ecoli_FAIMS_AC_bio2_tech1_scan1377", True),
        ("Ecoli_FAIMS_AC_bio3_tech1_scan1389", True),
    ]:
        mzs = kline_by_uid[uid]["mzs"]
        t_lkt = float(b6_lkt)
        j0 = min(range(len(mzs)), key=lambda i: abs(mzs[i] - t_lkt))
        ppm_lkt = (mzs[j0] / t_lkt - 1.0) * 1e6
        require(abs(ppm_lkt) <= 6.0, f"missing b6_LKTAMA 1+ in {uid}: nearest {ppm_lkt:+.2f} ppm")
        if require_iso:
            tp = t_lkt + iso_f
            require(any(abs((x / tp - 1.0) * 1e6) <= 8.0 for x in mzs), f"missing b6_LKTAMA 1+ M+1 in {uid}")
        for lbl, t_abs in [("b6_PKTAMA", float(b6_pkt)), ("b6_PKTAMoxA", float(b6_pktox))]:
            require(not any(abs((x / t_abs - 1.0) * 1e6) <= 10.0 for x in mzs), f"unexpected {lbl} hit in {uid}")

    # Verify all 412 exported MS1 calibrant rows & full summary-stat parity with pinned_constants_and_sequences.json
    cal_rows = load_tsv(root / "results" / "kline_ms1_calibrants_412.tsv")
    require(len(cal_rows) == 412, f"expected 412 calibrant rows, got {len(cal_rows)}")
    cc_pin = pinned["paired_38_44_calibration"]["calibration_controls"]
    all_ppms = []
    bio2_ppms = []
    for cr in cal_rows:
        require(
            int(cr["iso_k"]) == 0
            and int(cr["by_iso_10ppm"]) >= 25
            and int(cr["seq_len"]) <= 105
            and int(cr["b_10ppm"]) + int(cr["y_10ppm"]) == int(cr["by_10ppm"])
            and int(cr["by_iso_10ppm"]) <= int(cr["by_10ppm"])
            and cr["sign_convention"] == cc_pin["sign_convention"]
            and cr["selection_rule"] == cc_pin["selection_rule"],
            "calibrant selection rule or metadata violated",
        )
        pv = float(cr["prec_ppm"])
        all_ppms.append(pv)
        if cr["run"] == "Ecoli_FAIMS_AC_bio2_tech1":
            bio2_ppms.append(pv)
    require(
        len(all_ppms) == int(cc_pin["n_k0_controls"]) == 412
        and len(bio2_ppms) == int(cc_pin["bio2_tech1_run_local"]["n_k0_controls"]) == 99
        and abs(statistics.median(all_ppms) - float(cc_pin["median_ppm"])) < 0.001
        and abs(lin_quantile(all_ppms, 0.05) - float(cc_pin["q05_ppm"])) < 0.001
        and abs(lin_quantile(all_ppms, 0.95) - float(cc_pin["q95_ppm"])) < 0.001
        and abs(min(all_ppms) - float(cc_pin["min_ppm"])) < 0.001
        and abs(max(all_ppms) - float(cc_pin["max_ppm"])) < 0.001
        and abs(statistics.median(bio2_ppms) - float(cc_pin["bio2_tech1_run_local"]["median_ppm"])) < 0.001
        and abs(lin_quantile(bio2_ppms, 0.05) - float(cc_pin["bio2_tech1_run_local"]["q05_ppm"])) < 0.001
        and abs(lin_quantile(bio2_ppms, 0.95) - float(cc_pin["bio2_tech1_run_local"]["q95_ppm"])) < 0.001
        and abs(min(bio2_ppms) - float(cc_pin["bio2_tech1_run_local"]["min_ppm"])) < 0.001
        and abs(max(bio2_ppms) - float(cc_pin["bio2_tech1_run_local"]["max_ppm"])) < 0.001,
        "kline_ms1_calibrants_412.tsv summary statistics disagree with pinned_constants_and_sequences.json",
    )

    # Recompute all 24 rows (6 windows x 4 hypotheses) of paired_38_44_common_shift_bounds.tsv
    anc = pinned["paired_38_44_calibration"]["bio2_same_run_ms1_anchors"]
    m_obs_38 = Fraction(int(anc["z_38mer"])) * (Fraction(anc["obs_mz_38mer"]) - p_in)
    m_obs_44 = Fraction(int(anc["z_44mer"])) * (Fraction(anc["obs_mz_44mer"]) - p_in)
    bounds_rows = load_tsv(root / "results" / "paired_38_44_common_shift_bounds.tsv")
    require(len(bounds_rows) == 24, f"expected 24 paired-shift rows, got {len(bounds_rows)}")

    hyp_masses = {
        "Ref_PKTAMA_unmod (599.3101 Da)": m44_pkt,
        "Ref_PKTAMA_plus_MetOx (615.3050 Da)": m44_pkt + o_in,
        "Variant_LKTAMA_or_Aat_LeuK181 (615.3414 Da)": m44_lkt,
        "Variant_PKTAFA_M184F (615.3380 Da)": m44_pktafa,
    }
    win_map = {w["label"]: (Fraction(w["eps_lo_ppm"]), Fraction(w["eps_hi_ppm"])) for w in pinned["paired_38_44_calibration"]["calibration_windows_ppm"]}
    for r in bounds_rows:
        eps_lo, eps_hi = win_map[r["calibration_bound"]]
        m44_h = hyp_masses[r["long_form_hypothesis"]]
        res = chain_math.paired_shift_intersection(m_obs_38, m_obs_44, m38, m44_h, eps_lo, eps_hi)
        require(
            abs(float(res["s38_lo"]) - float(r["shift38_lo_Da"])) < 1e-5
            and abs(float(res["s38_hi"]) - float(r["shift38_hi_Da"])) < 1e-5
            and abs(float(res["s44_lo"]) - float(r["shift44_lo_Da"])) < 1e-5
            and abs(float(res["s44_hi"]) - float(r["shift44_hi_Da"])) < 1e-5
            and int(res["nonempty"]) == int(r["intersection_nonempty"])
            and (
                (not res["nonempty"] and r["inter_lo_Da"] == "" and r["inter_hi_Da"] == "")
                or (
                    res["nonempty"]
                    and abs(float(res["inter_lo"]) - float(r["inter_lo_Da"])) < 1e-5
                    and abs(float(res["inter_hi"]) - float(r["inter_hi_Da"])) < 1e-5
                )
            )
            and abs(float(res["gap_da"]) - float(r["gap_Da"])) < 1e-4
            and abs(float(res["obs_inc"]) - float(r["obs_increment_Da"])) < 1e-5
            and abs(float(res["exp_inc"]) - float(r["expected_increment_Da"])) < 1e-5
            and abs(float(res["inc_residual"]) - float(r["increment_residual_Da"])) < 1e-4
            and int(res["contains_4rep"]) == int(r["contains_1099_7805"]),
            f"paired-shift mismatch on {r['calibration_bound']} / {r['long_form_hypothesis']}",
        )
        if "Ref_PKTAMA_unmod" in r["long_form_hypothesis"]:
            require(not res["nonempty"] and float(res["gap_da"]) > 15.9, "PKTAMA should be empty (~16 Da gap)")
        elif "MetOx" in r["long_form_hypothesis"]:
            require(not res["contains_4rep"], "PKTAM(ox)A must never contain 1099.7805 Da")
            if "wide" not in r["calibration_bound"]:
                require(not res["nonempty"], f"PKTAM(ox)A must be empty under {r['calibration_bound']}")
        else:
            require(res["nonempty"] and float(res["gap_da"]) == 0.0, f"{r['long_form_hypothesis']} should be nonempty")

    # Recompute all 12 rows of long_form_extension_comparison.tsv directly from native 44-mer spectra
    lf_rows = load_tsv(root / "results" / "long_form_extension_comparison.tsv")
    require(len(lf_rows) == 12, f"expected 12 rows in long_form_extension_comparison.tsv, got {len(lf_rows)}")
    p_f = float(p_in)
    o_f = float(o_in)
    w_f = float(w_in)
    d_f = float(chain_math.shift_4rep)
    m1_f = float(m_obs_38)
    m2_f = float(m_obs_44)
    m38_f = float(m38)
    expected_ext = {"PKTAMA": "PKTAMA", "P_MetOx": "PKTAMA", "LKTAMA": "LKTAMA", "PKTAFA": "PKTAFA"}
    for r in lf_rows:
        sp = kline_by_uid[r["scan_uid"]]
        mname = r["model"]
        ext = r["extension_seq"]
        require(
            r["scan"] == short_scan_key(r["scan_uid"]) and ext == expected_ext[mname],
            f"long_form_extension_comparison metadata mismatch on {r['scan']} {mname}",
        )
        ad = o_f if mname == "P_MetOx" else 0.0
        g, h = konig.build_filtered_graph(ext + seq38, sp["mzs"], int(sp["z"]), 6.0, mod_delta=d_f)
        if ad:
            other = konig.build_filtered_graph(ext + seq38, sp["mzs"], int(sp["z"]), 6.0, mod_delta=d_f + ad)
            split = konig.build_filtered_graph(ext + seq38, sp["mzs"], int(sp["z"]), 6.0, mod_delta=ad, mod_pos_1based=5)
            g = {
                **{l: v for l, v in g.items() if (l[0] == "b" and int(l[1:]) < 5) or (l[0] == "y" and int(l[1:]) < 40)},
                **{l: v for l, v in other[0].items() if l[0] == "y" and int(l[1:]) >= 40},
                **{l: v for l, v in split[0].items() if l[0] == "b" and int(l[1:]) >= 5},
            }
            h = {
                **{l: v for l, v in h.items() if (l[0] == "b" and int(l[1:]) < 5) or (l[0] == "y" and int(l[1:]) < 40)},
                **{l: v for l, v in other[1].items() if l[0] == "y" and int(l[1:]) >= 40},
                **{l: v for l, v in split[1].items() if l[0] == "b" and int(l[1:]) >= 5},
            }
        th_inc = sum(konig.aa_mass_f[c] for c in ext) + ad
        obs_min_th = (m2_f - m1_f) - th_inc
        long_fixed_ppm = (m2_f / (m38_f + d_f + th_inc) - 1.0) * 1e6
        sym_free_ppm = abs(obs_min_th) * 1e6 / (m1_f + m2_f)
        t_b6 = p_f + th_inc
        ix_b6 = list(konig.find_mz_range(sp["mzs"], t_b6, 6.0))
        j_b6 = max(ix_b6, key=lambda j: sp["intensities"][j]) if ix_b6 else None
        b6_p1 = int(j_b6 is not None and bool(konig.find_mz_range(sp["mzs"], t_b6 + iso_f, 6.0)))
        require(
            konig.aug_score(g) == int(r["mono_score_6ppm"])
            and konig.aug_score(h) == int(r["paired_score_6ppm"])
            and ",".join(sorted(h)) == r["paired_labels_6ppm"]
            and b6_p1 == int(r["b6_has_m_plus_1_6ppm"])
            and abs(th_inc - float(r["predicted_increment_Da"])) < 1e-5
            and abs(obs_min_th - float(r["obs_minus_theory_Da"])) < 1e-4
            and abs(long_fixed_ppm - float(r["long_fixed_error_ppm"])) < 0.01
            and abs(sym_free_ppm - float(r["approx_symmetric_free_threshold_ppm"])) < 0.01
            and abs(t_b6 - float(r["b6_theory_mz"])) < 1e-5
            and (j_b6 is None) == (r["b6_obs_mz"] == "")
            and (j_b6 is None) == (r["b6_ppm_error_6ppm"] == ""),
            f"long_form_extension_comparison mismatch on {r['scan']} {mname}",
        )
        if j_b6 is not None:
            ppm_b6 = (sp["mzs"][j_b6] / t_b6 - 1.0) * 1e6
            require(
                abs(sp["mzs"][j_b6] - float(r["b6_obs_mz"])) < 1e-4
                and abs(ppm_b6 - float(r["b6_ppm_error_6ppm"])) < 0.02,
                f"b6 obs_mz or ppm error mismatch on {r['scan']} {mname}",
            )

    # Verify co-isolated oxidized b6_LKTAM(ox)A 1+ & y42_ox 9+ still present in native scan 1376
    mzs1376 = kline_by_uid["Ecoli_FAIMS_AC_bio2_tech1_scan1376"]["mzs"]
    t_b6_lktox = float(b6_lkt + o_in)
    t_y42_ox9 = float((exact_mass(seq44_lkt[2:]) + o_in + chain_math.shift_4rep) / 9 + p_in)
    require(any(abs((x / t_b6_lktox - 1.0) * 1e6) <= 3.0 for x in mzs1376), "missing co-isolated b6_LKTAM(ox)A 1+ in scan 1376")
    require(any(abs((x / t_y42_ox9 - 1.0) * 1e6) <= 3.0 for x in mzs1376), "missing co-isolated y42_ox 9+ in scan 1376")

    ref_rows = load_tsv(root / "results" / "reference_genomes_and_ygib_sequences.tsv")
    require(len(ref_rows) == 4, f"expected 4 reference genome rows, got {len(ref_rows)}")
    ref_map = {r["accession"]: r for r in ref_rows}
    for acc in ("P0ADT2", "GCF_012974805.1", "GCF_000743255.1", "GCF_000005845.2"):
        require(acc in ref_map and len(ref_map[acc]["sha256"]) == 64, f"missing or invalid reference row {acc}")
    require("0/223 diffs" in ref_map["P0ADT2"]["verification_note"], "P0ADT2 identity note altered")
    for acc in ("GCF_012974805.1", "GCF_000743255.1", "GCF_000005845.2"):
        require("codon 180=CCG(Pro)" in ref_map[acc]["verification_note"], f"reference codon 180 altered in {acc}")

    emit(
        quiet,
        "  [PASS][computed_from_native_peaks] Exact masses, 412 MS1 calibrants (bio2 n=99), 24 paired-shift bounds (6 windows x 4 models), "
        "12 long-form comparisons (I/L vs PKTAFA 16-14, 9-9, 14-12; PKTAFA b6 +1.01/+5.27/+4.28 ppm) & 4 reference genome pins exact",
    )


def verify_kline_diagnostics_and_strain(root: Path, quiet: bool) -> None:
    """Block 7: Kline 14-scan diagnostics, isolation/near-726, open-site competition, continuous charge control & strain typing."""
    emit(quiet, "\n[Block 7] Kline diagnostics, isolation/near-726, open-site competition, continuous charge control & strain typing [computed_from_native_peaks]")
    kline_specs = load_json(root / "inputs" / "kline_14_recovered_native_spectra.json")
    require(len(kline_specs) == 14, f"expected 14 Kline spectra, got {len(kline_specs)}")
    by_uid = {r["scan_uid"]: r for r in kline_specs}
    pinned = load_json(root / "inputs" / "pinned_constants_and_sequences.json")
    iso_f = float(chain_math.iso_step)
    p_f = float(chain_math.proton_mass)
    o_f = float(chain_math.mass_o)
    w_f = float(chain_math.water_mass)
    delta_f = float(chain_math.shift_4rep)

    # 1. Core diagnostic invariants across all 14 native scans
    t_y1_3p = float((chain_math.neutral_peptide_mass("G") + chain_math.shift_4rep) / 3 + chain_math.proton_mass)
    t_y1_2p = float((chain_math.neutral_peptide_mass("G") + chain_math.shift_4rep) / 2 + chain_math.proton_mass)
    t_y1_1p = float(chain_math.neutral_peptide_mass("G") + chain_math.shift_4rep + chain_math.proton_mass)
    t_y2_3p = float((chain_math.neutral_peptide_mass("GG") + chain_math.shift_4rep) / 3 + chain_math.proton_mass)
    t_y4_3p = float((chain_math.neutral_peptide_mass("SMGG") + chain_math.shift_4rep) / 3 + chain_math.proton_mass)
    t_y4_2p = float((chain_math.neutral_peptide_mass("SMGG") + chain_math.shift_4rep) / 2 + chain_math.proton_mass)
    require(t_y1_3p < 400.0, "y1 3+ must lie below 400 m/z acquisition floor")

    y4_iso_cultures: set[str] = set()
    y4_iso_count = 0
    y2_iso_6_count = 0
    y2_iso_6_cult: set[str] = set()
    y2_iso_8_count = 0
    y2_iso_8_cult: set[str] = set()
    for rec in kline_specs:
        mzs = rec["mzs"]
        ints = rec["intensities"]
        bpi = max(ints)
        require(not konig.find_mz_range(mzs, t_y1_3p, 8.0), f"unexpected y1 3+ peak in {rec['scan_uid']}")
        require(not konig.find_mz_range(mzs, t_y1_2p, 8.0), f"unexpected y1 2+ peak in {rec['scan_uid']}")
        require(not konig.find_mz_range(mzs, t_y1_1p, 8.0), f"unexpected y1 1+ peak in {rec['scan_uid']}")
        if rec["form"] == "38mer_4rep":
            if konig.find_mz_range(mzs, t_y4_3p, 6.0) and konig.find_mz_range(mzs, t_y4_3p + iso_f / 3.0, 6.0):
                y4_iso_count += 1
                y4_iso_cultures.add(rec["bio_rep"])
            if konig.find_mz_range(mzs, t_y2_3p, 6.0) and konig.find_mz_range(mzs, t_y2_3p + iso_f / 3.0, 6.0):
                y2_iso_6_count += 1
                y2_iso_6_cult.add(rec["bio_rep"])
            ix2 = list(konig.find_mz_range(mzs, t_y2_3p, 8.0))
            if ix2:
                j2 = max(ix2, key=lambda j: ints[j])
                require(ints[j2] / bpi < 0.01 and ints[j2] < 450.0, f"y2 3+ unexpectedly bright in {rec['scan_uid']}")
                if konig.find_mz_range(mzs, t_y2_3p + iso_f / 3.0, 8.0):
                    y2_iso_8_count += 1
                    y2_iso_8_cult.add(rec["bio_rep"])

    require(y4_iso_count == 5 and len(y4_iso_cultures) == 4, f"y4 3+ paired count mismatch: {y4_iso_count}")
    require(y2_iso_6_count == 3 and len(y2_iso_6_cult) == 2, f"y2 3+ 6ppm paired count mismatch: {y2_iso_6_count}")
    require(y2_iso_8_count == 4 and len(y2_iso_8_cult) == 3, f"y2 3+ 8ppm paired count mismatch: {y2_iso_8_count}")

    for uid in ("Ecoli_FAIMS_AC_bio1_tech1_scan720", "Ecoli_FAIMS_AC_bio2_tech1_scan716", "Ecoli_FAIMS_AC_bio4_tech3_scan700"):
        r = by_uid[uid]
        bp_i = max(range(len(r["intensities"])), key=lambda i: r["intensities"][i])
        require(abs(r["mzs"][bp_i] - 548.664) < 0.003, f"expected 548.664 base peak in {uid}")

    r716 = by_uid["Ecoli_FAIMS_AC_bio2_tech1_scan716"]
    require(not konig.find_mz_range(r716["mzs"], t_y4_2p + iso_f / 2.0, 10.0), "unexpected 2+ M+1 on 716 y4 2+")
    r715 = by_uid["Ecoli_FAIMS_AC_bio3_tech1_scan715"]
    z5_hits = sum(1 for tgt in (725.765, 725.965, 726.166, 726.366, 726.566) if any(abs(x - tgt) <= 0.005 for x in r715["mzs"]))
    require(z5_hits >= 5 and not konig.find_mz_range(r715["mzs"], t_y4_2p + iso_f / 2.0, 10.0), "scan 715 z=5+ envelope check failed")

    # 2. Probe #5 guard: Strain typing AA mass-delta parity + declared ATCC_minus_K12 direction!
    st_rows = load_tsv(root / "results" / "kline_strain_typing_atcc25922_vs_k12.tsv")
    require(len(st_rows) == 18, f"expected 18 strain typing calls, got {len(st_rows)}")
    require(all(r["call"] == "atcc_25922" for r in st_rows), "non-atcc_25922 strain call found")
    require(len({r["run"] for r in st_rows}) == 7, "expected 7 strain-typed runs")
    expected_markers = {
        "rplX": ("A75T (noM)", "A76T", "WP_000729186.1", "NP_417768.1"),
        "rplY": ("I40V,A52V,Q87L", "I40V,A52V,Q87L", "WP_000494186.1", "NP_416690.1"),
        "ygaV": ("A19S,D63G,P98L (noM)", "A20S,D64G,P99L", "WP_000137289.1", "NP_417153.1"),
    }
    for r in st_rows:
        require(r["delta_direction"] == "ATCC_minus_K12", f"invalid delta_direction on {r['run']} {r['gene']}: {r['delta_direction']}")
        exp_diff, exp_cds, exp_aacc, exp_kacc = expected_markers[r["gene"]]
        require(
            r["atcc_vs_k12_diffs"] == exp_diff
            and r["full_cds_k12_to_atcc"] == exp_cds
            and r["atcc_protein_acc"] == exp_aacc
            and r["k12_protein_acc"] == exp_kacc,
            f"strain marker metadata mismatch on {r['run']} {r['gene']}",
        )
        toks = [t.strip() for t in r["atcc_vs_k12_diffs"].replace("(noM)", "").strip().split(",")]
        dm_exact = sum((chain_math.aa_masses[t[-1]] - chain_math.aa_masses[t[0]] for t in toks), Fraction(0))
        require(
            abs(float(dm_exact) - float(r["delta_mass_Da"])) < 0.002,
            f"strain marker delta_mass_Da sign/magnitude mismatch on {r['run']} {r['gene']}: expected {float(dm_exact):+.3f} vs {r['delta_mass_Da']}",
        )

    # 3. 48-file Kline manifest (12/12 FAIMS AC + 1/12 in each other stratum = 15/48)
    m48 = load_tsv(root / "results" / "kline_48file_manifest_and_audit_strata.tsv")
    require(len(m48) == 48, f"expected 48 Kline manifest files, got {len(m48)}")
    scanned = [r for r in m48 if r["audit_status"] == "scanned_full"]
    by_stratum = collections.Counter((r["faims_mode"], r["medium"]) for r in scanned)
    require(
        len(scanned) == 15
        and by_stratum[("FAIMS", "AC")] == 12
        and by_stratum[("FAIMS", "LB")] == 1
        and by_stratum[("noFAIMS", "AC")] == 1
        and by_stratum[("noFAIMS", "LB")] == 1,
        f"unexpected Kline scanned strata breakdown: {dict(by_stratum)}",
    )
    tot_ms2 = sum(int(r["ms2_scans_total"]) for r in scanned)
    tot_38 = sum(int(r["ygib_38mer_scans"]) for r in scanned)
    tot_44 = sum(int(r["ygib_44mer_lktama_scans"]) for r in scanned)
    non_faims_ac_hits = sum(
        int(r["ygib_38mer_scans"]) + int(r["ygib_44mer_lktama_scans"])
        for r in scanned if not (r["faims_mode"] == "FAIMS" and r["medium"] == "AC")
    )
    require(tot_ms2 == 189766 and tot_38 == 11 and tot_44 == 3 and non_faims_ac_hits == 0, "Kline manifest totals mismatch")

    # 4. Master scan table
    master_rows = load_tsv(root / "results" / "kline_recovered_ygib_scans_master.tsv")
    konig_data = load_json(root / "inputs" / "sixframe_konig_bounds_6ppm.json")
    require(len(master_rows) == 14, f"expected 14 master rows, got {len(master_rows)}")
    master_map = {r["scan_uid"]: r for r in master_rows}
    distinct_inj = {r["run"] for r in master_rows}
    distinct_run_form = {(r["run"], r["form"]) for r in master_rows}
    require(len(distinct_inj) == 10 and len(distinct_run_form) == 12, f"expected 10 injections / 12 run-by-form, got {len(distinct_inj)}/{len(distinct_run_form)}")
    for r in master_rows:
        uid = r["scan_uid"]
        sp = by_uid[uid]
        kb = konig_data[uid]["ygib"]
        require(
            abs(float(r["rt_min"]) - float(sp["rt_min"])) < 1e-3
            and int(r["z"]) == int(sp["z"])
            and int(r["n_peaks"]) == len(sp["mzs"])
            and int(r["bipartite_6ppm"]) == int(kb["matching_size"])
            and int(r["iso_bipartite_6ppm"]) == int(kb["iso_matching_size"])
            and int(r["b_6ppm"]) + int(r["y_6ppm"]) == int(r["bipartite_6ppm"]),
            f"kline_recovered_ygib_scans_master mismatch on {uid}",
        )

    # 5. All 183 rows of updated kline_diagnostic_ions_audit.tsv across ALL 14 scans
    diag_rows = load_tsv(root / "results" / "kline_diagnostic_ions_audit.tsv")
    require(len(diag_rows) == 183, f"expected 183 rows in kline_diagnostic_ions_audit.tsv, got {len(diag_rows)}")
    b37_6_paired = 0
    b37_6_m1_gt = 0
    b37_8_m = 0
    b37_8_p = 0
    diag_scan_stats = {}
    for uid, sp in by_uid.items():
        mzs_s = sp["mzs"]
        ints_s = sp["intensities"]
        bi = max(range(len(ints_s)), key=lambda idx: ints_s[idx])
        diag_scan_stats[uid] = (mzs_s[bi], ints_s[bi], statistics.median(ints_s), min(ints_s))
    empty_diag_cols = ("ppm_err", "obs_int", "int_rank", "pct_base_peak", "p1_mz", "p1_ppm", "p1_int", "m1_int")
    for r in diag_rows:
        uid = r["scan_uid"]
        sp = by_uid[uid]
        mzs_s = sp["mzs"]
        ints_s = sp["intensities"]
        bp_mz, bpi, med_int_s, min_int_s = diag_scan_stats[uid]
        require(
            r["run"] == sp["run"]
            and int(r["scan"]) == int(sp["scan"])
            and r["form"] == sp["form"]
            and int(r["precursor_z"]) == int(sp["z"])
            and int(r["n_peaks"]) == len(mzs_s)
            and abs(bp_mz - float(r["base_peak_mz"])) < 1e-4
            and abs(bpi - float(r["base_peak_int"])) < 0.1
            and abs(med_int_s - float(r["median_int"])) < 0.1
            and abs(min_int_s - float(r["min_int"])) < 0.1,
            f"diagnostic scan-level metadata mismatch on {uid} {r['diagnostic_ion']}",
        )
        t_mz = float(r["theo_mz"])
        q_z = int(r["ion_z"])
        in_rng = int(400.0 <= t_mz <= 2000.0)
        require(in_rng == int(r["in_400_2000_range"]), f"in_400_2000_range mismatch on {uid} {r['diagnostic_ion']}")
        if not in_rng:
            require(
                r["obs_mz"] == "unobservable_below_400mz"
                and all(r[col] == "" for col in empty_diag_cols)
                and int(r["has_m0_6ppm"]) == 0
                and int(r["has_p1_iso_6ppm"]) == 0
                and int(r["has_p1_iso_8ppm"]) == 0
                and int(r["has_m1_iso_6ppm"]) == 0
                and int(r["has_m1_iso_8ppm"]) == 0
                and int(r["m1_gt_m0"]) == 0,
                f"out-of-range ion mishandled on {uid} {r['diagnostic_ion']}",
            )
            continue
        ix8 = list(konig.find_mz_range(mzs_s, t_mz, 8.0))
        ix6 = list(konig.find_mz_range(mzs_s, t_mz, 6.0))
        if r["obs_mz"] == "absent":
            require(
                not ix8
                and all(r[col] == "" for col in empty_diag_cols)
                and int(r["has_m0_6ppm"]) == 0
                and int(r["has_p1_iso_6ppm"]) == 0
                and int(r["has_p1_iso_8ppm"]) == 0
                and int(r["has_m1_iso_6ppm"]) == 0
                and int(r["has_m1_iso_8ppm"]) == 0
                and int(r["m1_gt_m0"]) == 0,
                f"present peak marked absent or dirty fields on {uid} {r['diagnostic_ion']}",
            )
        else:
            require(bool(ix8), f"absent peak marked present on {uid} {r['diagnostic_ion']}")
            j_best = max(ix8, key=lambda j: ints_s[j])
            obs_f = float(r["obs_mz"])
            ppm_calc = (mzs_s[j_best] / t_mz - 1.0) * 1e6
            pct_bp_calc = 100.0 * ints_s[j_best] / bpi
            rk_calc = 1 + sum(1 for v in ints_s if v > ints_s[j_best])
            require(
                abs(mzs_s[j_best] - obs_f) < 1e-4
                and abs(ppm_calc - float(r["ppm_err"])) < 0.01
                and abs(ints_s[j_best] - float(r["obs_int"])) < 0.1
                and rk_calc == int(r["int_rank"])
                and abs(pct_bp_calc - float(r["pct_base_peak"])) < 0.01,
                f"diagnostic peak display-field mismatch on {uid} {r['diagnostic_ion']}",
            )
            p1_t = t_mz + iso_f / q_z
            p1_8 = list(konig.find_mz_range(mzs_s, p1_t, 8.0))
            p1_6 = list(konig.find_mz_range(mzs_s, p1_t, 6.0))
            m1_8 = list(konig.find_mz_range(mzs_s, t_mz - iso_f / q_z, 8.0))
            m1_6 = list(konig.find_mz_range(mzs_s, t_mz - iso_f / q_z, 6.0))
            require(
                int(bool(ix6)) == int(r["has_m0_6ppm"])
                and int(bool(ix6) and bool(p1_6)) == int(r["has_p1_iso_6ppm"])
                and int(bool(p1_8)) == int(r["has_p1_iso_8ppm"])
                and int(bool(m1_6)) == int(r["has_m1_iso_6ppm"])
                and int(bool(m1_8)) == int(r["has_m1_iso_8ppm"]),
                f"diagnostic isotope flags mismatch on {uid} {r['diagnostic_ion']}",
            )
            if p1_8:
                j_p1 = max(p1_8, key=lambda j: ints_s[j])
                p1_ppm_calc = (mzs_s[j_p1] / p1_t - 1.0) * 1e6
                require(
                    abs(mzs_s[j_p1] - float(r["p1_mz"])) < 1e-4
                    and abs(p1_ppm_calc - float(r["p1_ppm"])) < 0.01
                    and abs(ints_s[j_p1] - float(r["p1_int"])) < 0.1,
                    f"diagnostic p1 isotope display-field mismatch on {uid} {r['diagnostic_ion']}",
                )
            else:
                require(
                    r["p1_mz"] == "" and r["p1_ppm"] == "" and r["p1_int"] == "",
                    f"unexpected p1 fields without p1 peak on {uid} {r['diagnostic_ion']}",
                )
            if m1_8:
                j_m1 = max(m1_8, key=lambda j: ints_s[j])
                require(
                    abs(ints_s[j_m1] - float(r["m1_int"])) < 0.1
                    and int(ints_s[j_m1] > ints_s[j_best]) == int(r["m1_gt_m0"]),
                    f"diagnostic m1 isotope display-field mismatch on {uid} {r['diagnostic_ion']}",
                )
            else:
                require(
                    r["m1_int"] == "" and int(r["m1_gt_m0"]) == 0,
                    f"unexpected m1 fields without m1 peak on {uid} {r['diagnostic_ion']}",
                )
            if r["diagnostic_ion"] == "y4_2+_shifted":
                require(int(r["has_p1_iso_8ppm"]) == 0, f"y4_2+ falsely marked +1 iso on {uid}")
            if r["diagnostic_ion"] == "b37+4rep_9+_artifact":
                b37_8_m += 1
                if int(r["has_p1_iso_8ppm"]) == 1:
                    b37_8_p += 1
                if int(r["has_p1_iso_6ppm"]) == 1:
                    b37_6_paired += 1
                    b37_6_m1_gt += int(r["m1_gt_m0"])
            if r["diagnostic_ion"] == "b43_unmod_8+_singlet":
                require(int(r["has_p1_iso_8ppm"]) == 0, f"b43 singlet falsely marked +1 iso on {uid}")
    require(b37_6_paired == 8 and b37_6_m1_gt == 7 and b37_8_m == 9 and b37_8_p == 8, f"b37 9+ counts mismatch: {(b37_6_paired, b37_6_m1_gt, b37_8_m, b37_8_p)}")

    # 6. Isolation centers & near-726 audit (43 rows)
    iso_near = load_tsv(root / "results" / "kline_isolation_and_near726_audit.tsv")
    cen_rows = [r for r in iso_near if r["record_type"] == "isolation_center"]
    n726_rows = [r for r in iso_near if r["record_type"] == "near_726_peak"]
    require(len(cen_rows) == 14 and len(n726_rows) == 29 and len(iso_near) == 43, f"isolation/near-726 row count mismatch: {len(cen_rows)}+{len(n726_rows)}")
    for r, sp in zip(cen_rows, kline_specs):
        sel = float(sp["selected_mz"])
        fcenter = float(sp["filter_string"].split("ms2 ")[1].split("@")[0])
        ion = 548.664 if sp["seq_len"] == 38 else p_f + (sum(konig.aa_mass_f[c] for c in sp["ygib_seq"]) + w_f + delta_f + o_f) / sp["z"]
        require(
            r["scan_uid"] == sp["scan_uid"]
            and r["scan"] == short_scan_key(sp["scan_uid"])
            and r["form"] == sp["form"]
            and r["ms1_isolation_purity_pct"] == master_map[sp["scan_uid"]]["ms1_isolation_purity_pct"]
            and abs(float(r["selected_mz"]) - sel) < 1e-6
            and abs(float(r["filter_center_mz"]) - fcenter) < 1e-5
            and abs(float(r["test_ion_mz"]) - ion) < 1e-5
            and abs(float(r["diff_selected_mz"]) - (ion - sel)) < 1e-4
            and abs(float(r["diff_filter_center_mz"]) - (ion - fcenter)) < 1e-4
            and all(r[col] == "" for col in ("zero_based_index", "peak_mz", "peak_intensity", "steps_at_z2", "steps_at_z5")),
            f"isolation center mismatch on {sp['scan_uid']}",
        )
    exp_n726 = []
    for sp in kline_specs[:11]:
        for j, (u, iv) in enumerate(zip(sp["mzs"], sp["intensities"])):
            if abs(u - 725.960529) < 0.7:
                exp_n726.append((sp["scan_uid"], sp["form"], j, u, iv, round((u - 725.960529) / (iso_f / 2.0), 3), round((u - 725.960529) / (iso_f / 5.0), 3)))
    require(len(exp_n726) == len(n726_rows), "near_726 peak count mismatch")
    for r, e in zip(n726_rows, exp_n726):
        require(
            r["scan_uid"] == e[0]
            and r["scan"] == short_scan_key(e[0])
            and r["form"] == e[1]
            and r["ms1_isolation_purity_pct"] == master_map[e[0]]["ms1_isolation_purity_pct"]
            and all(r[col] == "" for col in ("selected_mz", "filter_center_mz", "test_ion_mz", "diff_selected_mz", "diff_filter_center_mz"))
            and int(r["zero_based_index"]) == e[2]
            and abs(float(r["peak_mz"]) - e[3]) < 1e-6
            and abs(float(r["peak_intensity"]) - e[4]) < 0.01
            and abs(float(r["steps_at_z2"]) - e[5]) < 0.002
            and abs(float(r["steps_at_z5"]) - e[6]) < 0.002,
            f"near_726 peak mismatch on {e[0]} idx={e[2]}",
        )

    # 7. Open-site localization competition (84 rows) using fast O(L) builder
    open_rows = load_tsv(root / "results" / "kline_open_site_competition.tsv")
    require(len(open_rows) == 84, f"expected 84 rows in kline_open_site_competition.tsv, got {len(open_rows)}")
    row_i = 0
    raw_short_6 = raw_long_6 = veto_short_6 = veto_long_6 = 0
    for sp in kline_specs:
        L = int(sp["seq_len"])
        for tol in (5, 6, 8):
            m_no, p_no, lo_no = konig.open_site_scores_fast(sp["ygib_seq"], sp["mzs"], int(sp["z"]), float(tol), delta_f, veto_predecessor=False)
            _, p_vt, lo_vt = konig.open_site_scores_fast(sp["ygib_seq"], sp["mzs"], int(sp["z"]), float(tol), delta_f, veto_predecessor=True)
            m_max = max(m_no)
            m_best = ",".join(str(i + 1) for i, v in enumerate(m_no) if v == m_max)
            for veto_flag, p_arr, lo_val in ((0, p_no, lo_no), (1, p_vt, lo_vt)):
                r = open_rows[row_i]
                row_i += 1
                p_max = max(p_arr)
                p_best = ",".join(str(i + 1) for i, v in enumerate(p_arr) if v == p_max)
                p_ic = ",".join(str(223 - L + i + 1) for i, v in enumerate(p_arr) if v == p_max)
                nt_lead = int(p_max > p_arr[-1])
                require(
                    r["scan_uid"] == sp["scan_uid"]
                    and int(r["ppm"]) == tol
                    and int(r["exclude_minus_one"]) == veto_flag
                    and int(r["conditional_lo"]) == lo_val
                    and int(r["conditional_hi"]) == L
                    and int(r["intact_lo"]) == 223 - L + lo_val
                    and int(r["mono_terminal_score"]) == m_no[-1]
                    and int(r["mono_best_score"]) == m_max
                    and r["mono_best_sites"] == m_best
                    and int(r["terminal_paired"]) == p_arr[-1]
                    and int(r["best_paired"]) == p_max
                    and r["best_sites"] == p_best
                    and r["best_intact_coords"] == p_ic
                    and int(r["nonterminal_strictly_higher_paired"]) == nt_lead,
                    f"kline_open_site_competition mismatch on {sp['scan_uid']} tol={tol} veto={veto_flag}",
                )
                if tol == 6:
                    if veto_flag == 0:
                        raw_short_6 += nt_lead if L == 38 else 0
                        raw_long_6 += nt_lead if L == 44 else 0
                    else:
                        veto_short_6 += nt_lead if L == 38 else 0
                        veto_long_6 += nt_lead if L == 44 else 0
    require((raw_short_6, raw_long_6, veto_short_6, veto_long_6) == (8, 1, 1, 0), f"open-site 6ppm lead counts mismatch: {(raw_short_6, raw_long_6, veto_short_6, veto_long_6)}")

    # 8. Exact fraction continuous -30..+30 Da four-culture charge-control sweep + 176 scan profiles
    aa_f_pin = {r: float(Fraction(x)) for r, x in pinned["amino_acid_masses_da"].items()}
    h_q = Fraction(pinned["atomic_masses_da"]["H"])
    o_q = Fraction(pinned["atomic_masses_da"]["O"])
    p_q = Fraction(pinned["atomic_masses_da"]["proton"])
    iso_q = Fraction(pinned["atomic_masses_da"]["c13_isotope_step"])
    d_q = Fraction(pinned["polymer_model_formulas"]["shift_4rep_da"])
    calc_cont = []
    for pep in ("SMGG", "GG"):
        base_q = sum((Fraction(str(aa_f_pin[ch])) for ch in pep), Fraction(0)) + 2 * h_q + o_q + d_q
        a0 = p_q + base_q / 3
        a0_f = float(a0)
        for tol in (5, 6, 8):
            eps = Fraction(tol, 10**6)
            events: dict[Fraction, list[list[tuple[int, object]]]] = collections.defaultdict(lambda: [[], []])
            events[Fraction(-30)]
            events[Fraction(30)]
            for j, d in enumerate(kline_specs[:11]):
                for xx in d["mzs"]:
                    if abs(xx - a0_f) > 11.0:
                        continue
                    xq = Fraction(str(xx))
                    for step in (0, 1, Fraction(1, 2), Fraction(1, 3), Fraction(2, 3)):
                        off = 3 * a0 + step * iso_q
                        lo = max(Fraction(-30), 3 * xq / (1 + eps) - off)
                        hi = min(Fraction(30), 3 * xq / (1 - eps) - off)
                        if lo <= hi:
                            events[lo][0].append((j, step))
                            events[hi][1].append((j, step))
            ctr: collections.Counter = collections.Counter()
            segments: dict[int, list[list[object]]] = collections.defaultdict(list)

            def eval_cell(l_v: Fraction, r_v: Fraction, closed: bool) -> None:
                raw = [j for j in range(11) if ctr[j, 0] and ctr[j, 1]]
                if len(raw) < (4 if pep == "SMGG" else 3):
                    return
                for filt in (0, 1):
                    ix = [
                        j for j in raw
                        if not filt or not (ctr[j, Fraction(1, 2)] or (kline_specs[j]["z"] >= 9 and ctr[j, Fraction(1, 3)] and ctr[j, Fraction(2, 3)]))
                    ]
                    nc = len({kline_specs[j]["bio_rep"] for j in ix})
                    if (nc, len(ix)) < ((4, 4) if pep == "SMGG" else ((3, 4) if tol == 8 else (2, 3))):
                        continue
                    if len(ix) < (4 if pep == "SMGG" else (4 if tol == 8 else 3)):
                        continue
                    seq_s = segments[filt]
                    if seq_s and seq_s[-1][1] == l_v and (closed or seq_s[-1][3]):
                        seq_s[-1][1] = r_v
                        seq_s[-1][3] = closed
                        seq_s[-1][4] = max(int(seq_s[-1][4]), len(ix))
                    else:
                        seq_s.append([l_v, r_v, closed, closed, len(ix)])

            prev = None
            for v_pt, (starts, ends) in sorted(events.items()):
                if prev is not None:
                    eval_cell(prev, v_pt, False)
                ctr.update(starts)
                eval_cell(v_pt, v_pt, True)
                ctr.subtract(ends)
                prev = v_pt
            for filt, vals in sorted(segments.items()):
                for l_v, r_v, lc, rc, pk in vals:
                    calc_cont.append((pep, tol, filt, round(float(l_v), 9), round(float(r_v), 9), int(lc), int(rc), int(pk), str(l_v), str(r_v)))

    cont_rows = load_tsv(root / "results" / "continuous_offset_charge_control.tsv")
    require(len(cont_rows) == 18 and len(cont_rows) == len(calc_cont), f"continuous_offset_charge_control row count mismatch: {len(cont_rows)}")
    for r, c in zip(cont_rows, calc_cont):
        require(
            r["peptide"] == c[0]
            and int(r["ppm"]) == c[1]
            and int(r["interleaving_veto"]) == c[2]
            and abs(float(r["lo_Da"]) - c[3]) < 1e-8
            and abs(float(r["hi_Da"]) - c[4]) < 1e-8
            and int(r["include_lo"]) == c[5]
            and int(r["include_hi"]) == c[6]
            and int(r["peak_scans"]) == c[7]
            and r["exact_lo"] == c[8]
            and r["exact_hi"] == c[9],
            f"continuous_offset_charge_control mismatch: {r} vs {c}",
        )
    # Lock sole surviving region after interleaving veto for SMGG at 5, 6, 8 ppm
    for tol in (5, 6, 8):
        surv = [r for r in cont_rows if r["peptide"] == "SMGG" and int(r["ppm"]) == tol and int(r["interleaving_veto"]) == 1]
        require(len(surv) == 1 and float(surv[0]["lo_Da"]) < 0.0 < float(surv[0]["hi_Da"]), f"SMGG charge-veto uniqueness broken at {tol} ppm")

    # Verify all 176 rows of continuous_offset_scan_profiles.tsv
    prof_rows = load_tsv(root / "results" / "continuous_offset_scan_profiles.tsv")
    smgg_base = p_f + (sum(konig.aa_mass_f[ch] for ch in "SMGG") + w_f + delta_f) / 3.0
    calc_prof = []
    for tol in (5, 6, 8):
        for i in range(-3000, 3001):
            if 0 < abs(i) < 5:
                continue
            off = i / 100.0
            t_mz = smgg_base + off / 3.0
            for d in kline_specs[:11]:
                x = d["mzs"]
                r0 = konig.find_mz_range(x, t_mz, tol)
                if not r0:
                    continue
                r1 = konig.find_mz_range(x, t_mz + iso_f / 3.0, tol)
                if not r1:
                    continue
                obs_s = lambda rng: ",".join(str(round(x[q], 6)) for q in rng)
                rm1 = konig.find_mz_range(x, t_mz - iso_f / 3.0, tol)
                r13 = konig.find_mz_range(x, t_mz + iso_f / 9.0, tol)
                r12 = konig.find_mz_range(x, t_mz + iso_f / 6.0, tol)
                r23 = konig.find_mz_range(x, t_mz + 2.0 * iso_f / 9.0, tol)
                ok = int(not (r12 or (d["z"] >= 9 and r13 and r23)))
                calc_prof.append((tol, off, short_scan_key(d["scan_uid"]), obs_s(rm1), obs_s(r0), obs_s(r13), obs_s(r12), obs_s(r23), obs_s(r1), ok))
    require(len(prof_rows) == 176 and len(prof_rows) == len(calc_prof), f"continuous_offset_scan_profiles row count mismatch: {len(prof_rows)}")
    for r, c in zip(prof_rows, calc_prof):
        require(
            int(r["ppm"]) == c[0]
            and abs(float(r["offset_Da"]) - c[1]) < 1e-6
            and r["scan"] == c[2]
            and r["minus_one"] == c[3]
            and r["first"] == c[4]
            and r["third"] == c[5]
            and r["half"] == c[6]
            and r["two_thirds"] == c[7]
            and r["second"] == c[8]
            and int(r["passes"]) == c[9],
            f"continuous_offset_scan_profiles mismatch on tol={c[0]} off={c[1]} {c[2]}",
        )

    emit(
        quiet,
        "  [PASS][computed_from_native_peaks] y1 3+ below 400 m/z floor (y1 1+/2+ 0/14); y4 3+ paired 5/11 (4/4 cultures, sole survivor in continuous -30..+30 Da charge check); "
        "y2 3+ 3/11@6ppm & 4/11@8ppm; b37 9+ 8/11@6ppm (7/8 M-1>M); 84 open-site rows (8/11,1/3 -> 1/11,0/3 post-veto); 43 isolation/near-726 & 18 ATCC strain calls with exact AA mass parity",
    )


def verify_sixframe_konig_bounds(root: Path, quiet: bool) -> None:
    """Block 8: All 70 Konig bounds + ALL 588 rebuilt graphs (L1+L2), Probes #1-#3, deletions & isotope lower bounds."""
    emit(quiet, "\n[Block 8] Six-frame Konig bounds (70 primary + all 588 rebuilt graphs), deletions & isotope lower bounds [computed_from_native_peaks]")
    kline_specs = load_json(root / "inputs" / "kline_14_recovered_native_spectra.json")
    by_uid = {r["scan_uid"]: r for r in kline_specs}
    konig_data = load_json(root / "inputs" / "sixframe_konig_bounds_6ppm.json")
    require(isinstance(konig_data, dict) and len(konig_data) == 14, "expected 14 scans in sixframe_konig_bounds_6ppm.json")

    l1_rows = load_tsv(root / "results" / "sixframe_competition_ledger1_unmod.tsv")
    require(len(l1_rows) == 168, f"expected 168 Ledger 1 rows, got {len(l1_rows)}")
    l1_map = {(r["genome"], r["scan_uid"], float(r["tol_ppm"])): r for r in l1_rows}

    l2_rows = load_tsv(root / "results" / "sixframe_competition_ledger2_common_mods.tsv")
    require(len(l2_rows) == 84, f"expected 84 Ledger 2 rows, got {len(l2_rows)}")
    l2_map = {(r["genome"], r["scan_uid"], float(r["tol_ppm"])): r for r in l2_rows}

    # 1. Verify all 70 primary +-6 ppm Konig matching/cover graphs
    checked_graphs = 0
    for uid, entry in sorted(konig_data.items()):
        spec = by_uid[uid]
        mzs = spec["mzs"]
        z = int(spec["z"])
        r_atcc = l1_map[("atcc25922-GCF_012974805.1", uid, 6.0)]
        r_k12 = l1_map[("k12-mg1655-GCF_000005845.2", uid, 6.0)]
        checks = [
            ("ygib", konig.shift_4rep_f, int(r_atcc["ygib_bip"]), int(r_atcc["ygib_iso_bip"])),
            ("atcc_gcf_012974805_k0_rival", 0.0, int(r_atcc["rival_k0_bip"]), int(r_atcc["rival_k0_iso"])),
            ("atcc_gcf_012974805_multi_rival", 0.0, int(r_atcc["rival_multi_bip"]), int(r_atcc["rival_multi_iso"])),
            ("k12_gcf_000005845_k0_rival", 0.0, int(r_k12["rival_k0_bip"]), int(r_k12["rival_k0_iso"])),
            ("k12_gcf_000005845_multi_rival", 0.0, int(r_k12["rival_multi_bip"]), int(r_k12["rival_multi_iso"])),
        ]
        for slot, mod_d, led_bip, led_iso in checks:
            b = entry[slot]
            m_sz = konig.verify_konig_bound(int(b["n_left"]), int(b["n_right"]), b["edges"], b["matching"], b["cover_left"], b["cover_right"])
            require(m_sz == int(b["matching_size"]) and m_sz == int(b["cover_size"]), f"stored matching/cover metadata mismatch for {uid}/{slot}")
            rebuilt = konig.build_bipartite_graph(b["seq"], mzs, z_max=z, tol_ppm=6.0, mod_delta=mod_d)
            require(rebuilt["edges"] == b["edges"], f"bipartite edge list mismatch vs native peaks for {uid}/{slot}")
            hk_m, _, _ = konig.hopcroft_karp_and_konig_cover(rebuilt["n_left"], rebuilt["n_right"], rebuilt["adj"])
            hk_iso, _, _ = konig.hopcroft_karp_and_konig_cover(rebuilt["n_left"], rebuilt["n_right"], rebuilt["adj_iso"])
            require(len(hk_m) == m_sz and len(hk_m) == led_bip and len(hk_iso) == int(b["iso_matching_size"]) and len(hk_iso) == led_iso, f"HK/ledger mismatch for {uid}/{slot}")
            checked_graphs += 1

    # 2. Rebuild ALL 168 x 3 = 504 Ledger 1 graphs + mass eligibility + Probes #1 & #2 guards!
    def neutral_seq_mass(seq: str) -> float:
        require(len(seq) >= 10, f"rival sequence unexpectedly short: {len(seq)}")
        tot = konig.water_f
        for ch in seq:
            require(ch in konig.aa_mass_f, f"invalid amino acid in rival sequence: {ch}")
            tot += konig.aa_mass_f[ch]
        return tot

    stored_unmod_by_gs: dict[tuple[str, str], set[str]] = collections.defaultdict(set)
    cand_counts_by_gs: dict[tuple[str, str], set[tuple[int, int]]] = collections.defaultdict(set)
    for r in l1_rows:
        stored_unmod_by_gs[(r["genome"], r["scan_uid"])].add(r["rival_k0_seq"])
        stored_unmod_by_gs[(r["genome"], r["scan_uid"])].add(r["rival_multi_seq"])
        nk0 = int(r["n_cands_k0"])
        nmu = int(r["n_cands_multi_k"])
        require(nk0 > 0 and nmu >= nk0, f"impossible candidate counts on {r['genome']} {r['scan_uid']}@{r['tol_ppm']}: k0={nk0}, multi={nmu}")
        if r["rival_multi_seq"] != r["rival_k0_seq"]:
            require(nmu > nk0, f"distinct multi-k rival requires n_cands_multi_k > n_cands_k0 on {r['genome']} {r['scan_uid']}")
        cand_counts_by_gs[(r["genome"], r["scan_uid"])].add((nk0, nmu))
    for gs, cset in cand_counts_by_gs.items():
        require(len(cset) == 1, f"inconsistent candidate counts across tolerances for {gs}: {cset}")

    rebuilt_588 = 0
    for r in l1_rows:
        sp = by_uid[r["scan_uid"]]
        tol = float(r["tol_ppm"])
        mzs = sp["mzs"]
        z = int(sp["z"])
        obs_m = (float(sp["selected_mz"]) - konig.proton_f) * z

        for tag, seq, md, exp_b, exp_i in (
            ("ygib", sp["ygib_seq"], konig.shift_4rep_f, int(r["ygib_bip"]), int(r["ygib_iso_bip"])),
            ("k0", r["rival_k0_seq"], 0.0, int(r["rival_k0_bip"]), int(r["rival_k0_iso"])),
            ("multi", r["rival_multi_seq"], 0.0, int(r["rival_multi_bip"]), int(r["rival_multi_iso"])),
        ):
            m_cand = neutral_seq_mass(seq) + md
            off = round((obs_m - m_cand) / konig.iso_f)
            ppm_prec = abs((obs_m - off * konig.iso_f) / m_cand - 1.0) * 1e6
            require(-2 <= off <= 6 and ppm_prec <= 15.0, f"precursor mass eligibility failed for L1 {tag} on {r['genome']} {r['scan_uid']}: off={off}, ppm={ppm_prec:.2f}")
            g = konig.build_bipartite_graph(seq, mzs, z_max=z, tol_ppm=tol, mod_delta=md)
            hm, _, _ = konig.hopcroft_karp_and_konig_cover(g["n_left"], g["n_right"], g["adj"])
            hi, _, _ = konig.hopcroft_karp_and_konig_cover(g["n_left"], g["n_right"], g["adj_iso"])
            require(len(hm) == exp_b and len(hi) == exp_i, f"L1 {tag} score mismatch on {r['genome']} {r['scan_uid']}@{tol}: {len(hm)}/{len(hi)} != {exp_b}/{exp_i}")
            rebuilt_588 += 1

        # Probe #1 guard: max_iso_rival_multi MUST dominate EVERY stored unmodified rival for this (genome, scan_uid) at this tol!
        max_iso_rep = int(r["max_iso_rival_multi"])
        require(max_iso_rep >= int(r["rival_multi_iso"]) and max_iso_rep >= int(r["rival_k0_iso"]), f"max_iso_rival_multi below row rival iso on {r['genome']} {r['scan_uid']}@{tol}")
        for alt_seq in stored_unmod_by_gs[(r["genome"], r["scan_uid"])]:
            if alt_seq in (r["rival_k0_seq"], r["rival_multi_seq"]):
                continue
            ga = konig.build_bipartite_graph(alt_seq, mzs, z_max=z, tol_ppm=tol, mod_delta=0.0)
            hia, _, _ = konig.hopcroft_karp_and_konig_cover(ga["n_left"], ga["n_right"], ga["adj_iso"])
            require(max_iso_rep >= len(hia), f"max_iso_rival_multi ({max_iso_rep}) below stored eligible rival paired score ({len(hia)}) on {r['genome']} {r['scan_uid']}@{tol}")

    # 3. Rebuild ALL 84 Ledger 2 modified-rival graphs + Probe #3 guard (residue/mass/MetOx/graph validation)!
    l2_cands_by_gs: dict[tuple[str, str], set[int]] = collections.defaultdict(set)
    for r in l2_rows:
        sp = by_uid[r["scan_uid"]]
        tol = float(r["tol_ppm"])
        l1r = l1_map[(r["genome"], r["scan_uid"], tol)]
        require(
            int(r["n_common_mod_cands"]) > 0
            and int(r["ygib_bip"]) == int(l1r["ygib_bip"])
            and int(r["ygib_iso_bip"]) == int(l1r["ygib_iso_bip"])
            and int(r["ygib_win_common_mod"]) == int(int(r["ygib_bip"]) > int(r["rival_mod_bip"])),
            f"Ledger 2 row parity/formula mismatch on {r['genome']} {r['scan_uid']}@{tol}",
        )
        l2_cands_by_gs[(r["genome"], r["scan_uid"])].add(int(r["n_common_mod_cands"]))
        seq = r["rival_mod_seq"]
        mt = r["rival_mod_type"]
        if mt == "Nterm_Acet":
            nd, md, mp = 42.010564684, 0.0, None
        elif mt == "Nterm_Form":
            nd, md, mp = 27.994914620, 0.0, None
        elif mt.startswith("MetOx@"):
            mp = int(mt.split("@")[1])
            require(1 <= mp <= len(seq) and seq[mp - 1] == "M", f"MetOx site {mt} is not M in {seq}")
            nd, md = 0.0, konig.mass_o_f
        else:
            raise CheckError(f"unsupported Ledger 2 modification type: {mt}")
        m_mod = neutral_seq_mass(seq) + nd + md
        obs_m = (float(sp["selected_mz"]) - konig.proton_f) * int(sp["z"])
        off = round((obs_m - m_mod) / konig.iso_f)
        ppm_prec = abs((obs_m - off * konig.iso_f) / m_mod - 1.0) * 1e6
        require(-2 <= off <= 6 and ppm_prec <= 15.0, f"Ledger 2 precursor mass eligibility failed on {r['genome']} {r['scan_uid']}@{tol}: off={off}, ppm={ppm_prec:.2f}")
        gm = konig.build_bipartite_graph(seq, sp["mzs"], z_max=int(sp["z"]), tol_ppm=tol, mod_delta=md, mod_pos_1based=mp, nterm_delta=nd)
        hm, _, _ = konig.hopcroft_karp_and_konig_cover(gm["n_left"], gm["n_right"], gm["adj"])
        hi, _, _ = konig.hopcroft_karp_and_konig_cover(gm["n_left"], gm["n_right"], gm["adj_iso"])
        require(
            len(hm) == int(r["rival_mod_bip"]) and len(hi) == int(r["rival_mod_iso"]),
            f"Ledger 2 rebuilt graph mismatch on {r['genome']} {r['scan_uid']}@{tol}: {len(hm)}/{len(hi)} != {r['rival_mod_bip']}/{r['rival_mod_iso']}",
        )
        rebuilt_588 += 1
    for gs, cset in l2_cands_by_gs.items():
        require(len(cset) == 1, f"inconsistent Ledger 2 candidate counts across tolerances for {gs}: {cset}")
    require(rebuilt_588 == 588, f"expected 588 rebuilt graphs, got {rebuilt_588}")

    # 4. Aggregate win tallies + scan 716 ATCC-vs-K12 flip + cumulative unions
    expected_l1_tallies = [
        ("atcc25922-GCF_012974805.1", 5.0, 12, 12, 14),
        ("atcc25922-GCF_012974805.1", 6.0, 12, 11, 13),
        ("atcc25922-GCF_012974805.1", 10.0, 10, 10, 13),
        ("atcc25922-GCF_012974805.1", 15.0, 9, 9, 12),
        ("atcc25922-GCF_000743255.1", 5.0, 12, 12, 14),
        ("atcc25922-GCF_000743255.1", 6.0, 12, 11, 13),
        ("atcc25922-GCF_000743255.1", 10.0, 10, 10, 13),
        ("atcc25922-GCF_000743255.1", 15.0, 9, 9, 12),
        ("k12-mg1655-GCF_000005845.2", 5.0, 13, 13, 14),
        ("k12-mg1655-GCF_000005845.2", 6.0, 13, 12, 13),
        ("k12-mg1655-GCF_000005845.2", 10.0, 11, 10, 13),
        ("k12-mg1655-GCF_000005845.2", 15.0, 10, 9, 12),
    ]
    for genome, tol, exp_k0, exp_mu, exp_iso in expected_l1_tallies:
        sub = [r for r in l1_rows if r["genome"] == genome and float(r["tol_ppm"]) == tol]
        require(len(sub) == 14, f"expected 14 scans for {genome} @ {tol} ppm")
        for r in sub:
            yb = int(r["ygib_bip"])
            yd = int(r["ygib_drop_top1"])
            require(yb == int(r["ygib_konig_cover"]) and int(r["rival_k0_bip"]) == int(r["rival_k0_konig_cover"]) and int(r["rival_multi_bip"]) == int(r["rival_multi_konig_cover"]), "cover gap mismatch")
            require(int(r["ygib_win_k0"]) == int(yb > int(r["rival_k0_bip"])) and int(r["ygib_win_multi"]) == int(yb > int(r["rival_multi_bip"])) and int(r["ygib_win_iso_multi"]) == int(int(r["ygib_iso_bip"]) > int(r["max_iso_rival_multi"])), "win flag mismatch")
            require(yb - 1 <= yd <= yb, f"invalid ygib_drop_top1 on {genome} {r['scan_uid']}@{tol}")
            if genome.startswith("atcc25922") and tol == 6.0 and int(r["ygib_win_multi"]) == 1:
                require(yd > int(r["rival_multi_bip"]), f"drop-top1 strict win broken on {genome} {r['scan_uid']}")
        wk0 = sum(int(r["ygib_win_k0"]) for r in sub)
        wmu = sum(int(r["ygib_win_multi"]) for r in sub)
        wiso = sum(int(r["ygib_win_iso_multi"]) for r in sub)
        require((wk0, wmu, wiso) == (exp_k0, exp_mu, exp_iso), f"win tally mismatch for {genome}@{tol}: {(wk0, wmu, wiso)}")

    r716_atcc = l1_map[("atcc25922-GCF_012974805.1", "Ecoli_FAIMS_AC_bio2_tech1_scan716", 6.0)]
    r716_k12 = l1_map[("k12-mg1655-GCF_000005845.2", "Ecoli_FAIMS_AC_bio2_tech1_scan716", 6.0)]
    require(
        int(r716_atcc["ygib_bip"]) == 13 and int(r716_atcc["rival_multi_bip"]) == 14 and int(r716_atcc["ygib_win_multi"]) == 0
        and int(r716_k12["ygib_bip"]) == 13 and int(r716_k12["rival_multi_bip"]) == 12 and int(r716_k12["ygib_win_multi"]) == 1,
        "scan 716 ATCC-vs-K12 winner flip invariant broken",
    )

    expected_l2_and_unions = [
        ("atcc25922-GCF_012974805.1", 6.0, 13, 12, 11),
        ("atcc25922-GCF_012974805.1", 10.0, 11, 10, 10),
        ("atcc25922-GCF_000743255.1", 6.0, 13, 12, 11),
        ("atcc25922-GCF_000743255.1", 10.0, 11, 10, 10),
        ("k12-mg1655-GCF_000005845.2", 6.0, 12, 12, 11),
        ("k12-mg1655-GCF_000005845.2", 10.0, 9, 9, 9),
    ]
    for genome, tol, exp_l2, exp_uk0, exp_umu in expected_l2_and_unions:
        w2 = sum(int(l2_map[(genome, uid, tol)]["ygib_win_common_mod"]) for uid in by_uid)
        uk0 = sum(1 for uid in by_uid if int(l1_map[(genome, uid, tol)]["ygib_bip"]) > max(int(l1_map[(genome, uid, tol)]["rival_k0_bip"]), int(l2_map[(genome, uid, tol)]["rival_mod_bip"])))
        umu = sum(1 for uid in by_uid if int(l1_map[(genome, uid, tol)]["ygib_bip"]) > max(int(l1_map[(genome, uid, tol)]["rival_multi_bip"]), int(l2_map[(genome, uid, tol)]["rival_mod_bip"])))
        require((w2, uk0, umu) == (exp_l2, exp_uk0, exp_umu), f"Ledger 2 / L1UL2 union mismatch for {genome}@{tol}")

    # 5. Recompute & verify sixframe_deletion_robustness_6ppm.tsv (14 rows, exact m-peak tie sets!)
    del_rows = load_tsv(root / "results" / "sixframe_deletion_robustness_6ppm.tsv")
    require(len(del_rows) == 14, f"expected 14 deletion rows, got {len(del_rows)}")
    pos_margins = []
    for r in del_rows:
        uid = r["scan_uid"]
        sp = by_uid[uid]
        l1r = l1_map[("atcc25922-GCF_012974805.1", uid, 6.0)]
        tg, _ = konig.build_filtered_graph(sp["ygib_seq"], sp["mzs"], int(sp["z"]), 6.0, mod_delta=konig.shift_4rep_f)
        rg, _ = konig.build_filtered_graph(l1r["rival_multi_seq"], sp["mzs"], int(sp["z"]), 6.0, mod_delta=0.0)
        t_sc = konig.aug_score(tg)
        r_sc = konig.aug_score(rg)
        margin = t_sc - r_sc
        idxs = [int(x) for x in r["zero_based_peak_indices"].split(",") if x]
        require(len(idxs) == len(set(idxs)) and len(idxs) == int(r["n_removed"]), f"duplicate or wrong deletion count on {uid}")
        t_after = konig.aug_score(tg, idxs)
        r_after = konig.aug_score(rg, idxs)
        require(
            t_sc == int(r["T"]) and r_sc == int(r["R"]) and margin == int(r["margin"])
            and t_after == int(r["T_after"]) and r_after == int(r["R_after"]),
            f"deletion robustness score mismatch on {uid}",
        )
        if margin > 0:
            pos_margins.append(margin)
            require(len(idxs) == margin and t_after == r_after == r_sc, f"m-peak deletion tie failed on {uid}")
        else:
            require(len(idxs) == 0, f"non-winning scan {uid} should have 0 deletions")
    require(sorted(pos_margins) == [2, 3, 4, 9, 10, 10, 11, 11, 12, 16, 16], f"positive margins mismatch: {sorted(pos_margins)}")

    # 6. Recompute & verify sixframe_isotope_lower_bounds.tsv (56 rows: 14, 13, 13, 10 wins!)
    lb_rows = load_tsv(root / "results" / "sixframe_isotope_lower_bounds.tsv")
    require(len(lb_rows) == 56, f"expected 56 isotope lower-bound rows, got {len(lb_rows)}")
    wins_both_by_tol: dict[float, int] = collections.Counter()
    for r in lb_rows:
        uid = r["scan_uid"]
        sp = by_uid[uid]
        tol = float(r["ppm"])
        l1r = l1_map[("atcc25922-GCF_012974805.1", uid, tol)]
        u_rep = int(l1r["max_iso_rival_multi"])
        vs = [
            konig.aug_score(konig.build_filtered_graph(sp["ygib_seq"], sp["mzs"], int(sp["z"]), tol, mod_delta=konig.shift_4rep_f, veto_predecessor=vp, veto_interleaving=vi)[1])
            for vp, vi in ((False, False), (False, True), (True, False), (True, True))
        ]
        require(
            u_rep == int(r["reported_max_rival"])
            and vs == [int(r["paired"]), int(r["no_interleaving"]), int(r["no_predecessor"]), int(r["both"])]
            and [int(v > u_rep) for v in vs] == [int(r["win_original"]), int(r["win_lb_interleaving"]), int(r["win_lb_predecessor"]), int(r["win_lb_both"])]
            and r["bound_scope"] == "conditional_lower_bound_pending_maximizing_isotope_rival_sequences",
            f"sixframe_isotope_lower_bounds mismatch on {uid}@{tol}",
        )
        wins_both_by_tol[tol] += int(r["win_lb_both"])
    require(
        (wins_both_by_tol[5.0], wins_both_by_tol[6.0], wins_both_by_tol[10.0], wins_both_by_tol[15.0]) == (14, 13, 13, 10),
        f"isotope lower-bound win totals mismatch: {dict(wins_both_by_tol)}",
    )

    emit(
        quiet,
        f"  [PASS][computed_from_native_peaks] {checked_graphs}/70 primary Konig bounds + ALL {rebuilt_588}/588 L1+L2 graphs rebuilt & mass-validated; "
        f"Probes #1-#3 closed; 14 deletion rows (11 exact tie sets with margins 2..16 and 3 baseline non-wins) & 56 isotope lower-bound rows (14,13,13,10/14) exact",
    )
    emit(
        quiet,
        "  [NOTE][upstream_analysis_required] Exhaustive 5 Mb circular six-frame candidate enumeration & separate maximizing isotope rival sequences "
        "run upstream; local optimality, candidate-count consistency, and dominance over all retained rivals are verified above.",
    )


def verify_localization_and_citations(root: Path, quiet: bool) -> None:
    """Block 9: Full 445-row label provenance, all 43 topdown_peaks localization requests (14 scans), and citations."""
    emit(quiet, "\n[Block 9] Localization label provenance (445 rows), 43 topdown_peaks requests (14 scans) & citations [recomputed_from_supplied_tables]")
    kline_specs = load_json(root / "inputs" / "kline_14_recovered_native_spectra.json")
    by_uid = {r["scan_uid"]: r for r in kline_specs}
    req_dir = root / "inputs" / "localization_requests"

    # 1. Verify localization_label_provenance.tsv directly against native MS2 peaks & strict requests
    prov_rows = load_tsv(root / "results" / "localization_label_provenance.tsv")
    require(len(prov_rows) == 445, f"expected 445 rows in localization_label_provenance.tsv, got {len(prov_rows)}")
    require(len({r["scan_uid"] for r in prov_rows}) == 14, "provenance table must cover all 14 Kline scans")
    strict_req_for_uid = {
        "Ecoli_FAIMS_AC_bio1_tech1_scan720": "scan720_38mer_iso_with_y2_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio2_tech1_scan716": "scan716_38mer_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio2_tech2_scan709": "bio2_tech2_scan709_38mer_4rep_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio2_tech2_scan710": "bio2_tech2_scan710_38mer_4rep_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio2_tech3_scan708": "bio2_tech3_scan708_38mer_4rep_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio3_tech1_scan715": "scan715_38mer_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio3_tech2_scan724": "bio3_tech2_scan724_38mer_4rep_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio3_tech3_scan710": "bio3_tech3_scan710_38mer_4rep_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio4_tech1_scan727": "scan727_38mer_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio4_tech2_scan716": "bio4_tech2_scan716_38mer_4rep_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio4_tech3_scan700": "bio4_tech3_scan700_38mer_4rep_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio2_tech1_scan1376": "scan1376_44mer_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio2_tech1_scan1377": "bio2_tech1_scan1377_44mer_strict_iso_partA_1_32.json",
        "Ecoli_FAIMS_AC_bio3_tech1_scan1389": "scan1389_44mer_strict_iso_partA_1_32.json",
    }
    strict_sets = {}
    for uid, rfn in strict_req_for_uid.items():
        obj = load_json(req_dir / rfn)
        p_rows = list(csv.DictReader(io.StringIO(obj["parameters"]["peak_list_tsv"]), delimiter="\t"))
        strict_sets[uid] = {(r["ion_type"], int(r["ion_number"]), int(r["mod_count"])) for r in p_rows}

    omitted_paired_count = 0
    for r in prov_rows:
        uid = r["scan_uid"]
        sp = by_uid[uid]
        in_rng = int(r["in_400_2000_range"])
        key_lbl = (r["ion_type"], int(r["ion_number"]), int(r["mod_count"]))
        require(int(r["included_in_strict_request"]) == int(key_lbl in strict_sets[uid]), f"provenance inclusion flag mismatch on {uid} {r['ion_label']}")
        if in_rng == 0:
            require(r["ion_label"] == "y1" and int(r["charge"]) == 3 and float(r["theory_mz"]) < 400.0, f"unexpected out-of-range provenance row: {r}")
            continue
        idx = int(r["centroid_index"])
        tmz = float(r["theory_mz"])
        qz = int(r["charge"])
        obs = sp["mzs"][idx]
        ppm_c = (obs / tmz - 1.0) * 1e6
        require(abs(obs - float(r["obs_mz"])) < 1e-4 and abs(ppm_c - float(r["ppm_error"])) < 0.02 and abs(ppm_c) <= 6.001, f"provenance centroid mismatch on {uid} {r['ion_label']} z={qz}")
        has_p1 = int(bool(konig.find_mz_range(sp["mzs"], tmz + konig.iso_f / qz, 6.0)))
        has_m1 = int(bool(konig.find_mz_range(sp["mzs"], tmz - konig.iso_f / qz, 6.0)))
        require(has_p1 == int(r["has_m_plus_1"]) and has_m1 == int(r["has_m_minus_1"]), f"provenance isotope flag mismatch on {uid} {r['ion_label']} z={qz}")
        if has_p1 == 1 and int(r["included_in_strict_request"]) == 0:
            omitted_paired_count += 1
            require(int(r["changes_compatible_site_set"]) == 0 and bool(r["exclusion_reason"]), f"omitted paired ion undocumented on {uid} {r['ion_label']}")
    require(omitted_paired_count == 8, f"expected 8 documented omitted paired ion charge rows, got {omitted_paired_count}")
    # Verify scan 1377 strict request matches ALL paired labels in provenance table
    prov_1377_paired = {
        (r["ion_type"], int(r["ion_number"]), int(r["mod_count"]))
        for r in prov_rows if r["scan_uid"] == "Ecoli_FAIMS_AC_bio2_tech1_scan1377" and int(r["has_m_plus_1"]) == 1
    }
    require(strict_sets["Ecoli_FAIMS_AC_bio2_tech1_scan1377"] == prov_1377_paired and len(prov_1377_paired) == 9, "scan 1377 strict request disagrees with provenance table")

    # 2. Evaluate ALL 43 topdown_peaks localization requests (3 kit + 20 full-length unions covering 14 scans)
    summary = load_json(root / "results" / "proteoform_localization_summary.json")
    bounds_rows = load_tsv(root / "results" / "proteoform_localization_bounds.tsv")
    bounds_map = {r["case_id"]: r for r in bounds_rows}
    require(
        len(bounds_rows) == 23
        and int(summary["total_invocations"]) == 43
        and int(summary["distinct_kline_scans_covered"]) == 14,
        f"expected 23 cases / 43 invocations / 14 scans, got {len(bounds_rows)}/{summary.get('total_invocations')}/{summary.get('distinct_kline_scans_covered')}",
    )

    n_eval = 0
    for krec in summary["kit_conditional_drafts"]:
        cid = krec["case_id"]
        L = int(krec["sequence_length"])
        req = load_json(root / krec["request_file"])
        sites, status = localization.evaluate_topdown_peaks_request(req)
        ic = [223 - L + s for s in sites]
        require(sites == krec["compatible_sites"] and status == krec["status"] and ic == krec["intact_compatible_coords"], f"kit draft mismatch on {cid}")
        br = bounds_map[cid]
        require(
            br["case_group"] == "kit_6site_control"
            and ",".join(map(str, sites)) == br["compatible_sites"]
            and len(sites) == int(br["compatible_count"])
            and min(ic) == int(br["intact_coord_lo"])
            and max(ic) == int(br["intact_coord_hi"])
            and ",".join(map(str, ic)) == br["intact_compatible_coords"]
            and status == br["status"],
            f"bounds TSV mismatch on {cid}",
        )
        n_eval += 1

    for crec in summary["native_full_length_partitioned_runs"]:
        cid = crec["case_id"]
        L = int(crec["sequence_length"])
        parts = crec["partitions"]
        require(len(parts) == 2, f"expected 2 partitions for {cid}")
        union_sites: set[int] = set()
        part_outputs: list[tuple[list[int], list[int]]] = []
        for p in parts:
            req = load_json(root / p["request_file"])
            sites, status = localization.evaluate_topdown_peaks_request(req)
            require(sites == p["compatible_sites"] and status == p["status"], f"partition mismatch on {cid}/{p['partition']}")
            union_sites.update(sites)
            part_outputs.append((p["site_range"], sites))
            n_eval += 1
        ov_lo = max(part_outputs[0][0][0], part_outputs[1][0][0])
        ov_hi = min(part_outputs[0][0][1], part_outputs[1][0][1])
        ov_a = [s for s in part_outputs[0][1] if ov_lo <= s <= ov_hi]
        ov_b = [s for s in part_outputs[1][1] if ov_lo <= s <= ov_hi]
        require(ov_a == ov_b, f"partition overlap disagreement on {cid}: {ov_a} vs {ov_b}")
        ordered = sorted(union_sites)
        ic = [223 - L + s for s in ordered]
        overall_status = ["inconsistent_fragments", "uniquely_localized", "ambiguous_localization"][min(len(ordered), 2)]
        require(ordered == crec["compatible_sites"] and overall_status == crec["status"] and ic == crec["intact_compatible_coords"], f"union summary mismatch on {cid}")
        br = bounds_map[cid]
        require(
            br["case_group"] == "full_length_union"
            and ",".join(map(str, ordered)) == br["compatible_sites"]
            and len(ordered) == int(br["compatible_count"])
            and min(ic) == int(br["intact_coord_lo"])
            and max(ic) == int(br["intact_coord_hi"])
            and ",".join(map(str, ic)) == br["intact_compatible_coords"]
            and overall_status == br["status"],
            f"bounds TSV mismatch on {cid}",
        )

    require(n_eval == 43, f"expected 43 evaluated localization requests, got {n_eval}")
    require(bounds_map["scan720_38mer_iso_clean_no_y2"]["compatible_sites"] == "35,36,37,38", "scan 720 clean bound check failed")
    require(bounds_map["scan716_38mer_strict_iso"]["compatible_count"] == "17", "scan 716 strict_iso bound check failed")
    require(bounds_map["scan1376_44mer_strict_iso"]["compatible_sites"] == "38,39,40,41,42,43,44", "scan 1376 strict_iso bound check failed")
    require(bounds_map["bio2_tech1_scan1377_44mer_strict_iso"]["compatible_sites"] == "38,39,40,41,42,43,44" and bounds_map["bio2_tech1_scan1377_44mer_strict_iso"]["intact_compatible_coords"] == "217,218,219,220,221,222,223", "scan 1377 strict_iso bound check failed")

    # 3. Citations & claims & prior art
    cites = load_json(root / "results" / "citations_verified.json")
    require(isinstance(cites, list) and len(cites) == 29, f"expected 29 citations, got {len(cites) if isinstance(cites, list) else -1}")
    for c in cites:
        require(int(c["status_code"]) == 200 and c["ok"] is True, f"citation not HTTP 200: {c.get('id')}")

    claims = load_json(root / "results" / "cc163_claims_and_missing_assets.json")
    qc = claims["quantitative_claims"]
    cg = qc["comparative_genomics_gtdb_r232"]
    ec = qc["ecoli_topdown_proteomics_msv000091610"]
    ab = qc["multistrain_tryptic_proteomics_msv000096603"]
    require(
        claims["conjecture_id"] == "163"
        and int(cg["representative_genomes_searched"]) == 93402
        and int(cg["ligase_genes_scored"]) == 16842
        and abs(float(cg["tail_neighbor_within_3_genes_pct_genus_weighted"]) - 56.5) < 1e-6
        and abs(float(cg["tails_beside_ligase_end_gly_or_ser_pct"]) - 87.8) < 1e-6
        and int(ec["claimed_modified_ygib_spectra_count"]) == 13
        and int(ec["claimed_strict_wins_vs_atcc25922_six_frame"]) == 11
        and abs(float(ec["claimed_added_mass_Da"]) - 1099.78) < 1e-6
        and abs(float(ec["claimed_repeat_step_Da"]) - 243.158) < 1e-6
        and int(ec["claimed_control_masses_count"]) == 400
        and int(ab["runs_searched_38spd"]) == 318
        and int(ab["strains_represented"]) == 296
        and len(claims["assets_not_available_in_material_examined"]) == 6
        and all(a["status"] == "not_published_in_cc163_v2" for a in claims["assets_not_available_in_material_examined"]),
        "cc163_claims_and_missing_assets.json headline counts mismatch",
    )

    pa_rows = load_tsv(root / "results" / "prior_art_summary.tsv")
    require(len(pa_rows) == 6, f"expected 6 rows in prior_art_summary.tsv, got {len(pa_rows)}")
    pa_by_src = {r["source"]: r for r in pa_rows}
    require("9cfa05f01367" in pa_by_src["Anthropic Claude Conjecture #163"]["archive_ref"], "Anthropic payload hash altered")
    require("rethinking-conjecture-163.github.io" in pa_by_src["Wang, Tang & Hou (Harvard/Stanford)"]["url"], "Wang/Tang/Hou URL altered")
    require("b2fe57ad" in pa_by_src["2000to20000/Problems"]["version_or_date"], "2000to20000 commit altered")
    require("e4a5b4d7" in pa_by_src["CrimsonZC/conjectures-audit"]["version_or_date"], "CrimsonZC commit altered")
    require("score 87/100" in pa_by_src["Sergei L. Kosakovsky Pond (EvoMeter #71)"]["version_or_date"], "EvoMeter #71 score altered")
    require("NOT AUDITED" in pa_by_src["rpinho/claude-conjectures"]["key_findings_and_gaps"], "rpinho status altered")

    emit(
        quiet,
        f"  [PASS][recomputed_from_supplied_tables] 445 provenance rows (all 8 omitted paired charge rows explained) & {n_eval}/43 topdown_peaks requests "
        f"(3 kit controls + 20 full-length unions across all 14 scans incl. 1377 [38..44]/[217..223]) exact; 29/29 citations HTTP 200",
    )


def verify_all(root: Path, quiet: bool = False) -> None:
    verify_manifest_and_hygiene(root, quiet)
    verify_ec_splits_and_b2_screen(root, quiet)
    verify_kp797_hostile_audit(root, quiet)
    verify_kp794_and_ec882_balance(root, quiet)
    verify_xic_and_abele_denominators(root, quiet)
    verify_masses_b6_and_paired_shift(root, quiet)
    verify_kline_diagnostics_and_strain(root, quiet)
    verify_sixframe_konig_bounds(root, quiet)
    verify_localization_and_citations(root, quiet)


def refresh_manifest(root: Path) -> None:
    """Recompute sha256_manifest.json for a temporary mutated test copy."""
    files_map = {}
    for dname in manifest_dirs:
        for fp in sorted((root / dname).rglob("*")):
            if fp.is_file():
                rel = fp.relative_to(root).as_posix()
                raw = fp.read_bytes()
                files_map[rel] = {"bytes": len(raw), "sha256": sha256_bytes(raw)}
    out = {"schema": "cc163.sanitized-manifest.v1", "file_count": len(files_map), "files": files_map}
    (root / "sha256_manifest.json").write_bytes((json.dumps(out, indent=2) + "\n").encode("utf-8"))


def write_tsv_rows(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path.write_bytes(buf.getvalue().encode("utf-8"))


def edit_tsv_cell(path: Path, predicate, col: str, new_val: str) -> None:
    with path.open("r", encoding="utf-8", newline="") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        fnames = list(rdr.fieldnames or [])
        rows = list(rdr)
    hit = False
    for r in rows:
        if predicate(r):
            r[col] = new_val
            hit = True
            break
    require(hit, f"mutation target row not found in {path.name}")
    write_tsv_rows(path, fnames, rows)


def insert_peak_tsv_and_json(root: Path, run: str, scan: int, tsv_name: str, new_mz: float, new_int: float) -> None:
    p_tsv = root / "inputs" / tsv_name
    with p_tsv.open("r", encoding="utf-8", newline="") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        fnames = list(rdr.fieldnames or [])
        rows = list(rdr)
    rows.append({"idx": "999", "mz": f"{new_mz:.9f}", "intensity": f"{new_int:.4f}", "rank": "10", "rel_pct_bpi": "1.0", "sn_vs_median": "1.5"})
    rows.sort(key=lambda r: float(r["mz"]))
    for i, r in enumerate(rows):
        r["idx"] = str(i)
    write_tsv_rows(p_tsv, fnames, rows)
    p_json = root / "inputs" / "abele_25_native_spectra.json"
    data = load_json(p_json)
    for rec in data:
        if rec["run"] == run and int(rec["scan"]) == scan:
            pairs = sorted(list(zip([float(x) for x in rec["mz"]], range(len(rec["mz"])))) + [(new_mz, -1)], key=lambda t: t[0])
            rec["mz"] = [f"{x:.9f}" for x, _ in pairs]
            break
    p_json.write_bytes((json.dumps(data, indent=2) + "\n").encode("utf-8"))


def run_self_test(root: Path, tmp_dir: Path | None) -> int:
    """Execute 66 negative mutations (3 raw manifest checks + 63 refreshed-manifest semantic tampers)."""
    base_tmp = Path(tempfile.mkdtemp(prefix="cc163_selftest_", dir=str(tmp_dir) if tmp_dir else None))
    mutations: list[tuple[str, bool, object]] = []

    def add_mut(name: str, refresh: bool, fn) -> None:
        mutations.append((name, refresh, fn))

    # --- 3 raw manifest / allowlist mutations (NO manifest refresh) ---
    add_mut("01_manifest_missing_file", False, lambda d: (d / "inputs" / "2000to20000_sources.json").unlink())
    add_mut("02_allowlist_rogue_root_file", False, lambda d: (d / "rogue_unlisted.txt").write_bytes(b"rogue\n"))
    def m03_sha256_same_len(d: Path) -> None:
        p = d / "inputs" / "2000to20000_sources.json"
        txt = p.read_text(encoding="utf-8")
        p.write_bytes(txt.replace("1290c06c", "1290c06d", 1).encode("utf-8"))

    add_mut("03_manifest_sha256_tamper", False, m03_sha256_same_len)

    # --- 41 core refreshed-manifest semantic mutations covering result & input tables ---
    add_mut("04_ec780_inject_synthetic_b2_peak", True, lambda d: insert_peak_tsv_and_json(d, "BBM_429_P110_31_MIA_009", 780, "abele_priority5_peaks_ec780.tsv", 819.439300, 9000.0))
    add_mut("05_ec781_inject_synthetic_b2_peak", True, lambda d: insert_peak_tsv_and_json(d, "BBM_429_P110_31_MIA_009", 781, "abele_priority5_peaks_ec781.tsv", 632.481757, 9000.0))
    add_mut("06_ec_splits_corrupt_B_max_outer", True, lambda d: edit_tsv_cell(d / "results" / "native_ec780_781_splits.tsv", lambda r: r["scan"] == "780" and r["ppm"] == "10", "B_max_outer", "3"))
    add_mut("07_ec_splits_corrupt_all_identical_count", True, lambda d: edit_tsv_cell(d / "results" / "native_ec780_781_splits.tsv", lambda r: r["scan"] == "780" and r["ppm"] == "10", "all_identical_count", "2"))
    add_mut("08_b2_all25_flip_fergusonii_swap", True, lambda d: edit_tsv_cell(d / "results" / "native_b2_all25_scans.tsv", lambda r: r["run"] == "BBM_441_P110_31_MIA_037" and r["scan"] == "766" and r["ppm"] == "10", "swap2_same_14", "0"))
    add_mut("09_kp797_inflate_632_above_median", True, lambda d: edit_tsv_cell(d / "inputs" / "abele_priority5_peaks_kp797.tsv", lambda r: abs(float(r["mz"]) - 632.481079) < 0.01, "intensity", "50000.0000"))

    def m10_kp797_replace_with_1plus_iso(d: Path) -> None:
        p = d / "inputs" / "abele_priority5_peaks_kp797.tsv"
        with p.open("r", encoding="utf-8", newline="") as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            fnames = list(rdr.fieldnames or [])
            rows = list(rdr)
        rows[0]["mz"] = "633.484434000"
        rows[0]["intensity"] = "4000.0000"
        rows.sort(key=lambda r: float(r["mz"]))
        for i, r in enumerate(rows):
            r["idx"] = str(i)
        write_tsv_rows(p, fnames, rows)

    add_mut("10_kp797_inject_1plus_m1_isotope", True, m10_kp797_replace_with_1plus_iso)
    add_mut("11_kp797_summary_corrupt_rank", True, lambda d: edit_tsv_cell(d / "results" / "native_kp797_deep_audit.tsv", lambda r: r["ion_label"].startswith("B2_chain_ref_1+"), "rank", "10"))
    add_mut("12_kp794_shift_y2_peak_mz", True, lambda d: edit_tsv_cell(d / "inputs" / "abele_priority5_peaks_kp794.tsv", lambda r: abs(float(r["mz"]) - 411.618622) < 0.001, "mz", "411.628622000"))
    add_mut("13_kp794_corrupt_balance_table", True, lambda d: edit_tsv_cell(d / "results" / "native_kp794_balance_audit.tsv", lambda r: r["break"] == "SM/GG", "reconstructed_add_Da", "1099.900000"))
    add_mut("14_ec882_shift_y2_peak_mz", True, lambda d: edit_tsv_cell(d / "inputs" / "abele_priority5_peaks_ec882.tsv", lambda r: abs(float(r["mz"]) - 411.618256) < 0.001, "mz", "411.630000000"))
    add_mut("15_xic_within_run_corrupt_m0_delta", True, lambda d: edit_tsv_cell(d / "results" / "native_xic_within_run_apex_pairs.tsv", lambda r: r["run"] == "BBM_428_P110_31_MIA_009_30" and r["charge"] == "3", "M0_delta_s", "-0.70446"))
    add_mut("16_xic_summary_corrupt_apex_rt", True, lambda d: edit_tsv_cell(d / "results" / "native_xic_coelution_summary.tsv", lambda r: r["run"] == "BBM_440_P110_31_MIA_004_30" and r["target"] == "SMGG_n3_z2", "apex_rt_min", "1.50000"))
    add_mut("17_abele_38spd_corrupt_non_qc_runs", True, lambda d: edit_tsv_cell(d / "results" / "abele_spd_denominator_summary.tsv", lambda r: r["spd"] == "38_SPD", "non_qc_runs", "318"))

    def m18_drop_manifest_row(d: Path) -> None:
        p = d / "results" / "abele_diversity_manifest.tsv"
        lines = p.read_text(encoding="utf-8").splitlines(keepends=True)
        p.write_bytes("".join(lines[:-1]).encode("utf-8"))

    add_mut("18_abele_manifest_drop_row", True, m18_drop_manifest_row)

    def m19_corrupt_leucine_mass(d: Path) -> None:
        p = d / "inputs" / "pinned_constants_and_sequences.json"
        obj = load_json(p)
        obj["amino_acid_masses_da"]["L"] = "113.184064015"
        p.write_bytes((json.dumps(obj, indent=2) + "\n").encode("utf-8"))

    add_mut("19_pinned_corrupt_leucine_mass", True, m19_corrupt_leucine_mass)

    def m20_delete_b6_lktama_in_1377(d: Path) -> None:
        p = d / "inputs" / "kline_14_recovered_native_spectra.json"
        data = load_json(p)
        for rec in data:
            if rec["scan_uid"] == "Ecoli_FAIMS_AC_bio2_tech1_scan1377":
                keep = [(m, i) for m, i in zip(rec["mzs"], rec["intensities"]) if abs(m - 616.348572) > 0.05]
                rec["mzs"] = [m for m, _ in keep]
                rec["intensities"] = [i for _, i in keep]
        p.write_bytes((json.dumps(data, separators=(",", ":")) + "\n").encode("utf-8"))

    add_mut("20_kline_1377_remove_b6_lktama_peak", True, m20_delete_b6_lktama_in_1377)
    add_mut("21_paired_shift_flip_pktamox_nonempty", True, lambda d: edit_tsv_cell(d / "results" / "paired_38_44_common_shift_bounds.tsv", lambda r: "tight_emp" in r["calibration_bound"] and "MetOx" in r["long_form_hypothesis"], "intersection_nonempty", "1"))
    add_mut("22_paired_shift_corrupt_lktama_gap", True, lambda d: edit_tsv_cell(d / "results" / "paired_38_44_common_shift_bounds.tsv", lambda r: "tight_emp" in r["calibration_bound"] and "LKTAMA" in r["long_form_hypothesis"], "gap_Da", "0.050000"))

    def m23_konig_dup_peak(d: Path) -> None:
        p = d / "inputs" / "sixframe_konig_bounds_6ppm.json"
        obj = load_json(p)
        m = obj["Ecoli_FAIMS_AC_bio1_tech1_scan720"]["ygib"]["matching"]
        m[1][1] = m[0][1]
        p.write_bytes((json.dumps(obj, separators=(",", ":")) + "\n").encode("utf-8"))

    def m24_konig_drop_cover_node(d: Path) -> None:
        p = d / "inputs" / "sixframe_konig_bounds_6ppm.json"
        obj = load_json(p)
        obj["Ecoli_FAIMS_AC_bio1_tech1_scan720"]["ygib"]["cover_left"].pop(0)
        p.write_bytes((json.dumps(obj, separators=(",", ":")) + "\n").encode("utf-8"))

    def m25_konig_cover_size_mismatch(d: Path) -> None:
        p = d / "inputs" / "sixframe_konig_bounds_6ppm.json"
        obj = load_json(p)
        cl = obj["Ecoli_FAIMS_AC_bio1_tech1_scan720"]["ygib"]["cover_left"]
        extra = next(u for u in range(74) if u not in cl)
        cl.append(extra)
        p.write_bytes((json.dumps(obj, separators=(",", ":")) + "\n").encode("utf-8"))

    add_mut("23_konig_duplicate_matched_peak", True, m23_konig_dup_peak)
    add_mut("24_konig_uncovered_edge_drop_cover", True, m24_konig_drop_cover_node)
    add_mut("25_konig_cover_size_ne_matching", True, m25_konig_cover_size_mismatch)
    add_mut("26_ledger1_break_716_atcc_k12_flip", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger1_unmod.tsv", lambda r: r["genome"] == "atcc25922-GCF_012974805.1" and r["scan_uid"] == "Ecoli_FAIMS_AC_bio2_tech1_scan716" and r["tol_ppm"] == "6.0", "rival_multi_bip", "12"))
    add_mut("27_ledger1_corrupt_720_ygib_bip", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger1_unmod.tsv", lambda r: r["genome"] == "atcc25922-GCF_012974805.1" and r["scan_uid"] == "Ecoli_FAIMS_AC_bio1_tech1_scan720" and r["tol_ppm"] == "6.0", "ygib_bip", "36"))

    def m28_inject_y1_in_720(d: Path) -> None:
        p = d / "inputs" / "kline_14_recovered_native_spectra.json"
        data = load_json(p)
        for rec in data:
            if rec["scan_uid"] == "Ecoli_FAIMS_AC_bio1_tech1_scan720":
                pairs = sorted(list(zip(rec["mzs"], rec["intensities"])) + [(392.611452, 5000.0)], key=lambda t: t[0])
                rec["mzs"] = [m for m, _ in pairs]
                rec["intensities"] = [i for _, i in pairs]
        p.write_bytes((json.dumps(data, separators=(",", ":")) + "\n").encode("utf-8"))

    add_mut("28_kline_720_inject_synthetic_y1_3p", True, m28_inject_y1_in_720)
    add_mut("29_strain_typing_flip_atcc_to_k12", True, lambda d: edit_tsv_cell(d / "results" / "kline_strain_typing_atcc25922_vs_k12.tsv", lambda r: r["run"] == "Ecoli_FAIMS_AC_bio1_tech1" and r["gene"] == "rplX", "call", "k12"))
    add_mut("30_localization_flip_bounds_sites", True, lambda d: edit_tsv_cell(d / "results" / "proteoform_localization_bounds.tsv", lambda r: r["case_id"] == "kit_request_720_y4_y2", "compatible_sites", "38"))

    def m31_drop_y2_in_kit_request(d: Path) -> None:
        p = d / "inputs" / "localization_requests" / "kit_request_720_y4_y2.json"
        obj = load_json(p)
        obj["parameters"]["peak_list_tsv"] = "ion_type\tion_number\tmod_count\ny\t4\t1\n"
        p.write_bytes((json.dumps(obj, indent=2) + "\n").encode("utf-8"))

    def m32_corrupt_citation_http(d: Path) -> None:
        p = d / "results" / "citations_verified.json"
        data = load_json(p)
        data[0]["status_code"] = 404
        p.write_bytes((json.dumps(data, indent=2) + "\n").encode("utf-8"))

    add_mut("31_localization_drop_y2_in_request_json", True, m31_drop_y2_in_kit_request)
    add_mut("32_citations_corrupt_http_status", True, m32_corrupt_citation_http)
    add_mut("33_kline_master_corrupt_720_rt", True, lambda d: edit_tsv_cell(d / "results" / "kline_recovered_ygib_scans_master.tsv", lambda r: r["scan_uid"] == "Ecoli_FAIMS_AC_bio1_tech1_scan720", "rt_min", "9.999"))
    add_mut("34_kline_diag_flip_716_y4_2p_iso", True, lambda d: edit_tsv_cell(d / "results" / "kline_diagnostic_ions_audit.tsv", lambda r: r["scan_uid"] == "Ecoli_FAIMS_AC_bio2_tech1_scan716" and r["diagnostic_ion"] == "y4_2+_shifted", "has_p1_iso_8ppm", "1"))
    add_mut("35_ledger2_corrupt_atcc_10ppm_win", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger2_common_mods.tsv", lambda r: r["genome"] == "atcc25922-GCF_012974805.1" and r["scan_uid"] == "Ecoli_FAIMS_AC_bio1_tech1_scan720" and r["tol_ppm"] == "10.0", "rival_mod_bip", "40"))
    add_mut("36_ledger1_corrupt_gcf000743255_rival", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger1_unmod.tsv", lambda r: r["genome"] == "atcc25922-GCF_000743255.1" and r["scan_uid"] == "Ecoli_FAIMS_AC_bio1_tech1_scan720" and r["tol_ppm"] == "6.0", "rival_multi_bip", "25"))
    add_mut("37_ledger1_corrupt_ygib_drop_top1", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger1_unmod.tsv", lambda r: r["genome"] == "atcc25922-GCF_012974805.1" and r["scan_uid"] == "Ecoli_FAIMS_AC_bio1_tech1_scan720" and r["tol_ppm"] == "6.0", "ygib_drop_top1", "0"))
    add_mut("38_mzml_provenance_corrupt_ms2_sum", True, lambda d: edit_tsv_cell(d / "results" / "native_mzml_provenance.tsv", lambda r: r["run"] == "BBM_429_P110_31_MIA_009", "n_ms2", "98775"))
    add_mut("39_b2_deep_losses_fake_ec780_hit", True, lambda d: edit_tsv_cell(d / "results" / "native_b2_deep_losses_780_781_797.tsv", lambda r: r["scan"] == "780" and r["model"] == "reference" and r["side"] == "tail" and r["z"] == "1", "error_ppm", "+0.100"))
    add_mut("40_ec_matched_ions_corrupt_ppm", True, lambda d: edit_tsv_cell(d / "results" / "native_ec780_781_matched_ions.tsv", lambda r: r["scan"] == "780" and r["model"] == "reference" and r["cut"] == "A0" and r["side"] == "tail", "ppm", "+9.999"))
    add_mut("41_all_smgg34_fake_early_missed_scan", True, lambda d: edit_tsv_cell(d / "results" / "native_all_smgg34_ms2_across_8runs.tsv", lambda r: r["in_observations_json"] == "0", "rt", "1.50000"))
    add_mut("42_ref_genomes_corrupt_codon180", True, lambda d: edit_tsv_cell(d / "results" / "reference_genomes_and_ygib_sequences.tsv", lambda r: r["accession"] == "GCF_012974805.1", "verification_note", "Primary ATCC 25922 assembly; codon 180=CTG(Leu)"))

    def m43_corrupt_claims_wins(d: Path) -> None:
        p = d / "results" / "cc163_claims_and_missing_assets.json"
        obj = load_json(p)
        obj["quantitative_claims"]["ecoli_topdown_proteomics_msv000091610"]["claimed_strict_wins_vs_atcc25922_six_frame"] = 99
        p.write_bytes((json.dumps(obj, indent=2) + "\n").encode("utf-8"))

    add_mut("43_claims_json_corrupt_claimed_wins", True, m43_corrupt_claims_wins)
    add_mut("44_prior_art_corrupt_evometer_score", True, lambda d: edit_tsv_cell(d / "results" / "prior_art_summary.tsv", lambda r: "EvoMeter" in r["source"], "version_or_date", "2026-12-22 (score 12/100)"))

    # --- 5 explicit regression tests for probes.py semantic holes ---
    add_mut("45_probe1_max_iso_rival_below_stored", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger1_unmod.tsv", lambda r: "012974805" in r["genome"] and r["scan_uid"].endswith("scan720") and float(r["tol_ppm"]) == 6.0, "max_iso_rival_multi", "0"))
    add_mut("46_probe2_n_cands_multi_k_zero", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger1_unmod.tsv", lambda r: "012974805" in r["genome"] and r["scan_uid"].endswith("scan720") and float(r["tol_ppm"]) == 6.0, "n_cands_multi_k", "0"))
    add_mut("47_probe3_ledger2_poly_glycine_rival", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_competition_ledger2_common_mods.tsv", lambda r: "012974805" in r["genome"] and r["scan_uid"].endswith("scan720") and float(r["tol_ppm"]) == 6.0, "rival_mod_seq", "G" * 47))
    add_mut("48_probe4_xic_summary_apex_m0_zero", True, lambda d: edit_tsv_cell(d / "results" / "native_xic_coelution_summary.tsv", lambda r: r["target"] == "SMGG_n3_z3", "apex_M0_int", "0.0"))
    add_mut("49_probe5_strain_rplx_delta_sign_flip", True, lambda d: edit_tsv_cell(d / "results" / "kline_strain_typing_atcc25922_vs_k12.tsv", lambda r: r["gene"] == "rplX", "delta_mass_Da", "-30.011"))

    # --- 11 mutations covering continuous-sweep, deletion, isotope, XIC, two-cut, open-site, long-form & provenance tables ---
    add_mut("50_continuous_charge_control_corrupt_exact_lo", True, lambda d: edit_tsv_cell(d / "results" / "continuous_offset_charge_control.tsv", lambda r: r["peptide"] == "SMGG" and r["ppm"] == "6" and r["interleaving_veto"] == "1", "exact_lo", "0/1"))
    add_mut("51_continuous_scan_profiles_flip_538_pass", True, lambda d: edit_tsv_cell(d / "results" / "continuous_offset_scan_profiles.tsv", lambda r: r["ppm"] == "6" and r["offset_Da"] == "5.38" and r["scan"] == "bio1_tech1_scan720", "passes", "1"))
    add_mut("52_deletion_robustness_corrupt_1389_idx", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_deletion_robustness_6ppm.tsv", lambda r: r["scan"] == "bio3_tech1_scan1389", "zero_based_peak_indices", "0,1"))
    add_mut("53_isotope_lower_bounds_corrupt_720_both", True, lambda d: edit_tsv_cell(d / "results" / "sixframe_isotope_lower_bounds.tsv", lambda r: r["scan"] == "bio1_tech1_scan720" and r["ppm"] == "6.0", "both", "22"))
    add_mut("54_kp_ratio_summary_corrupt_fold_range", True, lambda d: edit_tsv_cell(d / "results" / "native_xic_kp_ratio_summary.tsv", lambda r: r["M1_required"] == "1" and r["min_both_exclusive"] == "10000" and r["scan_lo"] == "0", "fold_range", "1.0"))
    add_mut("55_symmetric_twocut_corrupt_kp794_peaks", True, lambda d: edit_tsv_cell(d / "results" / "native_symmetric_twocut_sensitivity.tsv", lambda r: r["scan"] == "794" and r["ppm"] == "10" and r["expanded"] == "1", "ref_peaks", "24"))
    add_mut("56_open_site_competition_corrupt_710_veto", True, lambda d: edit_tsv_cell(d / "results" / "kline_open_site_competition.tsv", lambda r: r["scan"] == "bio3_tech3_scan710" and r["ppm"] == "6" and r["exclude_minus_one"] == "1", "best_paired", "20"))
    add_mut("57_long_form_comparison_corrupt_pktafa_b6", True, lambda d: edit_tsv_cell(d / "results" / "long_form_extension_comparison.tsv", lambda r: r["scan"] == "bio2_tech1_scan1376" and r["model"] == "PKTAFA", "b6_ppm_error_6ppm", "0.000"))
    add_mut("58_calibrants_412_corrupt_prec_ppm", True, lambda d: edit_tsv_cell(d / "results" / "kline_ms1_calibrants_412.tsv", lambda r: r["run"] == "Ecoli_FAIMS_AC_bio2_tech1", "prec_ppm", "99.0"))
    add_mut("59_label_provenance_flip_omitted_y30_flag", True, lambda d: edit_tsv_cell(d / "results" / "localization_label_provenance.tsv", lambda r: r["scan_uid"] == "Ecoli_FAIMS_AC_bio2_tech2_scan709" and r["ion_label"] == "y30" and r["charge"] == "7", "changes_compatible_site_set", "1"))
    add_mut("60_isolation_near726_corrupt_1376_purity", True, lambda d: edit_tsv_cell(d / "results" / "kline_isolation_and_near726_audit.tsv", lambda r: r["record_type"] == "isolation_center" and r["scan"] == "bio2_tech1_scan1376", "ms1_isolation_purity_pct", "99.99"))

    # --- 6 display-column semantic regression mutations (Holes A-F) ---
    add_mut("61_holeA_calibrants_bio2_max_tamper", True, lambda d: edit_tsv_cell(d / "results" / "kline_ms1_calibrants_412.tsv", lambda r: r["run"] == "Ecoli_FAIMS_AC_bio2_tech1" and abs(float(r["prec_ppm"]) - 3.908) < 1e-4, "prec_ppm", "2.500"))
    add_mut("62_holeB_long_form_pktafa_fixed_ppm_tamper", True, lambda d: edit_tsv_cell(d / "results" / "long_form_extension_comparison.tsv", lambda r: r["scan"] == "bio2_tech1_scan1376" and r["model"] == "PKTAFA", "long_fixed_error_ppm", "-99.999"))
    add_mut("63_holeC_paired_shift_inter_lo_tamper", True, lambda d: edit_tsv_cell(d / "results" / "paired_38_44_common_shift_bounds.tsv", lambda r: "tight_emp" in r["calibration_bound"] and "LKTAMA" in r["long_form_hypothesis"], "inter_lo_Da", "999.000000"))
    add_mut("64_holeD_kline_diag_720_y4_ppm_tamper", True, lambda d: edit_tsv_cell(d / "results" / "kline_diagnostic_ions_audit.tsv", lambda r: r["scan_uid"] == "Ecoli_FAIMS_AC_bio1_tech1_scan720" and r["diagnostic_ion"] == "y4_3+_shifted", "ppm_err", "+5.999"))
    add_mut("65_holeE_isolation_1376_selected_mz_tamper", True, lambda d: edit_tsv_cell(d / "results" / "kline_isolation_and_near726_audit.tsv", lambda r: r["record_type"] == "isolation_center" and r["scan"] == "bio2_tech1_scan1376", "selected_mz", "999.0000"))
    add_mut("66_holeF_twocut_diff_kp794_b2b2_mz_tamper", True, lambda d: edit_tsv_cell(d / "results" / "native_symmetric_twocut_differences.tsv", lambda r: r["scan"] == "794" and r["cut"] == "B2-b2" and r["charge"] == "1", "mz", "999.0"))

    caught = 0
    try:
        for name, should_refresh, mut_fn in mutations:
            case_dir = base_tmp / name
            shutil.copytree(root, case_dir)
            mut_fn(case_dir)
            if should_refresh:
                refresh_manifest(case_dir)
            try:
                verify_all(case_dir, quiet=True)
            except (CheckError, ValueError, KeyError, FileNotFoundError) as exc:
                caught += 1
                print(f"  [CAUGHT] {name}: {exc}")
            else:
                print(f"  [MISSED] {name}: verifier failed to reject mutation!")
                return 1
            finally:
                shutil.rmtree(case_dir, ignore_errors=True)
    finally:
        shutil.rmtree(base_tmp, ignore_errors=True)

    print(f"\nALL_MUTATIONS_CAUGHT ({caught}/{len(mutations)})")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Standalone offline verifier for Claude Conjecture #163.")
    ap.add_argument("--root", type=Path, default=script_root, help="Path to sanitized verification package.")
    ap.add_argument("--self-test", action="store_true", help="Run negative mutation self-test suite.")
    ap.add_argument("--tmp-dir", type=Path, default=None, help="Temporary directory root for --self-test.")
    args = ap.parse_args()

    t0 = time.perf_counter()
    if args.self_test:
        rc = run_self_test(args.root.resolve(), args.tmp_dir)
        print(f"Self-test elapsed: {time.perf_counter() - t0:.2f}s")
        return rc

    try:
        verify_all(args.root.resolve(), quiet=False)
    except (CheckError, ValueError, KeyError, FileNotFoundError) as exc:
        print(f"\nverification failed: {exc}", file=sys.stderr)
        return 1

    print(f"\nALL_CHECKS_PASSED (elapsed: {time.perf_counter() - t0:.2f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
