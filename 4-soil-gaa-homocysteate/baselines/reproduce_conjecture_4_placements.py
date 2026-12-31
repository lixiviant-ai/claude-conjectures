#!/usr/bin/env python3
"""Standalone zero-dependency combinatorial placement replay for Claude Conjecture #4 (Rev 5).

Replays the two pinned Swedish Palsa exports (`inputs/palsa_scan_to_site_rebuilt.tsv` and
`inputs/palsa_protein_e_opportunities.tsv`) using Python 3.10+ standard library only,
with zero bare `assert` statements and strict RFC-8259 JSON output (`allow_nan=False`).

Keeps the two counting rules strictly separate:
  1. Observed classification table (`X`, `E`, `BOTH`, `UNRESOLVED`, `EXCLUDED`), never
     mixing discovery-table numerators with completed-assignment denominators.
  2. Exhaustive completed-assignment enumeration across all 3,072 glutamate placements
     (`2^10 * 3`), the four-denominator comparison at the shared minimizing assignment,
     the exact k-site hit-protein denominator threshold ladder (`k = 0, 1, 2, 3, 14, full`),
     unrestricted variants (retaining `04:12352`; `expect <= 0.001`), the five-row
     printed-alternative hierarchy, score-capped printed alternatives (`0.0556`, `0.315`
     with 5-changed/2-unchanged reversal breakdown, all printed), and all 37 single-PSM
     deletions under the `0.0556` alternative cap.

Neither ratios nor assignment counts are probabilities, confidence intervals, odds ratios,
or biological effect estimates; completed assignments are conditional on the fixed peptide
matches, codon mappings, shift counts, and background summaries.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import NamedTuple

sys.dont_write_bytecode = True

CODONS = ("GAA", "GAG")
PRIMARY_CAP = Fraction("0.0556")
LOCALIZATION_DXCORR = Fraction("0.15")
UNMOD_MARGIN_MIN = Fraction("0.2")
TIGHT_EXPECT_MAX = Fraction("0.001")


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(f"PLACEMENT_REPLAY_ERROR: {msg}")


class ScanRecord(NamedTuple):
    key: str
    sequence: str
    protein: str
    sites: dict[int, str]
    top: tuple[int, ...]
    alt: tuple[int, ...]
    alt_expect: Fraction | None
    localized: bool
    passes_margin: bool
    passes_tight: bool
    delta_xcorr: Fraction | None


def parse_modified_positions(mod_peptide: str, plain_seq: str) -> tuple[int, ...]:
    parts = mod_peptide.split(".", 1)
    check(len(parts) == 2 and "." in parts[1], f"malformed flanking peptide: {mod_peptide}")
    core = parts[1].rsplit(".", 1)[0]
    tokens = re.findall(r"([A-Z])(\[[0-9.]+\])?", core)
    check("".join(a + b for a, b in tokens) == core, f"unparsed modification token in {mod_peptide}")
    check("".join(a for a, _ in tokens) == plain_seq, f"sequence mismatch in {mod_peptide}")
    check(
        all(not b or (a, b) in {("E", "[35.9670]"), ("M", "[15.9949]")} for a, b in tokens),
        f"unexpected modification chemistry in {mod_peptide}",
    )
    return tuple(i for i, (_, b) in enumerate(tokens, 1) if b == "[35.9670]")


def load_palsa_inputs(root: Path) -> tuple[list[dict[str, str]], list[dict[str, str]], dict[str, str]]:
    inp = root / "inputs" if (root / "inputs").is_dir() else root
    names = ("palsa_scan_to_site_rebuilt.tsv", "palsa_protein_e_opportunities.tsv")
    tables: list[list[dict[str, str]]] = []
    hashes: dict[str, str] = {}
    for name in names:
        fpath = inp / name
        check(fpath.is_file(), f"missing input file: {name}")
        raw = fpath.read_bytes()
        hashes[name] = hashlib.sha256(raw).hexdigest()
        text = raw.decode("utf-8")
        tables.append(list(csv.DictReader(text.splitlines(), delimiter="\t")))
    return tables[0], tables[1], hashes


def parse_and_validate(
    scan_rows: list[dict[str, str]],
    opp_rows: list[dict[str, str]],
) -> tuple[list[ScanRecord], dict[str, str]]:
    check(len(scan_rows) == 58, f"expected 58 ledger rows, got {len(scan_rows)}")
    check(len(opp_rows) == 1337, f"expected 1337 background rows, got {len(opp_rows)}")
    check(len({r["protein"] for r in opp_rows}) == len(opp_rows), "duplicate protein in background table")
    for o in opp_rows:
        for k, v in o.items():
            if k.startswith("n_unmod_"):
                check(int(v) >= 0, f"negative background count on {o['protein']}:{k}")

    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    codons: dict[str, str] = {}
    for r in scan_rows:
        check(
            r["sample"] == "Iso_JGI_July_P3D_02"
            and r["fraction"].startswith(f"{r['sample']}_{r['frac_no']}_"),
            f"unexpected sample or fraction on {r.get('scan')}",
        )
        check(r["site_key"] == f"{r['protein']}:{r['prot_pos_1based']}", f"site_key mismatch on {r['site_key']}")
        check(r["n_orf_parents"] == "1" and r["codon"] in CODONS, f"parent or codon invalid on {r['site_key']}")
        prev_codon = codons.setdefault(r["site_key"], r["codon"])
        check(prev_codon == r["codon"], f"contradictory codon on {r['site_key']}")
        grouped[f"{r['frac_no']}:{r['scan']}"].append(r)

    scans: list[ScanRecord] = []
    scan_level_fields = set(scan_rows[0].keys()) - {
        "pep_pos_1based",
        "prot_pos_1based",
        "site_key",
        "site_role_in_scan",
        "codon",
    }
    for key, grp in sorted(grouped.items()):
        first = grp[0]
        for fld in scan_level_fields:
            check(len({r[fld] for r in grp}) == 1, f"inconsistent scan field {fld} on {key}")
        seq = first["plain_peptide"]
        sites = {int(r["pep_pos_1based"]): r["site_key"] for r in grp}
        check(len(sites) == len(grp) == len(set(sites.values())), f"duplicated coordinate or position on {key}")
        check(sorted(sites) == [i for i, aa in enumerate(seq, 1) if aa == "E"], f"incomplete E coverage on {key}")
        check(
            len({int(r["prot_pos_1based"]) - int(r["pep_pos_1based"]) for r in grp}) == 1,
            f"inconsistent protein-to-peptide offset on {key}",
        )

        top = parse_modified_positions(first["modified_peptide"], seq)
        check(len(top) > 0, f"no shifted glutamate on {key}")
        for r in grp:
            expected_role = "X" if int(r["pep_pos_1based"]) in top else "E_unmod_on_X_pep"
            check(r["site_role_in_scan"] == expected_role, f"role mismatch on {key}:{r['pep_pos_1based']}")

        alt_flags = {bool(first[f"alt_isomer_{f}"]) for f in ("peptide", "xcorr", "expect")}
        check(len(alt_flags) == 1, f"partially populated alternative columns on {key}")
        alt: tuple[int, ...] = ()
        alt_exp: Fraction | None = None
        dxcorr: Fraction | None = None
        if first["alt_isomer_peptide"]:
            alt = parse_modified_positions(first["alt_isomer_peptide"], seq)
            check(alt != top and len(alt) == len(top), f"invalid alternative placement on {key}")
            alt_exp = Fraction(first["alt_isomer_expect"])
            dxcorr = Fraction(first["xcorr"]) - Fraction(first["alt_isomer_xcorr"])
            check(alt_exp >= 0 and dxcorr >= 0, f"invalid alternative score ordering on {key}")

        margin = Fraction(first["xcorr"]) - Fraction(first["best_unmod_xcorr"])
        check(margin == Fraction(first["xcorr_margin_over_unmod"]), f"margin mismatch on {key}")
        comet_exp = Fraction(first["comet_expect"])
        thresh = Fraction(first["threshold_1pct_expect"])
        check(comet_exp <= thresh == PRIMARY_CAP and first["passes_1pct_fdr"] == "1", f"global filter mismatch on {key}")

        is_loc = dxcorr is None or dxcorr >= LOCALIZATION_DXCORR
        passes_m = margin >= UNMOD_MARGIN_MIN
        passes_t = comet_exp <= TIGHT_EXPECT_MAX
        for col, val in (
            ("is_localized", is_loc),
            ("passes_margin_0p2", passes_m),
            ("passes_ev1e3", passes_t),
        ):
            check(first[col] == str(int(val)), f"flag mismatch {col} on {key}")

        scans.append(
            ScanRecord(
                key=key,
                sequence=seq,
                protein=first["protein"],
                sites=sites,
                top=top,
                alt=alt,
                alt_expect=alt_exp,
                localized=is_loc,
                passes_margin=passes_m,
                passes_tight=passes_t,
                delta_xcorr=dxcorr,
            )
        )

    check(len(scans) == 38, f"expected 38 scans, got {len(scans)}")
    check([s.key for s in scans if not s.passes_margin] == ["04:12352"], "unexpected margin-excluded scan list")
    return scans, codons


def replay_observed_classification(
    scan_rows: list[dict[str, str]],
    opp_rows: list[dict[str, str]],
    require_margin: bool,
    tight_only: bool,
    drop_scans: tuple[str, ...] = (),
) -> dict[str, object]:
    """Replay the original discovery-style classification table without mixing denominators."""
    drops = set(drop_scans)
    site_obs: dict[str, list[object]] = {}
    x_prots: set[str] = set()
    for r in scan_rows:
        skey = f"{r['frac_no']}:{r['scan']}"
        if require_margin and int(r["passes_margin_0p2"]) != 1:
            continue
        if tight_only and int(r["passes_ev1e3"]) != 1:
            continue
        if skey in drops:
            continue
        st = site_obs.setdefault(r["site_key"], [r["codon"], r["protein"], 0, 0, 0])
        loc = int(r["is_localized"])
        if r["site_role_in_scan"] == "X":
            x_prots.add(r["protein"])
            st[2] = int(st[2]) + 1
            st[3] = int(st[3]) + loc
        elif r["site_role_in_scan"] == "E_unmod_on_X_pep" and loc == 1:
            st[4] = int(st[4]) + 1

    counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    suf = "ev1e3" if tight_only else "1pct"
    for o in opp_rows:
        counts["GAA"]["E"] += int(o[f"n_unmod_E_GAA_{suf}"])
        counts["GAG"]["E"] += int(o[f"n_unmod_E_GAG_{suf}"])
    for cod, _prot, x_any, x_loc, e_loc in site_obs.values():
        c_str = str(cod)
        xa, xl, el = int(x_any), int(x_loc), int(e_loc)
        if xl > 0 and el > 0:
            call = "BOTH"
        elif xl > 0:
            call = "X"
        elif xa > 0:
            call = "UNRESOLVED"
        elif el > 0:
            call = "E"
        else:
            call = "EXCLUDED"
        counts[c_str][call] += 1

    gaa_x = counts["GAA"]["X"] + counts["GAA"]["BOTH"]
    gaa_e = counts["GAA"]["E"]
    gag_x = counts["GAG"]["X"] + counts["GAG"]["BOTH"]
    gag_e = counts["GAG"]["E"]
    return {
        "n_x_proteins": len(x_prots),
        "gaa_classified": f"{gaa_x}/{gaa_x + gaa_e}",
        "gag_classified": f"{gag_x}/{gag_x + gag_e}",
        "gaa_x": gaa_x,
        "gaa_total_classified": gaa_x + gaa_e,
        "gag_x": gag_x,
        "gag_total_classified": gag_x + gag_e,
        "unresolved_sites": counts["GAA"]["UNRESOLVED"] + counts["GAG"]["UNRESOLVED"],
        "excluded_sites": counts["GAA"]["EXCLUDED"] + counts["GAG"]["EXCLUDED"],
    }


def codon_pair_counts(site_keys: set[str] | frozenset[str], codons: dict[str, str]) -> tuple[int, int]:
    c = Counter(codons[k] for k in site_keys)
    return (c["GAA"], c["GAG"])


def completed_denominators(
    scans: list[ScanRecord],
    codons: dict[str, str],
    opp_rows: list[dict[str, str]],
    tight: bool = False,
) -> tuple[set[str], tuple[int, int], tuple[int, int]]:
    all_sites = {sk for s in scans for sk in s.sites.values()}
    mixed_sites = {
        sk
        for s in scans
        if len({codons[v] for v in s.sites.values()}) == 2
        for sk in s.sites.values()
    }
    suf = "ev1e3" if tight else "1pct"
    bg = tuple(sum(int(o[f"n_unmod_E_{cod}_{suf}"]) for o in opp_rows) for cod in CODONS)
    sel_counts = codon_pair_counts(all_sites, codons)
    full_den = (sel_counts[0] + bg[0], sel_counts[1] + bg[1])
    return mixed_sites, codon_pair_counts(mixed_sites, codons), full_den


def scan_options(s: ScanRecord, mode: str, cap: Fraction | None) -> list[tuple[int, ...]]:
    if mode == "all":
        return list(itertools.combinations(sorted(s.sites), len(s.top)))
    # Cap applies strictly to alt_isomer_expect; absent never becomes zero.
    if s.alt and (cap is None or (s.alt_expect is not None and s.alt_expect <= cap)):
        return [s.top, s.alt]
    return [s.top]


def fraction_ratio(num: tuple[int, int], den: tuple[int, int]) -> Fraction | None:
    if num[1] == 0:
        return None
    return Fraction(num[0] * den[1], num[1] * den[0])


def enumerate_completed_assignments(
    scans: list[ScanRecord],
    codons: dict[str, str],
    opp_rows: list[dict[str, str]],
    mode: str = "listed",
    cap: Fraction | None = None,
    tight: bool = False,
) -> tuple[list[tuple[object, ...]], tuple[int, int], tuple[int, int]]:
    mixed_sites, mixed_den, full_den = completed_denominators(scans, codons, opp_rows, tight=tight)
    domains = [scan_options(s, mode, cap) for s in scans]
    records: list[tuple[object, ...]] = []
    for choice_tuple in itertools.product(*domains):
        shifted = frozenset(s.sites[pos] for s, chosen in zip(scans, choice_tuple) for pos in chosen)
        changed_loc = tuple(s.key for s, chosen in zip(scans, choice_tuple) if s.localized and chosen != s.top)
        all_num = codon_pair_counts(shifted, codons)
        mix_num = codon_pair_counts(shifted & mixed_sites, codons)
        r_all = fraction_ratio(all_num, full_den)
        r_mix = fraction_ratio(mix_num, mixed_den)
        explicit = {
            s.key: list(chosen)
            for s, chosen in zip(scans, choice_tuple)
            if (not s.localized) or (chosen != s.top)
        }
        records.append((all_num, mix_num, r_all, r_mix, changed_loc, explicit, shifted))
    return records, full_den, mixed_den


def summarize_records(
    enum_out: tuple[list[tuple[object, ...]], tuple[int, int], tuple[int, int]],
    change_budget: int | None = None,
    include_histogram: bool = False,
    include_all_minimizers: bool = False,
) -> dict[str, object]:
    records, full_den, mixed_den = enum_out
    active = [r for r in records if change_budget is None or len(r[4]) <= change_budget]
    finite_all = [r for r in active if r[2] is not None]
    finite_mix = [r for r in active if r[3] is not None]
    check(len(finite_all) > 0 and len(finite_mix) > 0, "no finite ratio records in summary")

    def sort_key(idx: int):
        def _k(r: tuple[object, ...]):
            # Prefer printed 9094 option [5, 9] over unlisted [1, 5] when tying on ratio/changes
            non_printed_9094 = 1 if r[5].get("12:9094") == [1, 5] else 0
            return (r[idx], len(r[4]), non_printed_9094, r[4])
        return _k

    best_all = min(finite_all, key=sort_key(2))
    best_mix = min(finite_mix, key=sort_key(3))
    check(best_all[2] == best_mix[2] and best_all[3] == best_mix[3], "overall and mixed minima are not jointly attained")

    min_all_f: Fraction = best_all[2]
    min_mix_f: Fraction = best_all[3]
    minimizing_rows = [r for r in active if r[2] == min_all_f]

    out: dict[str, object] = {
        "n_assignments": len(active),
        "mixed_reversals": sum(1 for r in active if r[3] is not None and r[3] < 1),
        "aggregate_reversals": sum(1 for r in active if r[2] is not None and r[2] < 1),
        "all_num": list(best_all[0]),
        "all_den": list(full_den),
        "min_all_fraction": str(min_all_f),
        "min_all_decimal": round(float(min_all_f), 6),
        "mixed_num": list(best_all[1]),
        "mixed_den": list(mixed_den),
        "min_mixed_fraction": str(min_mix_f),
        "min_mixed_decimal": round(float(min_mix_f), 6),
        "n_minimizers": len(minimizing_rows),
        "changed_localized": list(best_all[4]),
        "minimizing_assignment": best_all[5],
    }
    if include_all_minimizers:
        out["all_minimizing_assignments"] = [
            {
                "assignment": r[5],
                "uses_printed_9094_option": r[5].get("12:9094") in ([5, 9], [1, 9]),
            }
            for r in sorted(minimizing_rows, key=lambda x: x[5].get("12:9094", []))
        ]
    if include_histogram:
        out["distinct_site_unions"] = len({r[6] for r in active})
        hist = {f"{a}/{b}": cnt for (a, b), cnt in sorted(Counter(r[0] for r in active).items())}
        out["distinct_count_pairs"] = len(hist)
        out["count_pair_histogram_21"] = hist
    return out


def compute_placement_bounds(root: Path) -> dict[str, object]:
    scan_rows, opp_rows, input_hashes = load_palsa_inputs(root)
    scans, codons = parse_and_validate(scan_rows, opp_rows)
    primary = [s for s in scans if s.passes_margin]
    tight_scans = [s for s in primary if s.passes_tight]

    # 1. Observed classification table (strictly separated from completed-assignment bounds)
    observed_table = {
        "legacy_38_before_margin": replay_observed_classification(scan_rows, opp_rows, False, False),
        "primary_37": replay_observed_classification(scan_rows, opp_rows, True, False),
        "primary_without_10_8017": replay_observed_classification(scan_rows, opp_rows, True, False, ("10:8017",)),
        "primary_without_12_9094": replay_observed_classification(scan_rows, opp_rows, True, False, ("12:9094",)),
        "primary_expect_le_0p001": replay_observed_classification(scan_rows, opp_rows, True, True),
    }

    # 2. Window & denominator structure
    forced_scans = [s for s in primary if len(s.sites) == len(s.top)]
    adjustable_scans = [s for s in primary if len(s.sites) > len(s.top)]
    forced_windows = {frozenset(s.sites.values()) for s in forced_scans}
    mixed_windows = {frozenset(s.sites.values()) for s in adjustable_scans}
    forced_sites = {sk for w in forced_windows for sk in w}
    mixed_sites = {sk for w in mixed_windows for sk in w}
    check(len(forced_scans) == 26 and len(forced_windows) == 16 and len(forced_sites) == 22, "forced window structure")
    check(all(codons[sk] == "GAA" for sk in forced_sites), "forced sites must all be GAA")
    check(len(adjustable_scans) == 11 and len(mixed_windows) == 7 and len(mixed_sites) == 15, "mixed window structure")
    check(forced_sites.isdisjoint(mixed_sites), "forced and mixed site sets must be disjoint")

    hit_prots = {s.protein for s in primary}
    bg_full_1pct = [
        sum(int(o["n_unmod_E_GAA_1pct"]) for o in opp_rows),
        sum(int(o["n_unmod_E_GAG_1pct"]) for o in opp_rows),
    ]
    bg_mixed_outside = sum(int(o["n_unmod_E_MIXED_1pct"]) for o in opp_rows)
    bg_10prots_1pct = [
        sum(int(o["n_unmod_E_GAA_1pct"]) for o in opp_rows if o["protein"] in hit_prots),
        sum(int(o["n_unmod_E_GAG_1pct"]) for o in opp_rows if o["protein"] in hit_prots),
    ]
    bg_full_ev1e3 = [
        sum(int(o["n_unmod_E_GAA_ev1e3"]) for o in opp_rows),
        sum(int(o["n_unmod_E_GAG_ev1e3"]) for o in opp_rows),
    ]

    window_structure = {
        "extract_id": "Iso_JGI_July_P3D_02",
        "primary_scans_count": len(primary),
        "primary_distinct_peptides": len({s.sequence for s in primary}),
        "primary_proteins_count": len(hit_prots),
        "forced_scans_count": len(forced_scans),
        "forced_windows_count": len(forced_windows),
        "forced_gaa_coordinates_count": len(forced_sites),
        "adjustable_scans_count": len(adjustable_scans),
        "mixed_windows_count": len(mixed_windows),
        "mixed_gaa_coordinates_count": sum(1 for sk in mixed_sites if codons[sk] == "GAA"),
        "mixed_gag_coordinates_count": sum(1 for sk in mixed_sites if codons[sk] == "GAG"),
        "forced_and_mixed_disjoint": True,
        "selected_peptide_coordinates": [30, 7],
        "fixed_unmodified_background_1pct": bg_full_1pct,
        "mixed_background_outside_binary_1pct": bg_mixed_outside,
        "completed_denominators_1pct": [30 + bg_full_1pct[0], 7 + bg_full_1pct[1]],
        "ten_hit_proteins_background_1pct": bg_10prots_1pct,
        "ten_hit_proteins_denominators_1pct": [30 + bg_10prots_1pct[0], 7 + bg_10prots_1pct[1]],
        "fixed_unmodified_background_ev1e3": bg_full_ev1e3,
        "completed_denominators_ev1e3": [18 + bg_full_ev1e3[0], 4 + bg_full_ev1e3[1]],
    }

    adjustable_meta = [
        {
            "scan": s.key,
            "peptide": s.sequence,
            "protein": s.protein,
            "sites": {str(pos): [sk, codons[sk]] for pos, sk in sorted(s.sites.items())},
            "top_positions": list(s.top),
            "listed_alt_positions": list(s.alt),
            "is_localized": s.localized,
            "alt_expect_fraction": str(s.alt_expect) if s.alt_expect is not None else None,
            "alt_expect_decimal": float(s.alt_expect) if s.alt_expect is not None else None,
            "delta_xcorr_fraction": str(s.delta_xcorr) if s.delta_xcorr is not None else None,
            "delta_xcorr_decimal": round(float(s.delta_xcorr), 4) if s.delta_xcorr is not None else None,
        }
        for s in adjustable_scans
    ]

    # 3. Exact exhaustive 3,072-placement enumeration + 4-denominator table + unrestricted variants
    full_enum = enumerate_completed_assignments(primary, codons, opp_rows, mode="all")
    full_summary = summarize_records(full_enum, include_histogram=True, include_all_minimizers=True)
    check(
        (
            full_summary["n_assignments"],
            full_summary["distinct_site_unions"],
            full_summary["distinct_count_pairs"],
            full_summary["n_minimizers"],
            full_summary["min_all_fraction"],
            full_summary["min_mixed_fraction"],
        )
        == (3072, 432, 21, 2, "5359/1393", "1/8"),
        "full 3,072 enumeration mismatch",
    )

    four_den_rows = []
    for label, num_pair, den_pair in (
        ("seven_mixed_windows_pooled", (1, 7), (8, 7)),
        ("all_selected_peptide_coordinates_no_background", (23, 7), (30, 7)),
        (
            "ten_hit_proteins_with_background",
            (23, 7),
            (30 + bg_10prots_1pct[0], 7 + bg_10prots_1pct[1]),
        ),
        (
            "full_fixed_background",
            (23, 7),
            (30 + bg_full_1pct[0], 7 + bg_full_1pct[1]),
        ),
    ):
        r_f = fraction_ratio(num_pair, den_pair)
        check(r_f is not None, f"undefined ratio on {label}")
        four_den_rows.append(
            {
                "denominator_scope": label,
                "gaa_fraction": f"{num_pair[0]}/{den_pair[0]}",
                "gag_fraction": f"{num_pair[1]}/{den_pair[1]}",
                "exact_fraction": str(r_f),
                "decimal": round(float(r_f), 6),
            }
        )

    # 3b. Exact k-site hit-protein denominator threshold ladder from the verified 21-pair histogram
    hist_21 = {tuple(int(p) for p in k.split("/")): int(v) for k, v in full_summary["count_pair_histogram_21"].items()}
    check(sum(hist_21.values()) == 3072, "histogram sum must be 3072")

    def eval_ladder_row(label: str, k_label: str, den_gaa: int, den_gag: int, subtract_forced: int) -> dict[str, object]:
        gag_fav = ties = gaa_fav = 0
        finite_ratios: list[Fraction] = []
        for (a_cnt, b_cnt), freq in hist_21.items():
            eff_a = a_cnt - subtract_forced
            delta = eff_a * den_gag - b_cnt * den_gaa
            if delta < 0:
                gag_fav += freq
            elif delta == 0:
                ties += freq
            else:
                gaa_fav += freq
            if b_cnt > 0:
                finite_ratios.append(Fraction(eff_a * den_gag, b_cnt * den_gaa))
        min_r = min(finite_ratios)
        return {
            "scope": label,
            "k_unmod_gag_added": k_label,
            "denominators": [den_gaa, den_gag],
            "min_ratio_fraction": str(min_r),
            "min_ratio_decimal": round(float(min_r), 6),
            "gag_favoring_assignments": gag_fav,
            "ties": ties,
            "gaa_favoring_assignments": gaa_fav,
        }

    k_threshold_ladder = [
        eval_ladder_row("seven_mixed_windows_pooled", "mixed_only", 8, 7, 22),
        eval_ladder_row("shifted_peptides_k0", "0", 30, 7, 0),
        eval_ladder_row("shifted_peptides_plus_1_unmod_gag", "1", 30, 8, 0),
        eval_ladder_row("shifted_peptides_plus_2_unmod_gag", "2", 30, 9, 0),
        eval_ladder_row("shifted_peptides_plus_3_unmod_gag_threshold", "3", 30, 10, 0),
        eval_ladder_row("ten_hit_proteins_k14", "14", 30, 21, 0),
        eval_ladder_row("full_fixed_background", "full", 30 + bg_full_1pct[0], 7 + bg_full_1pct[1], 0),
    ]
    check(
        [(r["min_ratio_fraction"], r["gag_favoring_assignments"], r["ties"], r["gaa_favoring_assignments"]) for r in k_threshold_ladder]
        == [
            ("1/8", 1470, 0, 1602),
            ("23/30", 279, 0, 2793),
            ("92/105", 90, 0, 2982),
            ("69/70", 2, 0, 3070),
            ("23/21", 0, 0, 3072),
            ("23/10", 0, 0, 3072),
            ("5359/1393", 0, 0, 3072),
        ],
        "k-threshold denominator ladder mismatch",
    )

    retain_12352_summary = summarize_records(
        enumerate_completed_assignments(scans, codons, opp_rows, mode="all"),
        include_all_minimizers=True,
    )
    retain_12352_summary["min_all_unreduced_fraction"] = "26818/7960"
    tight_summary = summarize_records(
        enumerate_completed_assignments(tight_scans, codons, opp_rows, mode="all", tight=True)
    )
    tight_summary["n_primary_scans"] = len(tight_scans)
    check(retain_12352_summary["min_all_fraction"] == "13409/3980", "retain 12352 minimum fraction")
    check(
        (tight_summary["n_assignments"], tight_summary["min_all_fraction"], tight_summary["min_mixed_fraction"])
        == (128, "4543/1124", "0"),
        "tight ev<=0.001 enumeration mismatch",
    )

    # 4. Five-row printed-alternative hierarchy + legacy unresolved-only companion
    listed_enum = enumerate_completed_assignments(primary, codons, opp_rows, mode="listed")
    legacy_unresolved = summarize_records(
        enumerate_completed_assignments(scans, codons, opp_rows, mode="listed"),
        change_budget=0,
    )
    hierarchy = {
        "0_resolve_3_ambiguous_only": summarize_records(listed_enum, change_budget=0),
        "0_legacy_resolve_3_ambiguous_retain_12352": legacy_unresolved,
        "1_plus_at_most_1_localized_change": summarize_records(listed_enum, change_budget=1),
        "2_plus_at_most_2_localized_changes": summarize_records(listed_enum, change_budget=2),
        "3_all_printed_alternatives": summarize_records(listed_enum, change_budget=7),
        "4_any_glutamate_placement": {
            k: v
            for k, v in full_summary.items()
            if k not in {"distinct_site_unions", "distinct_count_pairs", "count_pair_histogram_21", "all_minimizing_assignments"}
        },
    }
    check(
        [
            (
                hierarchy[k]["n_assignments"],
                hierarchy[k]["mixed_reversals"],
                hierarchy[k]["min_mixed_fraction"],
            )
            for k in (
                "0_resolve_3_ambiguous_only",
                "1_plus_at_most_1_localized_change",
                "2_plus_at_most_2_localized_changes",
                "3_all_printed_alternatives",
                "4_any_glutamate_placement",
            )
        ]
        == [(8, 0, "7/4"), (64, 0, "35/32"), (232, 6, "7/10"), (1024, 258, "7/24"), (3072, 1470, "1/8")],
        "five-row hierarchy check failed",
    )

    # 5. Score-capped printed alternatives (cap applied strictly to alt_isomer_expect)
    cap_values = sorted({PRIMARY_CAP} | {s.alt_expect for s in primary if s.alt and s.alt_expect is not None and s.alt_expect > PRIMARY_CAP})
    by_cap: dict[str, dict[str, object]] = {}
    for cap_f in cap_values:
        cap_label = f"{float(cap_f):g}"
        admitted = [s.key for s in primary if s.alt and s.alt_expect is not None and s.alt_expect <= cap_f]
        res_c = summarize_records(enumerate_completed_assignments(primary, codons, opp_rows, mode="listed", cap=cap_f))
        res_c["cap_fraction"] = str(cap_f)
        res_c["cap_decimal"] = float(cap_f)
        res_c["admitted_alternative_scans"] = admitted
        by_cap[cap_label] = res_c

    first_rev_cap = next(c for c in cap_values if int(by_cap[f"{float(c):g}"]["mixed_reversals"]) > 0)
    check(first_rev_cap == Fraction("0.315") and by_cap["0.315"]["mixed_reversals"] == 1, "first score-capped reversal check failed")

    # Exact 0.315-cap single reversal breakdown vs exported top placements
    scan_by_key = {s.key: s for s in primary}
    cap315_asg = by_cap["0.315"]["minimizing_assignment"]
    cap315_loc_changed: dict[str, dict[str, list[int]]] = {}
    cap315_unres_changed: dict[str, dict[str, list[int]]] = {}
    cap315_unres_unchanged: dict[str, dict[str, list[int]]] = {}
    for sk, chosen_pos in sorted(cap315_asg.items()):
        sr = scan_by_key[sk]
        top_list = list(sr.top)
        entry_m = {"exported_top": top_list, "chosen": list(chosen_pos)}
        if sr.localized:
            check(chosen_pos != top_list, f"localized scan {sk} unchanged in minimizing_assignment")
            cap315_loc_changed[sk] = entry_m
        elif chosen_pos != top_list:
            cap315_unres_changed[sk] = entry_m
        else:
            cap315_unres_unchanged[sk] = entry_m
    check(
        set(cap315_loc_changed) == {"06:11658", "10:7867", "11:7891", "11:8055"}
        and set(cap315_unres_changed) == {"07:14917"}
        and set(cap315_unres_unchanged) == {"10:8017", "12:9094"},
        "cap 0.315 5-changed / 2-unchanged breakdown mismatch",
    )
    cap_0p315_reversal_breakdown = {
        "n_total_scans_in_assignment_map": len(cap315_asg),
        "n_changed_from_exported_top": len(cap315_loc_changed) + len(cap315_unres_changed),
        "n_localized_changed": len(cap315_loc_changed),
        "n_unresolved_changed": len(cap315_unres_changed),
        "n_unresolved_unchanged": len(cap315_unres_unchanged),
        "localized_changed_from_top": cap315_loc_changed,
        "unresolved_changed_from_top": cap315_unres_changed,
        "unresolved_unchanged_from_top": cap315_unres_unchanged,
    }

    # 6. All 37 single-PSM deletions under the 0.0556 cap
    deletions_by_scan: dict[str, dict[str, object]] = {}
    for s in primary:
        sub_scans = [z for z in primary if z.key != s.key]
        sub_sum = summarize_records(
            enumerate_completed_assignments(sub_scans, codons, opp_rows, mode="listed", cap=PRIMARY_CAP)
        )
        deletions_by_scan[s.key] = {
            "n_assignments": sub_sum["n_assignments"],
            "mixed_reversals": sub_sum["mixed_reversals"],
            "aggregate_reversals": sub_sum["aggregate_reversals"],
            "mixed_num": sub_sum["mixed_num"],
            "mixed_den": sub_sum["mixed_den"],
            "min_mixed_fraction": sub_sum["min_mixed_fraction"],
            "all_num": sub_sum["all_num"],
            "all_den": sub_sum["all_den"],
            "min_all_fraction": sub_sum["min_all_fraction"],
        }
    mixed_rev_deletions = [k for k, v in deletions_by_scan.items() if int(v["mixed_reversals"]) > 0]
    agg_rev_deletions = [k for k, v in deletions_by_scan.items() if int(v["aggregate_reversals"]) > 0]
    zero_coord_loss_reversals = [
        k for k in mixed_rev_deletions if deletions_by_scan[k]["mixed_den"] == [8, 7]
    ]
    check(mixed_rev_deletions == ["01:5725", "07:22302", "10:7867"], "single-deletion reversal scan list mismatch")
    check(agg_rev_deletions == [], "unexpected aggregate reversal in single deletion")
    check(zero_coord_loss_reversals == ["10:7867"], "unexpected zero-coordinate-loss deletion scan list")

    return {
        "schema": "cc04_palsa_placement_bounds_v1",
        "conjecture_id": "4-soil-gaa-homocysteate",
        "revision": "rev5",
        "inputs_sha256": input_hashes,
        "zero_gag_ratio_label": "No finite ratio (zero GAG-X)",
        "conventions": [
            "Counts are ordered [GAA, GAG].",
            "Observed classification table keeps X, E, BOTH, UNRESOLVED, and EXCLUDED strictly separate from completed-assignment bounds; never mix discovery numerators with completion denominators.",
            "Completed assignments apply X-priority union at repeated coordinates (a coordinate assigned X in any scan counts once as X, else E).",
            "In score-capped analyses, the numerical cap applies strictly to alt_isomer_expect; absent alternatives never become zero and 07:22302 stays fixed in all printed-alternative sets.",
            "Minimizing assignments list 1-based peptide positions for unlocalized or moved scans; all unnamed scans retain their exported top placement.",
            "Ratios are exact fractions in GAA/GAG direction (null / 'No finite ratio (zero GAG-X)' when GAG numerator is 0); neither ratios nor assignment counts are probabilities, confidence intervals, odds ratios, or biological effect estimates.",
        ],
        "observed_classification_table": observed_table,
        "window_structure": window_structure,
        "adjustable_scans": adjustable_meta,
        "exhaustive_3072_placements": full_summary,
        "four_denominator_comparison_at_minimizing_assignment": four_den_rows,
        "denominator_k_threshold_ladder": {
            "formula_from_shifted_peptides": "23*(7+k)/210 for k unmodified GAG sites added on ten hit proteins (which supply 0 unmodified GAA and 14 unmodified GAG)",
            "sharp_zero_reversal_threshold_k": 3,
            "rows": k_threshold_ladder,
        },
        "unrestricted_variants": {
            "force_04_12352_retained": retain_12352_summary,
            "primary_expect_le_0p001": tight_summary,
        },
        "five_row_printed_alternative_hierarchy": hierarchy,
        "score_capped_printed_alternatives": {
            "cap_rule": "Permit printed alternative only if alt_isomer_expect <= cap; primary 37 scans and top scores stay frozen; no new FDR guarantee.",
            "first_mixed_reversal_cap_fraction": str(first_rev_cap),
            "first_mixed_reversal_cap_decimal": float(first_rev_cap),
            "first_mixed_reversal_trigger_scan": "10:7867",
            "cap_0p315_reversal_breakdown": cap_0p315_reversal_breakdown,
            "by_cap": by_cap,
        },
        "single_psm_deletions_at_0p0556_cap": {
            "n_tested": len(deletions_by_scan),
            "aggregate_reversal_scans": agg_rev_deletions,
            "mixed_reversal_scans": mixed_rev_deletions,
            "zero_coordinate_loss_reversal_scans": zero_coord_loss_reversals,
            "by_deleted_scan": deletions_by_scan,
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "root",
        nargs="?",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Case root directory (containing inputs/) or inputs directory.",
    )
    args = ap.parse_args()
    result = compute_placement_bounds(args.root.resolve())
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
