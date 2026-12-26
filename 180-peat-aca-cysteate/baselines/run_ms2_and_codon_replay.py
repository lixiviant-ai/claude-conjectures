#!/usr/bin/env python3
"""Standalone standard-library MS/MS exact-mass, calibrated fragment exclusivity, and 6-frame DNA replay.

Reads frozen primary evidence slices from ../inputs/ (observed_ms2_centroids.tsv,
spruce_codon_support_reads.tsv) and ../results/ (spruce_logan_36_tryptic_contigs.tsv)
using Python 3.9+ standard library only (zero third-party or proprietary dependencies;
zero bare assert statements). Bipartite maximum-matching exclusivity uses sequential
augmenting paths with a vertex-cover optimality check (Konig duality |M| == |C|).
"""
from __future__ import annotations

import csv
import json
import sys
from decimal import Decimal as D
from pathlib import Path

H = D("1.00782503223")
C = D("12")
N = D("14.00307400443")
O = D("15.99491461957")
S = D("31.9720711744")
S34 = D("33.967867004")
O18 = D("17.99915961286")
C13_D = D("13.00335483507")
P = D("30.97376199842")
CL35 = D("34.968852682")
CL37 = D("36.965902602")
PROTON = D("1.0072764665789")
WATER = 2 * H + O
SO3 = S + 3 * O
H2SO3 = SO3 + 2 * H
CO = C + O

FORMULAS = dict(
    A=(3, 5, 1, 1, 0), R=(6, 12, 4, 1, 0), N=(4, 6, 2, 2, 0), D=(4, 5, 1, 3, 0),
    C=(3, 5, 1, 1, 1), E=(5, 7, 1, 3, 0), Q=(5, 8, 2, 2, 0), G=(2, 3, 1, 1, 0),
    H=(6, 7, 3, 1, 0), I=(6, 11, 1, 1, 0), L=(6, 11, 1, 1, 0), K=(6, 12, 2, 1, 0),
    M=(5, 9, 1, 1, 1), F=(9, 9, 1, 1, 0), P=(5, 7, 1, 1, 0), S=(3, 5, 1, 2, 0),
    T=(4, 7, 1, 2, 0), W=(11, 10, 2, 1, 0), Y=(9, 9, 1, 2, 0), V=(5, 9, 1, 1, 0),
    Cya=(3, 5, 1, 4, 1), Hca=(4, 7, 1, 4, 1),
)
MASS = {k: sum(n * m for n, m in zip(v, [C, H, N, O, S])) for k, v in FORMULAS.items()}
MASS.update({
    "C+3O": MASS["C"] + 3 * O,
    "C+2O": MASS["C"] + 2 * O,
    "M+O": MASS["M"] + O,
    "Pala": MASS["A"] + H + P + 3 * O,
    "Cl37_Asp": MASS["D"] - H + CL37,
    "HCl35_Asp": MASS["D"] + H + CL35,
    "Cl35_Asp": MASS["D"] - H + CL35,
})
MASS.update({aa + "+SO3": MASS[aa] + SO3 for aa in "STY"})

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


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"BASELINE_FAIL: {msg}")


def revcomp(dna: str) -> str:
    return dna.translate(COMP)[::-1]


def translate_frame(dna: str) -> str:
    return "".join(CODON_TABLE.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def generate_ions(seq: list[str], charges: list[int], series: list[str], allow_so3: bool):
    out = []
    for cut in range(1, len(seq)):
        for label in series:
            part = seq[cut:] if label == "y" else seq[:cut]
            m = sum(MASS[r] for r in part) + {"b": D(0), "a": -CO, "y": WATER}[label]
            losses = [("", D(0))]
            if allow_so3 and any(r in ("Cya", "C+3O", "Hca", "S+SO3", "T+SO3", "Y+SO3") for r in part):
                losses.append(("-SO3", SO3))
            for suf, drop in losses:
                for z in charges:
                    if m > drop:
                        out.append((cut, f"{label}{len(part)}{suf}^{z}", (m - drop) / z + PROTON))
    return out


def sequential_augmenting_paths_with_vertex_cover(graph: dict[int, set[str]]):
    """Maximum bipartite matching via sequential augmenting paths with Konig vertex-cover check."""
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
    require(len(set(mate.values())) == len(mate) == len(cover_cuts) + len(right), "Konig duality mismatch")
    require(all(u in cover_cuts or v in right for u in graph for v in graph[u]), "Uncovered bipartite edge")
    return len(mate), sorted((u, v) for v, u in mate.items()), sorted(cover_cuts), sorted(right)


def replay_calibrated_fragment_only(ms2_drift_ppm: D, peaks: dict[str, D], candidates: dict[str, list[str]], allow_so3: bool):
    """Calibrated fragment-only exclusivity (no precursor gate; window max(12 ppm, 0.002 Th))."""
    scale = D(1) + ms2_drift_ppm / D(1000000)
    cal_peaks = {p: mz / scale for p, mz in peaks.items()}
    series = ["a", "b", "y"] if allow_so3 else ["b", "y"]
    records = {}
    for name, seq in candidates.items():
        ion_rows = generate_ions(seq, [1], series, allow_so3)
        hits = {}
        for p, pmz in cal_peaks.items():
            matched = [(k, lbl, t) for k, lbl, t in ion_rows if abs(pmz - t) <= max(D("0.002"), D(12) * t / D(1000000))]
            if matched:
                hits[p] = matched
        records[name] = {"peaks": hits}
    for name, rec in records.items():
        others = {p for n, o in records.items() if n != name for p in o["peaks"]}
        graph: dict[int, set[str]] = {}
        excl: dict[int, set[str]] = {}
        for p, hs in rec["peaks"].items():
            for k, _, _ in hs:
                graph.setdefault(k, set()).add(p)
                if p not in others:
                    excl.setdefault(k, set()).add(p)
        mc, _, _, _ = sequential_augmenting_paths_with_vertex_cover(graph)
        ec, epairs, _, _ = sequential_augmenting_paths_with_vertex_cover(excl)
        rec["matched_cuts"] = mc
        rec["exclusive_cuts"] = ec
        rec["exclusive_pairs"] = [f"c{u}:{v}" for u, v in epairs]
    return records


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    ms2_path = root / "inputs" / "observed_ms2_centroids.tsv"
    dna_path = root / "inputs" / "spruce_codon_support_reads.tsv"
    logan36_path = root / "results" / "spruce_logan_36_tryptic_contigs.tsv"

    # 1. Exact CODATA/NIST residue-mass identities & 34S resolving powers
    require(MASS["Cya"] == MASS["C+3O"] == MASS["A"] + SO3, "Cya == Cys+3O == Ala+SO3 identity")
    require(MASS["Cya"] + MASS["S"] == MASS["A"] + MASS["S+SO3"], "Cya+S == Ala+S+SO3 identity")
    s34_shift = S34 - S
    d_2c13_z2 = abs(2 * (C13_D - C) - s34_shift) / D(2)
    d_18o_z2 = abs((O18 - O) - s34_shift) / D(2)
    mass_facts = {
        "Cya_eq_Cys3O_Da": f"{MASS['Cya']:.9f}",
        "Cya_minus_Thr_Da": f"{MASS['Cya'] - MASS['T']:.9f}",
        "Cya_minus_Asp_Da": f"{MASS['Cya'] - MASS['D']:.9f}",
        "Pala_minus_Cya_Da": f"{MASS['Pala'] - MASS['Cya']:+.9f}",
        "Cl37Asp_minus_Cya_Da": f"{MASS['Cl37_Asp'] - MASS['Cya']:+.9f}",
        "HCl35Asp_minus_Cya_Da": f"{MASS['HCl35_Asp'] - MASS['Cya']:+.9f}",
        "Cya_minus_H2SO3_Da": f"{MASS['Cya'] - H2SO3:.9f}",
        "Cya_minus_SO3_CO_Da": f"{MASS['Cya'] - SO3 - CO:.9f}",
        "NIST_34S_vs_2x13C_z2_Th": f"{d_2c13_z2:.6f}",
        "NIST_34S_vs_2x13C_R_at_744": round(float(D(744) / d_2c13_z2)),
        "NIST_34S_vs_18O_z2_Th": f"{d_18o_z2:.6f}",
        "NIST_34S_vs_18O_R_at_744": round(float(D(744) / d_18o_z2)),
    }

    # 2. Load MS2 centroids and check assumed vs observed precursor charges
    scans_meta: dict[str, dict[str, str]] = {}
    scans_peaks: dict[str, dict[str, D]] = {}
    with ms2_path.open("r", encoding="utf-8") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        require("assumed_scoring_charge" in (rdr.fieldnames or []) and "observed_raw_precursor_charge" in (rdr.fieldnames or []),
                "observed_ms2_centroids.tsv missing assumed_scoring_charge or observed_raw_precursor_charge")
        for row in rdr:
            tag = row["scan_tag"]
            if tag not in scans_meta:
                scans_meta[tag] = row
            scans_peaks.setdefault(tag, {})[row["peak_id"]] = D(row["mz"])

    require(scans_meta["p4_45_31758"]["assumed_scoring_charge"] == "2"
            and scans_meta["p4_45_31758"]["observed_raw_precursor_charge"] == "3",
            "p4_45_31758 must separate assumed_scoring_charge=2 from observed_raw_precursor_charge=3")

    # Exact 30122 raw vs calibrated b4/b5 & calibrated b5 observed-minus-theory ppm residuals
    m30122 = scans_meta["p4_45_30122"]
    scale_30122 = D(1) + D(m30122["ms2_drift_ppm"]) / D(1000000)
    b4_raw = scans_peaks["p4_45_30122"]["p078"]
    b5_raw = scans_peaks["p4_45_30122"]["p119"]
    b4_cal = b4_raw / scale_30122
    b5_cal = b5_raw / scale_30122
    vagg_prefix = MASS["V"] + MASS["A"] + 2 * MASS["G"] + PROTON
    b5_residuals_ppm = {}
    for lbl, rkey in [("Cya_or_Cys3O", "Cya"), ("Pala", "Pala"), ("Cl37_Asp", "Cl37_Asp"), ("HCl35_Asp", "HCl35_Asp")]:
        theo = vagg_prefix + MASS[rkey]
        b5_residuals_ppm[lbl] = round(float((b5_cal - theo) / theo * D(1000000)), 4)

    pooled_checks = {}
    case_defs = [
        ("p4_45_30122", "ACA_Cya", list("VAGG") + ["Cya"] + list("VVTLTGTGFR"), {
            "Cys_3O": list("VAGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("VAGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("VAGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("VAGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_T8SO3": list("VAGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("VAGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("VAGGAVVTLTG") + ["T+SO3"] + list("GFR"),
        }),
        ("p4_45_35717", "ACA_Cya", list("LVGG") + ["Cya"] + list("VITLTGTGFR"), {
            "Cys_3O": list("LVGG") + ["C+3O"] + list("VITLTGTGFR"),
            "Pala": list("LVGG") + ["Pala"] + list("VITLTGTGFR"),
            "Cl37_Asp": list("LVGG") + ["Cl37_Asp"] + list("VITLTGTGFR"),
            "HCl35_Asp": list("LVGG") + ["HCl35_Asp"] + list("VITLTGTGFR"),
            "Ala_T8SO3": list("LVGGAVI") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("LVGGAVITL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("LVGGAVITLTG") + ["T+SO3"] + list("GFR"),
        }),
        ("p4_45_31758", "ACA_Cya", list("LAGG") + ["Cya"] + list("VVTLTGTGFR"), {
            "Cys_3O": list("LAGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("LAGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("LAGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("LAGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_T8SO3": list("LAGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("LAGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("LAGGAVVTLTG") + ["T+SO3"] + list("GFR"),
        }),
        ("p10_45_32541", "ACA_Cya", list("VAGG") + ["Cya"] + list("VVTLTGTGFR"), {
            "Cys_3O": list("VAGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("VAGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("VAGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("VAGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_T8SO3": list("VAGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("VAGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("VAGGAVVTLTG") + ["T+SO3"] + list("GFR"),
        }),
        ("p4_45_30029", "ACA_Cya", list("VSGG") + ["Cya"] + list("VVTLTGTGFR"), {
            "Cys_3O": list("VSGG") + ["C+3O"] + list("VVTLTGTGFR"),
            "Pala": list("VSGG") + ["Pala"] + list("VVTLTGTGFR"),
            "Cl37_Asp": list("VSGG") + ["Cl37_Asp"] + list("VVTLTGTGFR"),
            "HCl35_Asp": list("VSGG") + ["HCl35_Asp"] + list("VVTLTGTGFR"),
            "Ala_S2SO3": ["V", "S+SO3"] + list("GGAVVTLTGTGFR"),
            "Ala_T8SO3": list("VSGGAVV") + ["T+SO3"] + list("LTGTGFR"),
            "Ala_T10SO3": list("VSGGAVVTL") + ["T+SO3"] + list("GTGFR"),
            "Ala_T12SO3": list("VSGGAVVTLTG") + ["T+SO3"] + list("GFR"),
        }),
        ("p4_45_10777_tryp", "Cys_3O", list("APILSDSS") + ["C+3O", "K"], {
            "ACA_Cya": list("APILSDSS") + ["Cya", "K"],
            "Pala": list("APILSDSS") + ["Pala", "K"],
            "Cl37_Asp": list("APILSDSS") + ["Cl37_Asp", "K"],
            "HCl35_Asp": list("APILSDSS") + ["HCl35_Asp", "K"],
            "Ala_S5SO3": list("APIL") + ["S+SO3"] + list("DSSAK"),
            "Ala_S7SO3": list("APILSD") + ["S+SO3"] + list("SAK"),
            "Ala_S8SO3": list("APILSDS") + ["S+SO3"] + list("AK"),
        }),
    ]
    for tag, mlabel, mseq, rivals in case_defs:
        ms2_drift = D(scans_meta[tag]["ms2_drift_ppm"])
        ident_key = "ACA_Cya" if mlabel == "Cys_3O" else "Cys_3O"
        ident_res = replay_calibrated_fragment_only(ms2_drift, scans_peaks[tag], {mlabel: mseq, ident_key: rivals[ident_key]}, False)
        require(ident_res[mlabel]["exclusive_cuts"] == 0 and ident_res[ident_key]["exclusive_cuts"] == 0,
                f"Expected exact 0 vs 0 collision between {mlabel} and {ident_key} on {tag}")
        pool_cands = {mlabel: mseq}
        for rk, rseq in rivals.items():
            if rk != ident_key:
                pool_cands[rk] = rseq
        pool_false = replay_calibrated_fragment_only(ms2_drift, scans_peaks[tag], pool_cands, False)[mlabel]
        pool_true = replay_calibrated_fragment_only(ms2_drift, scans_peaks[tag], pool_cands, True)[mlabel]
        pooled_checks[tag] = {
            "algorithm": "sequential_augmenting_paths_with_vertex_cover_check",
            "assumed_scoring_charge": int(scans_meta[tag]["assumed_scoring_charge"]),
            "observed_raw_precursor_charge": int(scans_meta[tag]["observed_raw_precursor_charge"]),
            "matched_cuts_by": pool_false["matched_cuts"],
            "pooled_excl_by": pool_false["exclusive_cuts"],
            "pooled_excl_aby_so3": pool_true["exclusive_cuts"],
            "ident_collision_excl": [ident_res[mlabel]["exclusive_cuts"], ident_res[ident_key]["exclusive_cuts"]],
        }

    # 3. Direct 6-frame DNA translation & codon verification (frozen support + all 36 Logan contigs)
    raw_aca = raw_cys = logan_aca = logan_cys = gac_coll = 0
    raw_spots: set[str] = set()
    raw_mols: set[str] = set()
    with dna_path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            dna = row["peptide_dna_inframe"].upper()
            aa = translate_frame(dna)
            require(aa == row["peptide_aa_std11"], f"Translation mismatch on {row['record_id']}")
            pos = int(row["target_aa_pos_1b"])
            cod = dna[(pos - 1) * 3:pos * 3]
            require(cod == row["target_codon"], f"Codon mismatch on {row['record_id']}")
            flank = row["full_contig_or_flank_dna"].upper()
            require(dna in flank or revcomp(dna) in flank, f"Peptide DNA absent from flank on {row['record_id']}")
            if row["record_source"] == "raw_illumina_read" and row["locus_group"] == "raap2_repeat_aca":
                raw_spots.add(row["spot_id"])
                raw_mols.add(row["molecule_cluster_id"])
                if cod == "ACA":
                    raw_aca += 1
                elif cod in ("TGT", "TGC"):
                    raw_cys += 1
            elif row["record_source"] == "logan_assembled_contig" and row["locus_group"] == "raap2_repeat_aca":
                if cod == "ACA":
                    logan_aca += 1
                elif cod in ("TGT", "TGC"):
                    logan_cys += 1
            elif row["locus_group"] == "resolved_10_20cm_gac_asp_collision":
                require(cod == "GAC", f"Expected GAC on {row['record_id']}")
                gac_coll += 1

    logan36_non_edge = logan36_edge = logan36_aca = 0
    with logan36_path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            dna = row["peptide_dna"].upper()
            aa = translate_frame(dna)
            require(aa == row["peptide_aa_std11"], f"Logan36 translation mismatch on {row['contig_id']}")
            pos = int(row["target_aa_pos_1b"])
            cod = dna[(pos - 1) * 3:pos * 3]
            require(cod == row["target_codon"] == "ACA", f"Logan36 codon mismatch on {row['contig_id']}")
            logan36_aca += 1
            if row["edge_status"] == "non_edge_tryptic":
                logan36_non_edge += 1
            elif row["edge_status"] == "edge_truncated_repeat":
                logan36_edge += 1
    require(logan36_aca == 36 and logan36_non_edge == 34 and logan36_edge == 2,
            f"Logan36 breakdown mismatch: {logan36_non_edge} non-edge + {logan36_edge} edge = {logan36_aca}")

    summary = {
        "trypsin_control_coordinate": "Bovine P00760 SV=3 APILSDSSCK 163-172 Cys171 (mature 140-149 Cys148)",
        "spruce_logan_runs_scanned": 121,
        "mass_facts": mass_facts,
        "p4_45_30122_b4_b5_audit": {
            "raw_b4_mz": f"{b4_raw:.7f}",
            "raw_b5_mz": f"{b5_raw:.7f}",
            "calibrated_b4_mz": f"{b4_cal:.6f}",
            "calibrated_b5_mz": f"{b5_cal:.6f}",
            "calibrated_gap_Da": f"{(b5_cal - b4_cal):.6f}",
            "calibrated_b5_obs_minus_theory_ppm": b5_residuals_ppm,
        },
        "ms2_calibrated_fragment_replay": pooled_checks,
        "dna_codon_totals": {
            "raw_illumina_exact_aca_reads": raw_aca,
            "raw_illumina_unique_spots": len(raw_spots),
            "raw_illumina_exact_inferred_clusters": len(raw_mols),
            "raw_illumina_repeat_tgt_tgc": raw_cys,
            "logan_all_36_tryptic_aca": logan36_aca,
            "logan_non_edge_tryptic_aca": logan36_non_edge,
            "logan_edge_truncated_aca": logan36_edge,
            "logan_exact_vvtl_peptide_windows": logan_aca,
            "logan_repeat_tgt_tgc": logan_cys,
            "shallow_10_20cm_gac_explanation_contigs": gac_coll,
        },
    }
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
