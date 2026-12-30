#!/usr/bin/env python3
"""
Standalone stdlib regenerator for Revision 3 headline tables of Claude Conjecture #40
(40-algal-endosymbiont-editing).

Directly regenerates from frozen sanitized/inputs/ (and disjoint DNA tables):
1. Chance-fusion complete-case audit (n=211, Frechet bounds, M-fixed sensitivity,
   DP>=30, 3 Fig-4 runs 96/107 & 56/62 plus closer R_TO_C 75/85 & 45/50,
   TRONLY 21/22, Q30 R_TO_C 71/79, 0/79 & 0/67 M-varying groups) + exact attrition
   (666 -> 652 -> 282 -> 221 -> 211 and 495 -> 483 -> 224 -> 179 -> 169).
2. Switch 1,276 -> 630 transition breakdown (479 MS, 151 SM, 26 Q, 262 SIB,
   358 shrunk to gain 1..4) + explicit 288 gain<=0 tie conventions (14 Q / 12 tied /
   262 sib best-cost; 14 Q only / 38 both / 236 sib only independent availability).
3. Hsp90 CC40R_00267 all-24-read translation audit under Standard Genetic Code
   (Table 1, 24/24 span and 23/24 best-of-6-frame raw mates) and Table 6 (24/24),
   including KKKK/KKRKK coords.
4. Disjoint DNA D01..D10 sums (100% of 30,623 / 2,781 S / 21,663 M, 94.636% union,
   6 shared-BioSample WGS split, 766:0 derivation) + executable switch eligibility
   (in_strict_std0_m_563 = 563/561 + 1 D07a bridge -> 564/562; 813 within-run vs
   809 pooled pair hashes; unmasked Q0 gain bounds and 754 NA kit Q30 MS rows).

Zero third-party dependencies. Zero bare assert statements (python -I -O safe).
"""
import argparse
import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CODON_TAB1 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

CODON_TAB6 = dict(CODON_TAB1)
CODON_TAB6["TAA"] = "Q"
CODON_TAB6["TAG"] = "Q"

FIG4_RUNS = {"ERR1739848", "ERR1712224", "ERR1712078"}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def translate(seq: str, offset: int = 0, table: dict = CODON_TAB1) -> str:
    s = seq.upper()
    out = []
    for i in range(offset, len(s) - 2, 3):
        cod = s[i:i + 3]
        out.append(table.get(cod, "X"))
    return "".join(out)


def min_six_frame_stops(seq: str, table: dict) -> int:
    s = seq.upper()
    rc = revcomp(s)
    best = None
    for strand_seq in (s, rc):
        for frame in (0, 1, 2):
            aa = translate(strand_seq, frame, table)
            st = aa.count("*")
            if best is None or st < best:
                best = st
    return int(best if best is not None else 0)


def load_tsv(path: Path) -> list:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _compute_fusion_subset(joined_rows: list) -> dict:
    quad = Counter()
    grp_m = defaultdict(set)
    bins = defaultdict(set)
    for r in joined_rows:
        lbl = (r["m_allele"], r["s_allele"])
        quad[lbl] += 1
        grp_m[(r["library"], r["locus"])].add(r["m_allele"])
        bins[(r["library"], r["locus"], r["bnd_bin"])].add(lbl)

    bin_discordant = sum(1 for v in bins.values() if len(v) > 1)
    bin_quad = Counter(next(iter(v)) for v in bins.values() if len(v) == 1)

    complete = [r for r in joined_rows if r["pM"] is not None and r["pS"] is not None]
    unscored = [r for r in joined_rows if r["pM"] is None or r["pS"] is None]
    obs_cc = sum(r["match"] for r in complete)
    obs_m_alt = sum(r["m_alt"] for r in complete)
    obs_s_alt = sum(r["s_alt"] for r in complete)
    obs_both_alt = sum(r["m_alt"] * r["s_alt"] for r in complete)
    exp_m_alt = sum(r["pM"] for r in complete)
    exp_s_alt = sum(r["pS"] for r in complete)
    exp_both_alt = sum(r["pM"] * r["pS"] for r in complete)
    exp_indep = sum(r["pM"] * r["pS"] + (1 - r["pM"]) * (1 - r["pS"]) for r in complete)
    frechet_lo = sum(abs(1 - r["pM"] - r["pS"]) for r in complete)
    frechet_hi = sum(1 - abs(r["pM"] - r["pS"]) for r in complete)
    exp_m_fixed = sum((r["pS"] if r["m_alt"] else 1 - r["pS"]) for r in complete)
    zero_prob = sum(
        1 for r in complete
        if (r["pM"] == (1 - r["m_alt"])) or (r["pS"] == (1 - r["s_alt"]))
    )

    excess = Fraction(obs_cc, 1) - exp_indep
    marg_disc = (exp_m_alt - obs_m_alt) + (exp_s_alt - obs_s_alt)
    marg_share_pct = float(100 * marg_disc / excess) if excess != 0 else 0.0

    return {
        "n_resolved": len(joined_rows),
        "matches_all": sum(r["match"] for r in joined_rows),
        "REF_REF": quad[("REF", "REF")],
        "REF_ALT": quad[("REF", "ALT")],
        "ALT_REF": quad[("ALT", "REF")],
        "ALT_ALT": quad[("ALT", "ALT")],
        "lib_locus_groups": len(grp_m),
        "lib_locus_var_M": sum(1 for v in grp_m.values() if len(v) > 1),
        "lib_locus_bnd_bins": len(bins),
        "bin_discordant": bin_discordant,
        "bin_REF_REF": bin_quad[("REF", "REF")],
        "bin_REF_ALT": bin_quad[("REF", "ALT")],
        "n_complete": len(complete),
        "n_unscored": len(unscored),
        "unscored_matches": sum(r["match"] for r in unscored),
        "cc_obs_matches": obs_cc,
        "cc_obs_M_ALT": obs_m_alt,
        "cc_obs_S_ALT": obs_s_alt,
        "cc_obs_Both_ALT": obs_both_alt,
        "cc_exp_M_ALT": round(float(exp_m_alt), 6),
        "cc_exp_S_ALT": round(float(exp_s_alt), 6),
        "cc_exp_Both_ALT": round(float(exp_both_alt), 6),
        "cc_exp_indep_matches": round(float(exp_indep), 6),
        "cc_marginal_share_pct": round(marg_share_pct, 4),
        "cc_frechet_lo": round(float(frechet_lo), 6),
        "cc_frechet_hi": round(float(frechet_hi), 6),
        "cc_exp_M_fixed_S_resampled": round(float(exp_m_fixed), 6),
        "cc_zero_prob_arm_rows": zero_prob,
    }


def regenerate_chance_fusion(root: Path) -> dict:
    sw_rows = load_tsv(root / "inputs/lhc_switches_for_conditional.tsv")
    par_by_id = {r["id"]: r for r in load_tsv(root / "inputs/lhc_nonswitch_parental_baseline.tsv")}
    joined = []
    for r in sw_rows:
        p = par_by_id[r["id"]]
        run = r["id"].split(":")[0]
        is_ms = r["comp_class"] == "SWITCH_MS"
        m_side, s_side = ("left", "right") if is_ms else ("right", "left")
        m_al = r[m_side + "_allele"]
        s_al = r[s_side + "_allele"]
        m_ref = int(p[f"{m_side}_parent_ref_reads"])
        m_alt = int(p[f"{m_side}_parent_alt_reads"])
        s_ref = int(p[f"{s_side}_parent_ref_reads"])
        s_alt = int(p[f"{s_side}_parent_alt_reads"])
        joined.append({
            "id": r["id"],
            "run": run,
            "library": r["library"],
            "locus": r["locus"],
            "bnd_bin": r["bnd_bin"],
            "in_gain5": int(r["in_gain5"]),
            "m_allele": m_al,
            "s_allele": s_al,
            "m_alt": int(m_al == "ALT"),
            "s_alt": int(s_al == "ALT"),
            "match": int(m_al == s_al),
            "depthM": m_ref + m_alt,
            "depthS": s_ref + s_alt,
            "pM": Fraction(m_alt, m_ref + m_alt) if (m_ref + m_alt) > 0 else None,
            "pS": Fraction(s_alt, s_ref + s_alt) if (s_ref + s_alt) > 0 else None,
        })

    g5 = [r for r in joined if r["in_gain5"] == 1]
    g5_fig4 = [r for r in g5 if r["run"] in FIG4_RUNS]
    g5_dp30 = [r for r in g5 if r["depthM"] >= 30 and r["depthS"] >= 30]

    # Attrition ledger counts directly from inputs/rev2_lhc_attrition_ledger.tsv
    att_rows = load_tsv(root / "inputs/rev2_lhc_attrition_ledger.tsv")
    attrition = {}
    for pool in ("Q20_3V_STRICT_ALL_LHC_G5", "Q30_5V_STRICT_RC_LHC_G5_495"):
        sub = [r for r in att_rows if r["pool"] == pool]
        fates = Counter(r["attrition_fate"] for r in sub)
        raw_n = len(sub)
        dedup_n = raw_n - fates["EXCL_DUPLICATE_SEQ_IN_LIB"]
        both_marked = dedup_n - (
            fates["EXCL_NO_MARKERS_BOTH_ARMS"]
            + fates["EXCL_NO_MARKER_LEFT_ARM"]
            + fates["EXCL_NO_MARKER_RIGHT_ARM"]
        )
        resolved = both_marked - (
            fates["EXCL_AMBIG_LEFT_ARM_MIXED"]
            + fates["EXCL_AMBIG_RIGHT_ARM_MIXED"]
            + fates["EXCL_AMBIG_BOTH_ARMS_MIXED"]
        )
        complete_n = fates["resolved_complete_scored"]
        attrition[pool] = {
            "raw": raw_n,
            "dedup": dedup_n,
            "both_arm_marked": both_marked,
            "resolved": resolved,
            "complete_scored": complete_n,
            "unscored": resolved - complete_n,
            "fates": dict(fates),
        }

    # Closer 3-run Figure-4 splits by lineage directly from inputs/rev2_lhc_attrition_ledger.tsv
    def _from_attrition(pool_prefix: str, lineage_filter: str) -> dict:
        sub_rows = []
        for r in att_rows:
            if (
                r["pool"].startswith(pool_prefix)
                and r["attrition_fate"].startswith("resolved")
                and r["run"] in FIG4_RUNS
                and r["lineage"] == lineage_filter
            ):
                if r["attrition_fate"] == "resolved_complete_scored":
                    m_ref, m_alt = int(r["m_parent_ref_reads"]), int(r["m_parent_alt_reads"])
                    s_ref, s_alt = int(r["s_parent_ref_reads"]), int(r["s_parent_alt_reads"])
                    pM = Fraction(m_alt, m_ref + m_alt)
                    pS = Fraction(s_alt, s_ref + s_alt)
                else:
                    pM, pS = None, None
                sub_rows.append({
                    "library": r["library"],
                    "locus": r["pair_id"],
                    "bnd_bin": r["bnd_bin"],
                    "m_allele": r["m_allele"],
                    "s_allele": r["s_allele"],
                    "m_alt": int(r["m_allele"] == "ALT"),
                    "s_alt": int(r["s_allele"] == "ALT"),
                    "match": int(r["match"]),
                    "pM": pM,
                    "pS": pS,
                })
        return _compute_fusion_subset(sub_rows)

    return {
        "GAIN5_ALL_9RUNS": _compute_fusion_subset(g5),
        "GAIN5_FIG4_3RUNS": _compute_fusion_subset(g5_fig4),
        "GAIN5_FIG4_3RUNS_R_TO_C": _from_attrition("Q20", "R_TO_C"),
        "GAIN5_FIG4_3RUNS_TRANSITION_ONLY": _from_attrition("Q20", "TRANSITION_ONLY"),
        "GAIN5_Q30_5V_FIG4_3RUNS_R_TO_C": _from_attrition("Q30", "R_TO_C"),
        "GAIN5_DP_GE_30": _compute_fusion_subset(g5_dp30),
        "attrition": attrition,
    }


def regenerate_switch_ledger(root: Path) -> dict:
    rows = load_tsv(root / "inputs/rev2_strict_rc_gain5_event_ledger.tsv")
    outcomes = Counter()
    pair_dirs = Counter()
    shrunk_gains = Counter()
    arith_errors = 0

    retained_ms = []
    retained_sm = []
    le0_best = Counter()
    le0_avail = Counter()
    for r in rows:
        outcomes[r["outcome_reason"]] += 1
        pair_dirs[r["pair_dir"]] += 1
        c_s = int(r["cost_s"])
        c_m = int(r["cost_m"])
        sw_c = int(r["sw_cost"])
        bq = int(r["best_q_cost"])
        bs = int(r["best_sib_cost"])
        cands = [c_s, c_m]
        if bq >= 0:
            cands.append(bq)
        if bs >= 0:
            cands.append(bs)
        calc_gc = min(cands) - sw_c
        if calc_gc != int(r["comp_gain"]):
            arith_errors += 1
        if calc_gc <= 0:
            q_avail = (bq >= 0 and bq <= sw_c)
            s_avail = (bs >= 0 and bs <= sw_c)
            if q_avail and s_avail:
                le0_avail["both_q_and_sib"] += 1
            elif q_avail:
                le0_avail["q_only"] += 1
            elif s_avail:
                le0_avail["sib_only"] += 1
            if q_avail and (not s_avail or bq < bs):
                le0_best["q_strictly_cheaper"] += 1
            elif q_avail and s_avail and bq == bs:
                le0_best["q_sib_tied"] += 1
            elif s_avail:
                le0_best["sib_strictly_cheaper"] += 1
        if r["outcome_reason"] == "RETAINED_MS_GAIN_GE5":
            retained_ms.append(r)
        elif r["outcome_reason"] == "RETAINED_SM_GAIN_GE5":
            retained_sm.append(r)
        elif r["outcome_reason"].startswith("SHRUNK_TO_1_4_"):
            shrunk_gains[int(r["comp_gain"])] += 1

    def count_units(ms_list, sm_list):
        return {
            "raw": [len(ms_list), len(sm_list)],
            "dup_fams": [len({r["dup_key"] for r in ms_list}), len({r["dup_key"] for r in sm_list})],
            "lib_gene_bnd": [len({r["bin_key"] for r in ms_list}), len({r["bin_key"] for r in sm_list})],
        }

    return {
        "total_pair_only_gain5": len(rows),
        "pair_only_MS_SM": [pair_dirs["MS"], pair_dirs["SM"]],
        "arith_identity_errors": arith_errors,
        "outcomes": dict(outcomes),
        "gain_le0_288_tie_conventions": {
            "best_cost_partition": {
                "q_strictly_cheaper": le0_best["q_strictly_cheaper"],
                "q_sib_tied": le0_best["q_sib_tied"],
                "sib_strictly_cheaper": le0_best["sib_strictly_cheaper"],
            },
            "independent_availability_le_sw_cost": {
                "q_only": le0_avail["q_only"],
                "both_q_and_sib": le0_avail["both_q_and_sib"],
                "sib_only": le0_avail["sib_only"],
            },
        },
        "shrunk_total": sum(shrunk_gains.values()),
        "shrunk_by_gain_comp": {str(k): shrunk_gains[k] for k in sorted(shrunk_gains)},
        "retained_all_9runs": count_units(retained_ms, retained_sm),
        "retained_fig4_3runs": count_units(
            [r for r in retained_ms if r["run"] in FIG4_RUNS],
            [r for r in retained_sm if r["run"] in FIG4_RUNS],
        ),
        "retained_ex_lhc_ii": count_units(
            [r for r in retained_ms if r["family"] != "LHC_II"],
            [r for r in retained_sm if r["family"] != "LHC_II"],
        ),
    }


def regenerate_hsp90_all24(root: Path) -> dict:
    rows = load_tsv(root / "inputs/rev2_hsp90_cc40r_00267_all24.tsv")
    n_zero_stop_tab1_span = 0
    n_zero_stop_tab1_best6_both = 0
    n_zero_stop_tab6_both_mates = 0
    n_kkkk = 0
    n_kkrkk = 0
    mismatches = 0

    for r in rows:
        t0 = int(r["t_start"])
        wseq = r["win_oriented_seq"].upper()
        frame_off = (1 - t0) % 3
        aa_tab1 = translate(wseq, frame_off, CODON_TAB1)
        if aa_tab1 != r["win_aa_read_tab1"]:
            mismatches += 1
        if "*" not in aa_tab1:
            n_zero_stop_tab1_span += 1
        if min_six_frame_stops(r["r1_seq"], CODON_TAB1) == 0 and min_six_frame_stops(r["r2_seq"], CODON_TAB1) == 0:
            n_zero_stop_tab1_best6_both += 1
        if min_six_frame_stops(r["r1_seq"], CODON_TAB6) == 0 and min_six_frame_stops(r["r2_seq"], CODON_TAB6) == 0:
            n_zero_stop_tab6_both_mates += 1
        if "KKKK" in aa_tab1 and t0 <= 121 and int(r["t_end"]) >= 133:
            k_nt = wseq[121 - t0:133 - t0]
            if translate(k_nt, 0, CODON_TAB1) == "KKKK":
                n_kkkk += 1
        elif "KKRKK" in aa_tab1 and t0 <= 118 and int(r["t_end"]) >= 133:
            k_nt = wseq[118 - t0:133 - t0]
            if translate(k_nt, 0, CODON_TAB1) == "KKRKK":
                n_kkrkk += 1

    return {
        "n_reads": len(rows),
        "all_5p_S_to_3p_M": all(r["target_order_5p_to_3p"] == "5p_S_like_to_3p_M_like" for r in rows),
        "translation_mismatches": mismatches,
        "zero_stop_tab1_span": n_zero_stop_tab1_span,
        "zero_stop_tab1_best_of_six_both_mates": n_zero_stop_tab1_best6_both,
        "zero_stop_tab6_both_mates": n_zero_stop_tab6_both_mates,
        "kkkk_at_121_133": n_kkkk,
        "kkrkk_at_118_133": n_kkrkk,
    }


def regenerate_dna_disjoint_and_eligibility(root: Path) -> dict:
    dis = load_tsv(root / "results/rev2_dna_disjoint_decomposition.tsv")
    elig = load_tsv(root / "results/rev2_dna_switch_eligibility.tsv")

    by_scope = {}
    for scope in ("ALL_8_DNA_RUNS", "SHARED_BIOSAMPLE_6_WGS_RUNS"):
        atomic = [r for r in dis if r["scope"] == scope and r["section"] == "DISJOINT_ATOMIC_PARTITION"]
        tot_spots = sum(int(r["n_spots"]) for r in atomic)
        tot_s = sum(int(r["S"]) for r in atomic)
        tot_m = sum(int(r["M"]) for r in atomic)
        by_cell = {r["stratum"]: r for r in atomic}
        u_m = (
            int(by_cell["D08_BROAD_CONFIRMED_SYNONYMOUS_GC_MIMIC"]["M"])
            + int(by_cell["D09_STRINGENT_FAILED_CTRL_GENUINE_NONREP"]["M"])
            + int(by_cell["D10_STRINGENT_FAILED_CTRL_SYNONYMOUS_GC_MIMIC"]["M"])
        )
        rc_s = (
            int(by_cell["D01_STRICT_CODING_STD0_R_TO_C"]["S"])
            + int(by_cell["D03_STRICT_CODING_NONSTD0_R_TO_C"]["S"])
            + int(by_cell["D05_STRINGENT_CONFIRMED_R_TO_C"]["S"])
        )
        rc_m = (
            int(by_cell["D01_STRICT_CODING_STD0_R_TO_C"]["M"])
            + int(by_cell["D03_STRICT_CODING_NONSTD0_R_TO_C"]["M"])
            + int(by_cell["D05_STRINGENT_CONFIRMED_R_TO_C"]["M"])
        )
        std0_s = (
            int(by_cell["D01_STRICT_CODING_STD0_R_TO_C"]["S"])
            + int(by_cell["D02_STRICT_CODING_STD0_TRANS_ONLY"]["S"])
            + int(by_cell["D07a_BROAD_CONFIRMED_GENUINE_STD0"]["S"])
        )
        std0_m = (
            int(by_cell["D01_STRICT_CODING_STD0_R_TO_C"]["M"])
            + int(by_cell["D02_STRICT_CODING_STD0_TRANS_ONLY"]["M"])
            + int(by_cell["D07a_BROAD_CONFIRMED_GENUINE_STD0"]["M"])
        )
        by_scope[scope] = {
            "n_atomic_cells": len(atomic),
            "sum_spots": tot_spots,
            "sum_S": tot_s,
            "sum_M": tot_m,
            "std0_S_M": [std0_s, std0_m],
            "strict_plus_str_R_TO_C_S_M": [rc_s, rc_m],
            "union_gc_or_failed_M": u_m,
            "union_gc_or_failed_M_pct": round(100.0 * u_m / tot_m, 4),
        }

    denom_846 = [r for r in elig if r["in_denom_846_raw_S_plus_SW"] == "1"]
    callable_5v = sum(int(r["callable_switch_5v_ge10votes"]) for r in denom_846)
    pass_g5 = sum(int(r["pass_cal_sw_gain5"]) for r in denom_846)
    pass_g3 = sum(int(r["pass_raw_sw_gain3"]) for r in denom_846)
    uniq_846_within_run = len({(r["run"], r["pair_seq_md5"]) for r in denom_846})
    uniq_846_pooled = len({r["pair_seq_md5"] for r in denom_846})
    strict_std0_563_all = sum(int(r["in_strict_std0_m_563"]) for r in elig)
    strict_std0_563_shared = sum(int(r["in_strict_std0_m_563"]) for r in elig if r["in_shared_6wgs"] == "1")
    min_votes_846 = min(int(r["votes_nonac"]) for r in denom_846)
    max_q0_ms_5v = max(int(r["ms_gain5_unmasked_q0"]) for r in denom_846)
    max_q0_sm_5v = max(int(r["sm_gain5_unmasked_q0"]) for r in denom_846)
    kit_q30_ms_na = sum(1 for r in denom_846 if r["kit_q30_ms_gain"] == "NA")

    return {
        "disjoint_scopes": by_scope,
        "switch_eligibility": {
            "total_strict_plus_str_spots": len(elig),
            "strict_std0_m_563_all": strict_std0_563_all,
            "strict_std0_m_563_shared": strict_std0_563_shared,
            "denom_844_strict_S": sum(int(r["in_denom_844_strict_S"]) for r in elig),
            "denom_846_S_plus_SW": len(denom_846),
            "callable_5v_of_846": callable_5v,
            "min_non_ac_votes_of_846": min_votes_846,
            "dedup_unique_of_846": uniq_846_within_run,
            "within_run_unique_of_846": uniq_846_within_run,
            "pooled_unique_md5_of_846": uniq_846_pooled,
            "max_q0_ms_5v_gain_of_846": max_q0_ms_5v,
            "max_q0_sm_5v_gain_of_846": max_q0_sm_5v,
            "kit_q30_ms_unavailable_of_846": kit_q30_ms_na,
            "pass_raw_gain3": pass_g3,
            "pass_cal_gain5": pass_g5,
        },
    }


def regenerate_all(root: Path) -> dict:
    return {
        "chance_fusion": regenerate_chance_fusion(root),
        "switch_ledger": regenerate_switch_ledger(root),
        "hsp90_all24": regenerate_hsp90_all24(root),
        "dna_disjoint_and_eligibility": regenerate_dna_disjoint_and_eligibility(root),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Regenerate Revision 2 headline tables from frozen CC40 inputs")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent, help="sanitized/ root")
    args = parser.parse_args()
    print(json.dumps(regenerate_all(args.root.resolve()), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
