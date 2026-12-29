#!/usr/bin/env python3
"""Reproduce baseline contrasts for Claude Conjecture #79 (Cyclothone germline-joined antibody).

Compares naive or unnormalized baseline interpretations against the reconciled,
host-depth-scaled, exact two-sample conditional Poisson, RefSeq-balanced symmetric V-only,
binomial hit-level retention, selection-sensitivity, and per-fish adjudicated analyses using only
frozen files in ../inputs/ and ../results/.

Runs cleanly with stdlib Python 3.9+ under `python -I -O`.
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Baseline consistency failure: {msg}")


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    in_dir = root / "inputs"
    res_dir = root / "results"

    runs = {r["run_accession"]: r for r in read_tsv(in_dir / "runs_20_cohort_metadata.tsv")}
    jrss = read_tsv(res_dir / "jrss_host_depth_denominators.tsv")
    vrss_sym = read_tsv(res_dir / "vrss_symmetric_vonly_and_mixed.tsv")
    div = read_tsv(in_dir / "non_ig_vset_divergence_reads.tsv")
    cnt = read_tsv(res_dir / "counts_combinatorial_bounds.tsv")
    sens = read_tsv(res_dir / "sensitivity_depth_matched.tsv")
    pw = read_tsv(res_dir / "immune_pathway_decay_summary.tsv")
    dnds_sens = read_tsv(res_dir / "dnds_sensitivity_matrix.tsv")

    print("=== Conjecture #79 Baseline vs. Reconciled Audit Contrast ===\n")

    # 1. Exact integer bases & Raw-Gb scaling vs. canonical strict-14 & 20-gene host-depth scaling
    all_pairs = sum(int(r["total_pairs"]) for r in runs.values())
    all_bp = sum(int(r["base_count"]) for r in runs.values())
    cyc_10 = [r for r in runs.values() if r["cohort_group"] == "primary_cyclothone"]
    cyc_pairs = sum(int(r["total_pairs"]) for r in cyc_10)
    cyc_bp = sum(int(r["base_count"]) for r in cyc_10)
    cyc_d14 = sum(float(r["nuclear_depth_strict14_x"]) for r in cyc_10)
    cyc_d20 = sum(float(r["nuclear_depth_20gene_x"]) for r in cyc_10)
    sig_bp = int(runs["SRR33529926"]["base_count"])
    sig_d14 = float(runs["SRR33529926"]["nuclear_depth_strict14_x"])
    sig_d20 = float(runs["SRR33529926"]["nuclear_depth_20gene_x"])

    require(all_pairs == 130104729 and all_bp == 39161394042, f"Cohort integer sum mismatch: {all_pairs}/{all_bp}")
    require(cyc_pairs == 61095717 and cyc_bp == 18433162718, f"Primary 10 integer sum mismatch: {cyc_pairs}/{cyc_bp}")
    require(abs(cyc_d14 - 4.0419) < 1e-4 and abs(sig_d14 - 2.0732) < 1e-4, "Canonical strict14 depth mismatch")

    raw_ratio = cyc_bp / sig_bp
    hd_ratio = cyc_d14 / sig_d14
    d20_ratio = cyc_d20 / sig_d20
    print("[1] Exact Integer Bases & Raw-Gb Scaling vs. Host-Depth & Exact Conditional Poisson")
    print(f"    20-run cohort total: {all_pairs:,} pairs | {all_bp:,} bp ({all_bp / 1e9:.3f} decimal Gb across 3 BioProjects)")
    print(f"    10-Cyclothone primary cohort: {cyc_pairs:,} pairs | {cyc_bp:,} bp ({cyc_bp / 1e9:.3f} Gb) | {cyc_d14:.4f}x strict-14 | {cyc_d20:.4f}x 20-gene")
    print(f"    Sigmops elongatus SRR33529926: {sig_bp:,} bp ({sig_bp / 1e9:.3f} Gb) | {sig_d14:.4f}x strict-14 | {sig_d20:.4f}x 20-gene")
    print(f"    Exposure ratio (10-Cyclothone / Sigmops): raw-bp={raw_ratio:.4f}x vs strict-14={hd_ratio:.4f}x (2.52x raw-bp inflation) vs 20-gene={d20_ratio:.4f}x")

    scaled_all10 = [
        r for r in jrss
        if r["record_type"] == "scaled_denominator_expectation"
        and r["subset_or_window"] in ("all_10_fish", "prjna720393_6fish_only")
        and r["rss_threshold"] == ">=15/16"
    ]
    for r in scaled_all10:
        print(
            f"    - {r['run_or_baseline']} ({r['subset_or_window']}, >=15/16): obs_cyc=0 | "
            f"raw-bp exp={float(r['exp_igj23_rawgb_exact_bases']):.2f} vs "
            f"strict14 exp={float(r['exp_igj23_hostdepth']):.2f} | "
            f"cond P0(strict14)={float(r['conditional_p0_igj23_strict14']):.2e} "
            f"(20-gene={float(r['conditional_p0_igj23_20gene']):.2e}, q05={float(r['q05_igj23_strict14']):.4f}) | "
            f"IgHJ cond P0={float(r['conditional_p0_ighj23_strict14']):.3f}"
        )
    scaled_all10_ge13 = {
        r["run_or_baseline"]: r
        for r in jrss
        if r["record_type"] == "scaled_denominator_expectation"
        and r["subset_or_window"] == "all_10_fish"
        and r["rss_threshold"] == ">=13/16"
    }
    hj_stom_ge13 = [
        float(scaled_all10_ge13[k]["conditional_p0_ighj23_strict14"])
        for k in ("G_atlanticum_SRR22396889", "S_elongatus_SRR33529926", "S_elongatus_pooled_3runs")
    ]
    print(
        f"    - Relaxed >=13/16 all-10 Stomiiformes IgHJ P_cond range: {min(hj_stom_ge13):.5f}-{max(hj_stom_ge13):.3f} "
        f"(Sigmops 926={hj_stom_ge13[1]:.6f}, Sigmops pooled={hj_stom_ge13[2]:.6f}, Gonostoma={hj_stom_ge13[0]:.6f})"
    )

    # 2. Symmetric Mixed vs. Catfish-IGHD Ablated vs. True V-Only BLASTX Classification
    print("\n[2] Symmetric RefSeq-Balanced Mixed vs. True V-Only V+RSS Classification (full window)")
    for reg in ("archived_mixed_refseq", "live_no_catfish_ighd_889", "live_true_vonly_657"):
        p_row = next(r for r in vrss_sym if r["section"] == "cohort_summary" and r["regime"] == reg and r["cohort_or_run"] == "primary_10_cyclothone")
        c_row = next(r for r in vrss_sym if r["section"] == "cohort_summary" and r["regime"] == reg and r["cohort_or_run"] == "seven_hostrich_controls" and r["window"] == "full")
        print(
            f"    - {reg}: primary_10 IG={p_row['ig_calls']} (IgV={p_row['igv_label_winners']}), TCR={p_row['tcr_calls']}, TIE={p_row['tie_calls']} | "
            f"7_controls IG={c_row['ig_calls']} (IgV={c_row['igv_label_winners']}), TCR={c_row['tcr_calls']}"
        )
    for reg in ("archived_mixed_refseq", "live_true_vonly_657"):
        pr = [float(r["primary_upper_or_ctrl_lower_ratio"]) for r in vrss_sym if r["section"] == "per_run_separation" and r["regime"] == reg and r["cohort_group"] == "primary"]
        cr = [float(r["primary_upper_or_ctrl_lower_ratio"]) for r in vrss_sym if r["section"] == "per_run_separation" and r["regime"] == reg and r["cohort_group"] == "control"]
        require(max(pr) < min(cr), f"Expected clean per-run separation on {reg}")
        print(f"    - Per-run descriptive separation ({reg}): max primary (IG+ties)/TCRV = {max(pr):.4f} < min control IgV/TCRV = {min(cr):.4f}")

    # 3. Unfiltered V-set IgSF (PIGR/CD300) vs. antibody-only 20*d > 3*L test
    print("\n[3] Unfiltered V-Set IgSF Stress Baseline vs. Antibody-Only 20*d > 3*L Check")
    for ds_name in ("non_ig_PIGR_CD300_stress", "disrupted_antibody_copies"):
        for alph in ("dna", "protein"):
            sub = [r for r in div if r["dataset"] == ds_name and r["alphabet"] == alph]
            qual = []
            for r in sub:
                L = len(r["query"])
                dh = sum(a != b for a, b in zip(r["query"], r["heavy_ref"]))
                dl = sum(a != b for a, b in zip(r["query"], r["light_ref"]))
                passed = (20 * dh > 3 * L) and (20 * dl > 3 * L)
                require(int(passed) == int(r["both_gt_15pct"]), f"Mismatch on {r['read_id']}")
                if passed:
                    qual.append(r)
            fams = sorted({r["family"] for r in qual})
            fishes = sorted({r["fish"] for r in qual})
            triggers = len(qual) >= 3 and len(fishes) >= 2
            print(
                f"    - {ds_name} ({alph}): qualifying={len(qual)}/{len(sub)}, "
                f"distinct_families={len(fams)}, distinct_fish={len(fishes)}, "
                f"triggers_3read_2fish={triggers}"
            )

    # 4. Per-fish combinatorial bounds + Parametric rate scaling vs. Binomial hit-level retention
    print("\n[4] Combinatorial Bounds, Parametric Rate Scaling & Binomial Hit-Level Retention (All 10 Primary Depths)")
    pois = next(r for r in cnt if r["table_name"] == "illustrative_poisson_all10")
    agg_r1 = next(
        r for r in cnt
        if r["table_name"] == "aggregate_sharp_bound"
        and r["relative_recovery_r"] == "1"
        and r["chain_mode"] == "common_weaker_chain"
    )
    print(f"    Naive aggregate Poisson (all 10 fish, mean=9): P(0) = {float(pois['exact_p_zero_decimal']):.6f}")
    print(f"    Sharp aggregate combinatorial (k=5, r=1, weaker chain): s={agg_r1['min_sum_s']}, P(zero)={agg_r1['exact_p_zero_fraction']} ({float(agg_r1['exact_p_zero_decimal']):.4f})")
    for scen in ("1_locus_ighv_23rss", "1_locus_ighv_23rss_half_rate", "5_locus_small_repertoire"):
        sr = next(r for r in sens if r["analysis_section"] == "calibrated_locus_sensitivity" and r["scenario"] == scen)
        print(
            f"    Modeled recovery rate ({scen}): "
            f"all-10 P(0)={100.0 * float(sr['exact_p0_all10']):.2f}%, "
            f"5-fish P(0) range=[{100.0 * float(sr['exact_p0_best5_252']):.2f}%, {100.0 * float(sr['exact_p0_worst5_252']):.2f}%]"
        )
    ds_rows = [r for r in sens if r["analysis_section"] == "binomial_hit_level_retention"]
    for r in ds_rows:
        if "SRR22396769" in r["scenario"] or "SRR22396850" in r["scenario"] or "SRR17816071" in r["scenario"] or "worst5" in r["scenario"]:
            print(
                f"    Binomial hit-level retention ({r['scenario']}): "
                f"analytic_ge1={100.0 * float(r['analytic_det_rate_ge1']):.2f}%, mean={r['sim_mean_hits']}, range=[{r['sim_min_hits']}, {r['sim_max_hits']}], sim_ge1={r['sim_det_rate_ge1']}"
            )

    # 5. Reconciled immune-pathway conditional Poisson tails & selection sensitivity
    print("\n[5] Reconciled Immune-Pathway Conditional Poisson Tails & Selection Sensitivity")
    by_g = {r["gene"]: r for r in pw}
    for g in ("CD79B", "APRIL", "C1Q", "C1R_C1S", "IGLC", "IGHM_TM"):
        r = by_g[g]
        print(
            f"    {g:8s}: obs={r['cyc_spots_10fish']} vs Sigmops={r['sigmops_SRR33529926_spots']} "
            f"(exp={r['expected_cyc_from_sigmops_strict14']}, cond P0={float(r['conditional_p0_strict14']):.2e}, q05={float(r['q05_strict14']):.4f})"
        )
    for scen in ("baseline_5block_341codons", "pool_full_IGL_gap_55", "pool_full_IGL_gap_57", "full_IGL_gap_55", "full_IGL_gap_57"):
        r1 = next(r for r in dnds_sens if r["scenario"] == scen and r["kappa"] == "1.0")
        r22 = next(r for r in dnds_sens if r["scenario"] == scen and r["kappa"] == "2.2")
        print(
            f"    Selection ({scen}, {r1['codons_n']} codons): "
            f"k=1.0 omega={r1['omega_JC']} [{r1['ci95_lo']}-{r1['ci95_hi']}]; "
            f"k=2.2 omega={r22['omega_JC']} [{r22['ci95_lo']}-{r22['ci95_hi']}]"
        )

    print("\nBASELINE CONTRAST REPRODUCED SUCCESSFULLY.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
