#!/usr/bin/env python3
"""Standalone stdlib-only reproduction of primary quantitative bounds for Claude Conjecture #24.

Reads only the frozen primary slices in ../inputs/ and ../results/ (zero external packages,
zero network calls, safe under `python -I -O`).
"""
import csv
import itertools
import json
import math
import os
import sys

RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CODE4_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "W", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

CODE1_TABLE = dict(CODE4_TABLE)
CODE1_TABLE["TGA"] = "*"


def revcomp(seq):
    return seq.translate(RC_TABLE)[::-1]


def read_fasta(path):
    records = {}
    cur = None
    buf = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    records[cur] = "".join(buf).upper()
                cur = line[1:]
                buf = []
            else:
                buf.append(line)
    if cur is not None:
        records[cur] = "".join(buf).upper()
    return records


def outward_poisson_q95(expected_reads):
    neg_ln_005 = -math.log(0.05)
    e_floor = math.floor(expected_reads * 100.0) / 100.0
    q_ceil = math.ceil((neg_ln_005 / e_floor) * 10000.0) / 10000.0
    return e_floor, q_ceil


def exact_conditional_q95(marker_len, target_len, n_marker):
    return (marker_len / target_len) * (0.05 ** (-1.0 / n_marker) - 1.0)


def global_affine_gotoh(q, r, match=2, mismatch=-3, gap_open=5, gap_ext=1):
    """Exact global Gotoh affine alignment where a gap of length L costs gap_open + (L - 1) * gap_ext."""
    neg_inf = -10 ** 9
    n, m = len(q), len(r)
    M = [[neg_inf] * (m + 1) for _ in range(n + 1)]
    Ix = [[neg_inf] * (m + 1) for _ in range(n + 1)]
    Iy = [[neg_inf] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0
    for i in range(1, n + 1):
        Ix[i][0] = -(gap_open + (i - 1) * gap_ext)
    for j in range(1, m + 1):
        Iy[0][j] = -(gap_open + (j - 1) * gap_ext)
    for i in range(1, n + 1):
        qi = q[i - 1]
        for j in range(1, m + 1):
            s = match if qi == r[j - 1] else mismatch
            M[i][j] = max(M[i - 1][j - 1], Ix[i - 1][j - 1], Iy[i - 1][j - 1]) + s
            Ix[i][j] = max(M[i - 1][j] - gap_open, Ix[i - 1][j] - gap_ext, Iy[i - 1][j] - gap_open)
            Iy[i][j] = max(M[i][j - 1] - gap_open, Iy[i][j - 1] - gap_ext, Ix[i][j - 1] - gap_open)
    return max(M[n][m], Ix[n][m], Iy[n][m])


def kmers(seq, k):
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    in_dir = os.path.join(root, "inputs")
    res_dir = os.path.join(root, "results")

    # 1. Sequencing totals & ENA reconciliation
    with open(os.path.join(res_dir, "dna_5run_sequencing_inventory.csv"), "r", encoding="utf-8") as fh:
        inv = list(csv.DictReader(fh))
    tot_pairs = sum(int(r["pairs"]) for r in inv)
    tot_mates = sum(int(r["mates"]) for r in inv)
    tot_bases = sum(int(r["total_bases"]) for r in inv)
    ena_mixed = sum(int(r["ena_metadata_count"]) for r in inv)
    print(f"[1] 5-run totals: pairs={tot_pairs:,} mates={tot_mates:,} bases={tot_bases:,} ({tot_bases/1e9:.2f} Gb) vs ENA mixed={ena_mixed:,}")

    # 2. Fixed-exposure Poisson & exact conditional two-Poisson/binomial 95% upper bounds (n=25 mates & n=14 distinct PE fragments)
    probes = {k.split("|")[0]: v for k, v in read_fasta(os.path.join(in_dir, "dna_10d_probes_and_controls.fa")).items()}
    l_c1_5 = sum(len(probes[g]) for g in ("10D_cox1", "10D_cob_stitched_5p_3p", "10D_nad7_5p", "10D_nad7_3p", "10D_nad5_stitched_5p_mid", "10D_nad1_5p"))
    l_c2_8 = sum(len(probes[g]) for g in ("10D_nad4", "10D_cox2", "10D_cox3", "10D_atp6_a", "10D_nad3", "10D_nad8", "10D_cr4_a", "10D_murf1_or_orf"))
    l_c2_7 = l_c2_8 - len(probes["10D_nad4"])
    l_all6 = l_c1_5 + len(probes["10D_nad4"])
    cal = json.load(open(os.path.join(res_dir, "dna_calibration_and_poisson_bounds.json"), "r", encoding="utf-8"))
    rpb1_n60 = sum(cal["per_run_marker_counts"][r]["10D_nuc_RPB1_GLMS01002459.1"]["n60"] for r in cal["per_run_marker_counts"])
    rpb1_frags = cal["rpb1_deduplication_and_conditional_bounds"]["rpb1_total_distinct_fragments"]
    ef_c1, q_c1 = outward_poisson_q95(rpb1_n60 * l_c1_5 / 1800)
    ef_c2_8, q_c2_8 = outward_poisson_q95(rpb1_n60 * l_c2_8 / 1800)
    qc25_c1 = exact_conditional_q95(1800, l_c1_5, rpb1_n60)
    qc25_c2 = exact_conditional_q95(1800, l_c2_8, rpb1_n60)
    qc25_cox1 = exact_conditional_q95(1800, 1672, rpb1_n60)
    qc14_c1 = exact_conditional_q95(1800, l_c1_5, rpb1_frags)
    qc14_c2 = exact_conditional_q95(1800, l_c2_8, rpb1_frags)
    qc14_cox1 = exact_conditional_q95(1800, 1672, rpb1_frags)
    print(
        f"[2] RPB1 nuclear bounds (k=0): fixed Poisson n={rpb1_n60} Class-1<={q_c1:.4f} Class-2<={q_c2_8:.4f}; "
        f"exact conditional n={rpb1_n60} mates: Class-1={100*qc25_c1:.3f}% Class-2={100*qc25_c2:.3f}% cox1={100*qc25_cox1:.3f}%; "
        f"exact conditional n={rpb1_frags} distinct frags: Class-1={100*qc14_c1:.3f}% Class-2={100*qc14_c2:.3f}% cox1={100*qc14_cox1:.3f}%"
    )

    # 3. Symmetric Track 4 (22-mer) filter ladder (S0..S6)
    t4 = json.load(open(os.path.join(res_dir, "dna_track4_guide_decomposition.json"), "r", encoding="utf-8"))
    st = t4["symmetric_filter_ladder_s0_to_s6"]["pooled_stages"]
    s0 = st["S0_raw_unfiltered"]
    s3 = st[[k for k in st if k.startswith("S3_")][0]]
    s6 = st[[k for k in st if k.startswith("S6_")][0]]
    print(
        f"[3] Symmetric Track 4 22-mers (T/R/D hits): S0={s0['target']['hits']}/{s0['rev']['hits']}/{s0['decoy']['hits']} -> "
        f"S3(LC)={s3['target']['hits']}/{s3['rev']['hits']}/{s3['decoy']['hits']} -> "
        f"S6(sym LC+motif)={s6['target']['hits']}/{s6['rev']['hits']}/{s6['decoy']['hits']} "
        f"(frags={s6['target']['distinct_fragments']}/{s6['rev']['distinct_fragments']}/{s6['decoy']['distinct_fragments']})"
    )

    # 4. Code-4 purifying-selection translation & opportunity means from frozen probe FASTA
    c4 = json.load(open(os.path.join(res_dir, "dna_guide_chaining_and_code4.json"), "r", encoding="utf-8"))
    ns_tot = s_tot = 0
    exp_unif = exp_cpos = 0.0
    cob426_c4 = cob426_c1 = ""
    for gene, gdata in c4["code4_purifying_selection_audit"]["by_gene"].items():
        seq = probes[gene]
        orf_start, orf_end = gdata["orf_bounds_0based"]
        for d in gdata["core_pos1_20_non_gu_diffs"]:
            p0 = d["pos0"]
            cstart = orf_start + 3 * ((p0 - orf_start) // 3)
            offset = (p0 - orf_start) % 3
            rcod = seq[cstart:cstart + 3]
            acod = rcod[:offset] + d["alt"] + rcod[offset + 1:]
            eff4 = "synonymous" if CODE4_TABLE[rcod] == CODE4_TABLE[acod] else "nonsynonymous"
            eff1 = "synonymous" if CODE1_TABLE[rcod] == CODE1_TABLE[acod] else "nonsynonymous"
            ns_tot += int(eff4 == "nonsynonymous")
            s_tot += int(eff4 == "synonymous")
            for phase_match in (False, True):
                vals = []
                for p in range(orf_start, orf_end):
                    if seq[p] == d["ref"] and (not phase_match or (p - p0) % 3 == 0):
                        cs = orf_start + 3 * ((p - orf_start) // 3)
                        of = (p - orf_start) % 3
                        rc0 = seq[cs:cs + 3]
                        ac0 = rc0[:of] + d["alt"] + rc0[of + 1:]
                        vals.append(int(CODE4_TABLE[rc0] != CODE4_TABLE[ac0]))
                if phase_match:
                    exp_cpos += sum(vals) / len(vals)
                else:
                    exp_unif += sum(vals) / len(vals)
            if gene == "10D_cob_stitched_5p_3p" and d["pos1"] == 426:
                cob426_c4 = f"{rcod}->{acod} ({CODE4_TABLE[rcod]}->{CODE4_TABLE[acod]}, {eff4})"
                cob426_c1 = f"{rcod}->{acod} ({CODE1_TABLE[rcod]}->{CODE1_TABLE[acod]}, {eff1})"
    print(f"[4] Code-4 core non-GU diffs: {ns_tot} NS / {s_tot} S ({100*ns_tot/(ns_tot+s_tot):.2f}% NS; uniform exp={exp_unif:.3f}, codon-pos exp={exp_cpos:.3f}); cob:426 Code-4={cob426_c4} vs Code-1={cob426_c1}")

    # 5. Finite sensitivity controls on Yoon Supp. Fig. 9f (nad7_5p:513..561)
    m48 = probes["10D_nad7_5p"][513:561]
    s36 = m48[12:]
    k24_36, k22_36, kt16_36 = kmers(s36, 24), kmers(s36, 22), kmers(s36.replace("T", ""), 16)
    miss36 = sum(
        1 for i in range(36) for b in "ACGT" if b != s36[i]
        and not (kmers(s36[:i] + b + s36[i + 1:], 24) & k24_36)
        and not (kmers(s36[:i] + b + s36[i + 1:], 22) & k22_36)
        and not (kmers((s36[:i] + b + s36[i + 1:]).replace("T", ""), 16) & kt16_36)
    )
    k24_48, k22_48, kt16_48 = kmers(m48, 24), kmers(m48, 22), kmers(m48.replace("T", ""), 16)
    miss48_d2 = sum(
        1 for i, j in itertools.combinations(range(48), 2)
        for bi in "ACGT" if bi != m48[i]
        for bj in "ACGT" if bj != m48[j]
        if not (kmers(m48[:i] + bi + m48[i + 1:j] + bj + m48[j + 1:], 24) & k24_48)
        and not (kmers(m48[:i] + bi + m48[i + 1:j] + bj + m48[j + 1:], 22) & k22_48)
        and not (kmers((m48[:i] + bi + m48[i + 1:j] + bj + m48[j + 1:]).replace("T", ""), 16) & kt16_48)
    )
    r_rev = revcomp(s36.replace("T", ""))
    hit_orient = len(kmers(revcomp(r_rev).replace("T", ""), 16) & kt16_36)
    hit_strip = len(kmers(revcomp(r_rev.replace("T", "")), 16) & kt16_36)
    print(f"[5] Supp Fig 9f finite controls: 36-nt d=1 miss_all3={miss36}/108, 48-nt d=2 miss_all3={miss48_d2}/10152, P(RC(R)) hits={hit_orient} vs RC(P(R)) hits={hit_strip}")

    # 6. Coral Fig. 6 uniform expectation + global affine conditional-anchor scoring
    coral_mrnas = {k.split()[0]: v for k, v in read_fasta(os.path.join(in_dir, "rna_coral_assembled_mrnas.fa")).items()}
    coral_guides = read_fasta(os.path.join(in_dir, "rna_coral_mapped_guides.fa"))
    coral_reads = read_fasta(os.path.join(in_dir, "rna_coral_arun_extra_reads.fa"))
    ends_by_g = {}
    for hdr in coral_guides:
        toks = dict(t.split("=", 1) for t in hdr.split()[1:] if "=" in t)
        ends_by_g.setdefault(toks["gene"], set()).add(int(toks["m0"].split("..")[0]))
    sites_by_g = {}
    for hdr in coral_reads:
        toks = dict(t.split("=", 1) for t in hdr.split()[1:] if "=" in t)
        sites_by_g.setdefault(toks["gene"], set()).add(int(toks["m0"]))
    unif_exp = sum(len(s) * len(ends_by_g.get(g, set())) / len(coral_mrnas[g]) for g, s in sites_by_g.items())
    ccond = json.load(open(os.path.join(res_dir, "rna_coral_conditional_scoring_exact.json"), "r", encoding="utf-8"))
    s570 = {r["competitor"]: global_affine_gotoh(r["query_seq"], r["competitor_seq"]) for r in ccond["locus_570_cox1_5_3"]["conditional_global_results_580543_TCATA"]}
    s353 = {r["competitor"]: global_affine_gotoh(r["query_seq"], r["competitor_seq"]) for r in ccond["locus_353_cox1_2_1"]["conditional_global_results_CAT"]}
    print(
        f"[6] Coral Fig 6: uniform_exp={unif_exp:.6f} (8/{unif_exp:.6f}={8/unif_exp:.2f}x); "
        f"global affine +2/-3/-5/-1 at 570: guide163={s570['guide_163_exact']} CCATA={s570['sibling_4312400_CCATA']} foldback={s570['foldback_anchored_best_3nt_stem_for_TCATA']} mature={s570['mature_cox1_5_3']}; "
        f"at 353: guide083_literal={s353['guide_083_literal_356C']} mature_literal={s353['mature_cox1_2_1_literal_356C']}"
    )


if __name__ == "__main__":
    main()
