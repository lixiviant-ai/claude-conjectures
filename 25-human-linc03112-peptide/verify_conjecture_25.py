#!/usr/bin/env python3
"""Standalone zero-dependency verifier for Claude Conjecture #25 (Human LINC03112 42-aa micropeptide).

Recomputes Pillars A-F independently from frozen public inputs and result tables using
Python standard library only (zero external packages, zero bare assert statements,
safe under `python -I -O`). Includes `--self-test` mode verifying deliberate negative
mutations are rejected.
"""
import argparse
import bisect
import csv
import hashlib
import itertools
import json
import math
import pathlib
import shutil
import sys
import tempfile
import time
from collections import Counter
from fractions import Fraction as Q
from math import comb

CODON_TABLE = dict(zip(
    map("".join, itertools.product("TCAG", repeat=3)),
    "FFLLSSSSYY**CC*W" + "LLLLPPPPHHQQRRRR" + "IIIMTTTTNNKKSSRR" + "VVVVAAAADDEEGGGG",
))

KD10 = {
    "A": 18, "R": -45, "N": -35, "D": -35, "C": 25,
    "Q": -35, "E": -35, "G": -4, "H": -32, "I": 45,
    "L": 38, "K": -39, "M": 19, "F": 28, "P": -16,
    "S": -8, "T": -7, "W": -9, "Y": -13, "V": 42,
}

# Neutral residue elemental formulas (C, H, N, O, S) excluding terminal H2O
AA_FORMULA = {
    "A": (3, 5, 1, 1, 0), "R": (6, 12, 4, 1, 0), "N": (4, 6, 2, 2, 0), "D": (4, 5, 1, 3, 0),
    "C": (3, 5, 1, 1, 1), "Q": (5, 8, 2, 2, 0), "E": (5, 7, 1, 3, 0), "G": (2, 3, 1, 1, 0),
    "H": (6, 7, 3, 1, 0), "I": (6, 11, 1, 1, 0), "L": (6, 11, 1, 1, 0), "K": (6, 12, 2, 1, 0),
    "M": (5, 9, 1, 1, 1), "F": (9, 9, 1, 1, 0), "P": (5, 7, 1, 1, 0), "S": (3, 5, 1, 2, 0),
    "T": (4, 7, 1, 2, 0), "W": (11, 10, 2, 1, 0), "Y": (9, 9, 1, 2, 0), "V": (5, 9, 1, 1, 0),
}


class VerificationError(RuntimeError):
    pass


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def read_fasta(path: pathlib.Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def translate(dna: str) -> str:
    return "".join(CODON_TABLE[dna[i:i + 3]] for i in range(0, len(dna) - 2, 3))


def peptide_formula(seq: str, add_c=0, add_h=0, add_n=0, add_o=0, add_s=0) -> tuple[int, int, int, int, int]:
    c, h, n, o, s = add_c, 2 + add_h, add_n, 1 + add_o, add_s  # + H2O for intact peptide
    for aa in seq:
        rc, rh, rn, ro, rs = AA_FORMULA[aa]
        c += rc; h += rh; n += rn; o += ro; s += rs
    return (c, h, n, o, s)


def endpoint_expected_aa(dna129: str, p: float) -> float:
    """Bounded expected differing sense residues over codons 2..42 (<= 41), ATG fixed."""
    ans = 0.0
    for i in range(3, 126, 3):
        c = dna129[i:i + 3]
        aa0 = CODON_TABLE[c]
        same = sense = 0.0
        for alt, aa in CODON_TABLE.items():
            if aa == "*":
                continue
            pr = 1.0
            for x, y in zip(c, alt):
                pr *= (1.0 - p) if x == y else (p / 3.0)
            sense += pr
            if aa == aa0:
                same += pr
        ans += 1.0 - (same / sense)
    return ans


def solve_3x3(cols, rhs):
    a = [[cols[c][r] for c in range(3)] + [Q(rhs[r])] for r in range(3)]
    for i in range(3):
        piv = next((r for r in range(i, 3) if a[r][i] != 0), None)
        if piv is None:
            return None
        a[i], a[piv] = a[piv], a[i]
        pv = a[i][i]
        a[i] = [v / pv for v in a[i]]
        for r in range(3):
            if r != i and a[r][i] != 0:
                fac = a[r][i]
                a[r] = [u - fac * v for u, v in zip(a[r], a[i])]
    return [row[3] for row in a]


def enumerate_vertices(cols, rhs):
    verts = set()
    for idxs in itertools.combinations(range(len(cols)), 3):
        sol = solve_3x3([cols[i] for i in idxs], rhs)
        if sol is None or any(v < 0 for v in sol):
            continue
        x = [Q(0)] * len(cols)
        for i, v in zip(idxs, sol):
            x[i] = v
        for r in range(3):
            require(sum(x[j] * cols[j][r] for j in range(len(cols))) == rhs[r], "Linear mixture residual mismatch")
        verts.add(tuple(x))
    return sorted(verts)


def floor_pct(frac: Q, dp: int) -> float:
    scale = 10 ** dp
    val = frac * 100 * scale
    return (val.numerator // val.denominator) / scale


def ceil_pct(frac: Q, dp: int) -> float:
    scale = 10 ** dp
    val = frac * 100 * scale
    return ((val.numerator + val.denominator - 1) // val.denominator) / scale


def verify_manifest(root: pathlib.Path) -> dict:
    mpath = root / "results" / "sha256_manifest.json"
    require(mpath.is_file(), "Missing results/sha256_manifest.json")
    raw_m = mpath.read_bytes()
    require(b"\r" not in raw_m, "CRLF byte detected in results/sha256_manifest.json")
    manifest = json.loads(raw_m.decode("utf-8"))
    entries = manifest.get("files", [])
    require(isinstance(entries, list) and len(entries) == manifest.get("file_count"), "Malformed manifest file_count")

    expected_map = {}
    for e in entries:
        rel = e["path"]
        require(rel not in expected_map, f"Duplicate manifest entry: {rel}")
        expected_map[rel] = e

    actual_set = set()
    for sub in ("inputs", "results", "baselines"):
        sdir = root / sub
        if not sdir.exists():
            continue
        for p in sorted(sdir.rglob("*")):
            if p.is_file():
                rel = p.relative_to(root).as_posix()
                if rel != "results/sha256_manifest.json":
                    actual_set.add(rel)

    missing = sorted(set(expected_map.keys()) - actual_set)
    extra = sorted(actual_set - set(expected_map.keys()))
    require(not missing, f"Missing manifested files: {missing}")
    require(not extra, f"Extra untracked files outside manifest: {extra}")

    for rel, e in sorted(expected_map.items()):
        p = root / rel
        data = p.read_bytes()
        require(b"\r" not in data, f"CRLF byte detected in {rel}")
        require(len(data) == int(e["bytes"]), f"Byte-size mismatch in {rel}: {len(data)} != {e['bytes']}")
        digest = hashlib.sha256(data).hexdigest()
        require(digest == e["sha256"], f"SHA-256 mismatch in {rel}")

    return {"manifest_files_verified": len(expected_map)}


def verify_pillars_abc(root: pathlib.Path) -> dict:
    inp = root / "inputs"
    res = root / "results"

    # Pillar A: GRCh38 chrX reverse-complement ORF & zebrafish/frog synonymous codon diffs
    chrx_plus = next(iter(read_fasta(inp / "evo_rna_human_grch38_chrX_plus129.fa").values()))
    human_orf = revcomp(chrx_plus)
    target_aa = "MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI*"
    require(len(human_orf) == 129 and translate(human_orf) == target_aa, "Human GRCh38 42-aa ORF mismatch")

    homologs = read_fasta(inp / "evo_rna_pillar_a_homolog_orfs_129nt.fa")
    zf1 = homologs["Danio_rerio_chr1_ENSDART00000187194.1_dhrsx"]
    zf2 = homologs["Danio_rerio_chr9_XM_068223699.1_LOC101884336"]
    frog = homologs["Xenopus_tropicalis_chr2_ENSXETT00000098201.2"]
    zf1_diffs = sum(1 for i in range(0, 126, 3) if human_orf[i:i + 3] != zf1[i:i + 3])
    zf2_diffs = sum(1 for i in range(0, 126, 3) if human_orf[i:i + 3] != zf2[i:i + 3])
    frog_diffs = sum(1 for i in range(0, 126, 3) if human_orf[i:i + 3] != frog[i:i + 3])
    require(translate(zf1) == target_aa and zf1_diffs == 29, f"Zebrafish chr1 mismatch: {zf1_diffs}")
    require(sum(a != b for a, b in zip(translate(zf2), target_aa)) == 1 and zf2_diffs == 19, "Zebrafish chr9 mismatch")
    require(translate(frog) == target_aa and frog_diffs == 26, f"Xenopus mismatch: {frog_diffs}")

    # Pillar B: DHRSX-blinded synteny master ledger (38 species, 80 loci) + Ohnolog A evidence
    with (res / "evo_rna_pillar_b_38species_master_ledger.tsv").open(encoding="utf-8") as fh:
        master = list(csv.DictReader(fh, delimiter="\t"))
    species = {r["species"] for r in master}
    require(len(species) == 38 and len(master) == 80, f"Master ledger size mismatch: {len(species)}/{len(master)}")
    for r in master:
        require(translate(r["dna_129"]) == r["aa_43"], f"Master ledger translation mismatch: {r['species']}")
    b_syn_focal = [
        r for r in master
        if r["blinded_synteny_class"] == "Ohnolog_B_syntenic"
        and r["clade"] in ("Gadiformes", "Outgroup_Gadiformes_Sister", "Elopomorpha")
    ]
    require(len(b_syn_focal) == 35, f"Expected 35 focal syntenic Ohnolog B rows, got {len(b_syn_focal)}")
    b_disrupted = [
        r for r in b_syn_focal
        if (5 * int(r["zf_dhrsx_cov_aa"]) < 2 * 324)
        and (5 * int(r["gmo_dhrsx_cov_aa"]) < 2 * 284)
        and int(r["ex5_intact_no_stop_count"]) == 0
    ]
    b_intact = [r for r in b_syn_focal if r not in b_disrupted]
    require(len(b_disrupted) == 34 and [r["species"] for r in b_intact] == ["Zeus_faber"], "Blinded Ohnolog B disruption check failed")
    zeus_b = b_intact[0]
    require(
        int(zeus_b["ex5_intact_no_stop_count"]) == 4
        and int(zeus_b["ex6_intact_no_stop_count"]) == 5
        and int(zeus_b["zf_dhrsx_cov_aa"]) == 191,
        "Zeus faber Ohnolog B exon/coverage mismatch (expected 4/5 longer, 5/6 wider, 191/324)",
    )
    require(sum(int(r["dn400k_N_bp"]) > 0 for r in b_disrupted) == 13, "Expected 13/34 N-bearing disrupted B windows")
    require(
        sum(int(r["dn400k_N_bp"]) > 0 and r["has_gadiformes_ex3_tga_stop_scar"] == "True" for r in b_disrupted) == 8,
        "Expected 8/18 scar-bearing B windows with N in 400 kb",
    )
    lep = [r for r in master if r["species"] == "Lepisosteus_oculatus" and r["contig"] == "NC_023192.1"]
    dan9 = [r for r in master if r["species"] == "Danio_rerio" and r["contig"] == "NC_007120.7"]
    uncls = [r for r in master if r["blinded_synteny_class"] == "Unclassified_synteny_insufficient"]
    require(len(lep) == 1 and lep[0]["blinded_synteny_class"] == "Ancestral_pre3R", "Lepisosteus pre-3R label mismatch")
    require(len(dan9) == 1 and dan9[0]["blinded_synteny_class"] == "Ohnolog_B_syntenic", "Danio chr9 Ohnolog B label mismatch")
    require(len(uncls) == 1 and uncls[0]["contig"] == "JAOPJI010015445.1", "Unclassified short contig check failed")

    # Join Ohnolog A evidence to master ledger: separate interval homology, intact ORF, linkage & assembled dhrsx
    with (res / "evo_rna_pillar_b_ohnolog_a_evidence.tsv").open(encoding="utf-8") as fh:
        ohn_a_ev = list(csv.DictReader(fh, delimiter="\t"))
    require(len(ohn_a_ev) == 38, f"Ohnolog A evidence size mismatch: {len(ohn_a_ev)}")
    n_present = sum(r["dhrsx_locus_category"] != "ohnolog_A_assembly_break_no_assembled_dhrsx" for r in ohn_a_ev)
    require(n_present == 37, f"Expected 37/38 species retaining assembled dhrsx, got {n_present}")

    linked_rows = [ev for ev in ohn_a_ev if ev["evidence_level"] == "syntenic_linked_dhrsx_homolog"]
    require(len(linked_rows) == 34, f"Expected 34 linked loci, got {len(linked_rows)}")
    intact_a_loci = []
    disrupted_a_loci = []
    no_orf_a_loci = []
    pre3r_loci = []
    for ev in linked_rows:
        cat = ev["dhrsx_locus_category"]
        if cat == "pre3R_ancestral_syntenic":
            require(ev["species"] == "Lepisosteus_oculatus" and ev["has_intact_42aa_orf"] == "True", "Bad pre-3R row")
            pre3r_loci.append(ev["species"])
            continue
        if cat == "ohnolog_A_syntenic_dhrsx_without_42aa_orf":
            require(ev["has_syntenic_42aa_orf"] == "False" and ev["has_homologous_upstream_interval"] == "False", f"Bad no-ORF row: {ev['species']}")
            no_orf_a_loci.append(ev["species"])
            continue
        found = [
            r for r in master
            if r["blinded_synteny_class"] == "Ohnolog_A_syntenic"
            and (r["accession"], r["contig"], r["bed0_start"], r["bed0_end"])
            == (ev["accession"], ev["orf_a_contig"], ev["orf_a_bed0_start"], ev["orf_a_bed0_end"])
        ]
        require(len(found) == 1, f"Failed to join Ohnolog A locus for {ev['species']}")
        r = found[0]
        dna = r["dna_129"]
        aa = translate(dna)
        intact = (len(dna) == 129 and dna[:3] == "ATG" and "*" not in aa[:42] and aa[42:] == "*")
        require(str(intact) == r["intact_42aa_orf"] and str(intact) == ev["has_intact_42aa_orf"], f"Intact A ORF flag mismatch for {r['species']}")
        require(ev["has_homologous_upstream_interval"] == "True", f"Homologous interval flag mismatch for {r['species']}")
        if intact:
            require(cat == "ohnolog_A_syntenic_with_42aa_orf" and ev["has_syntenic_42aa_orf"] == "True", f"Expected intact A category/flag for {r['species']}")
            intact_a_loci.append(r["species"])
        else:
            require(
                r["species"] == "Gadus_macrocephalus"
                and cat == "ohnolog_A_syntenic_disrupted_homologous_interval"
                and ev["has_syntenic_42aa_orf"] == "False"
                and r["contig"] == "NC_082388.1" and r["strand"] == "-"
                and (int(r["bed0_start"]), int(r["bed0_end"])) == (2354118, 2354247)
                and dna[:3] == "CAG" and dna[90:93] == "TAA"
                and aa == "QRCTRSYRRCARRVALFIFAILLILYVILW*ICRDVDCDHGI*"
                and int(r["zf_dhrsx_cov_aa"]) == 130 and int(r["gmo_dhrsx_cov_aa"]) == 123
                and int(r["ex5_intact_no_stop_count"]) == 2,
                f"Pacific cod disrupted Ohnolog A interval check failed: {r['species']}",
            )
            disrupted_a_loci.append(r["species"])

    require(
        len(intact_a_loci) == 29
        and disrupted_a_loci == ["Gadus_macrocephalus"]
        and sorted(no_orf_a_loci) == ["Ciliata_mustela", "Coryphaenoides_armatus", "Trisopterus_luscus"]
        and pre3r_loci == ["Lepisosteus_oculatus"],
        f"Unexpected 34-linked breakdown: {len(intact_a_loci)}/{disrupted_a_loci}/{no_orf_a_loci}/{pre3r_loci}",
    )

    mp_ev = [ev for ev in ohn_a_ev if ev["species"] == "Merluccius_productus"]
    require(
        len(mp_ev) == 1
        and mp_ev[0]["orf_a_contig"] == "JAOPJI010015445.1"
        and mp_ev[0]["has_syntenic_42aa_orf"] != "True"
        and mp_ev[0]["has_syntenic_42aa_orf"] == "Uncertain"
        and mp_ev[0]["syntenic_a_linkage"] == "unclassified_synteny_insufficient",
        "Merluccius productus JAOPJI010015445.1 must preserve uncertain linkage (not has_syntenic_42aa_orf=True)",
    )

    # Direct FASTA verification of exon-3 AGA->TGA scar aligning to zebrafish dhrsx residue 38 (E38) + all 3 anchors
    zf_prot = next(iter(read_fasta(inp / "evo_rna_pillar_b_dhrsx_zf_NP_001243648.1.fa").values()))
    require(len(zf_prot) == 324 and zf_prot[37] == "E", "Zebrafish dhrsx NP_001243648.1 residue 38 mismatch")
    scar_fa = read_fasta(inp / "evo_rna_pillar_b_gadiformes_ex3_scar_78nt.fa")
    with (res / "evo_rna_pillar_b_gadiformes_ex3_scar.tsv").open(encoding="utf-8") as fh:
        scars = list(csv.DictReader(fh, delimiter="\t"))
    require(len(scar_fa) == 19 and len(scars) == 19, f"Exon-3 scar record count mismatch: {len(scar_fa)}/{len(scars)}")
    scar_by_sp = {"_".join(k.split("_")[:2]): seq for k, seq in scar_fa.items()}
    fa_tga = 0
    tga_species = set()
    fa_aga_species = []
    for r in scars:
        sp = r["species"]
        require(sp in scar_by_sp, f"Missing scar FASTA record for {sp}")
        dna78 = scar_by_sp[sp]
        require(len(dna78) == 78 and "N" not in dna78 and dna78 == r["dna_window_78nt"].upper(), f"Exon-3 scar DNA mismatch for {sp}")
        aa26 = translate(dna78)
        require(aa26 == r["aa_window_26aa"], f"Exon-3 scar translation mismatch for {sp}")
        cod38 = dna78[6:9]
        require(cod38 == r["exon3_res38_codon"] and int(r["zf_dhrsx_res1based"]) == 38 and r["zf_dhrsx_aa"] == "E", f"Residue-38 codon mismatch for {sp}")
        if cod38 == "TGA":
            require(aa26[2] == "*", f"Expected stop at residue 38 for {sp}")
            fa_tga += 1
            tga_species.add(sp)
        elif cod38 == "AGA":
            require(aa26[2] == "R", f"Expected Arg at residue 38 for {sp}")
            fa_aga_species.append(sp)
        else:
            raise VerificationError(f"Unexpected residue-38 codon {cod38} in {sp}")
        if sp == "Gadus_morhua":
            require(
                int(r["hsp_rel_bp_from_orf_end"]) == 11710
                and int(r["block78_rel_bp_from_orf_end"]) == 11743
                and int(r["triplet_rel_bp_from_orf_end"]) == 11749
                and int(r["triplet_bed0_start"]) == 12175886
                and int(r["triplet_bed0_end"]) == 12175889,
                "Gadus morhua exon-3 anchor coordinates mismatch",
            )
        if sp == "Zeus_faber":
            require(
                int(r["hsp_rel_bp_from_orf_end"]) == 16628
                and int(r["block78_rel_bp_from_orf_end"]) == 16700
                and int(r["triplet_rel_bp_from_orf_end"]) == 16706
                and int(r["triplet_bed0_start"]) == 2599918
                and int(r["triplet_bed0_end"]) == 2599921,
                "Zeus faber exon-3 anchor coordinates mismatch",
            )
    require(fa_tga == 18 and fa_aga_species == ["Zeus_faber"], f"Zeiogadaria scar FASTA mismatch: tga={fa_tga}, aga={fa_aga_species}")

    # Direct FASTA pairwise translation, bounded endpoint neutral model (<=41) & strict sensitivity subsets
    fish_orfs_raw = read_fasta(inp / "evo_rna_pillar_b_fish_ohnolog_b_orfs.fa")
    fish_by_sp = {"_".join(k.split("_")[:2]): seq for k, seq in fish_orfs_raw.items()}
    require(len(fish_orfs_raw) == 35, f"Unexpected fish Ohnolog B FASTA count: {len(fish_orfs_raw)}")

    def check_fish_pair(rec: dict, tag: str) -> int:
        s1, s2 = fish_by_sp[rec["sp1"]], fish_by_sp[rec["sp2"]]
        require(len(s1) == 129 and len(s2) == 129, f"Bad fish ORF length in {tag}")
        aa1_full, aa2_full = translate(s1), translate(s2)
        require(aa1_full.endswith("*") and aa2_full.endswith("*"), f"Missing terminal stop in {tag}")
        aa1, aa2 = aa1_full[:-1], aa2_full[:-1]
        require(aa1 == rec["aa1"] and aa2 == rec["aa2"], f"Fish pair translation mismatch in {tag}")
        obs_aa = sum(a != b for a, b in zip(aa1, aa2))
        obs_cod = sum(1 for i in range(0, 126, 3) if s1[i:i + 3] != s2[i:i + 3])
        require(obs_aa == int(rec["aa_diffs"]) and obs_cod == int(rec["codon_diffs"]), f"Fish pair diff mismatch in {tag}")
        return obs_aa

    bset_master = {r["species"]: r for r in master if r["blinded_synteny_class"] == "Ohnolog_B_syntenic"}
    def markers_of(r):
        return [m.split(":")[0] for m in r["blinded_synteny_markers"].split(";") if ":" in m]

    pairs = json.loads((res / "evo_rna_pillar_b_cod_eel_pairs.json").read_text(encoding="utf-8"))
    gad_obs = gad8_obs = gad_nfree_obs = 0
    gad_end = gad8_end = gad_nfree_end = 0.0
    gad8_n = gad_nfree_n = 0
    for r in pairs["Gadiformes"]:
        obs = check_fish_pair(r, f"Gad:{r['sp1']}-{r['sp2']}")
        e = 0.5 * (endpoint_expected_aa(fish_by_sp[r["sp1"]], r["p_flank"]) + endpoint_expected_aa(fish_by_sp[r["sp2"]], r["p_flank"]))
        require(e <= 41.0 and abs(e - r["bounded_endpoint_exp_aa_flank"]) < 1e-3, f"Gad bounded endpoint mismatch: {r['sp1']}")
        gad_obs += obs
        gad_end += e
        if r["sp1"] in tga_species and r["sp2"] in tga_species:
            gad8_n += 1; gad8_obs += obs; gad8_end += e
        if int(bset_master[r["sp1"]]["dn400k_N_bp"]) == 0 and int(bset_master[r["sp2"]]["dn400k_N_bp"]) == 0:
            gad_nfree_n += 1; gad_nfree_obs += obs; gad_nfree_end += e

    elo_obs_all = elo6_obs = elo2m_obs = elo_nfree_obs = 0
    elo6_end = elo2m_end = elo_nfree_end = 0.0
    elo2m_n = elo_nfree_n = 0
    for r in pairs["Elopomorpha"]:
        obs = check_fish_pair(r, f"Elo:{r['sp1']}-{r['sp2']}")
        elo_obs_all += obs
        if r["p_flank"] is not None:
            e = 0.5 * (endpoint_expected_aa(fish_by_sp[r["sp1"]], r["p_flank"]) + endpoint_expected_aa(fish_by_sp[r["sp2"]], r["p_flank"]))
            require(e <= 41.0 and abs(e - r["bounded_endpoint_exp_aa_flank"]) < 1e-3, f"Elo bounded endpoint mismatch: {r['sp1']}")
            elo6_obs += obs; elo6_end += e
            if len(markers_of(bset_master[r["sp1"]])) >= 2 and len(markers_of(bset_master[r["sp2"]])) >= 2:
                elo2m_n += 1; elo2m_obs += obs; elo2m_end += e
            if int(bset_master[r["sp1"]]["dn400k_N_bp"]) == 0 and int(bset_master[r["sp2"]]["dn400k_N_bp"]) == 0:
                elo_nfree_n += 1; elo_nfree_obs += obs; elo_nfree_end += e

    require(len(pairs["Gadiformes"]) == 9 and gad_obs == 1 and abs(gad_end - 59.9486) < 0.01, f"Gadiformes 9-pair mismatch: {gad_obs}/{gad_end}")
    require(gad8_n == 8 and gad8_obs == 1 and abs(gad8_end - 57.0130) < 0.01, f"Gadiformes 8-TGA mismatch: {gad8_n}/{gad8_obs}/{gad8_end}")
    require(gad_nfree_n == 2 and gad_nfree_obs == 0 and abs(gad_nfree_end - 19.4361) < 0.01, f"Gadiformes N-free mismatch: {gad_nfree_n}/{gad_nfree_obs}/{gad_nfree_end}")
    require(len(pairs["Elopomorpha"]) == 7 and elo_obs_all == 3 and elo6_obs == 2 and abs(elo6_end - 22.9063) < 0.01, f"Elopomorpha 6-pair mismatch: {elo_obs_all}/{elo6_obs}/{elo6_end}")
    require(elo2m_n == 2 and elo2m_obs == 0 and abs(elo2m_end - 8.1712) < 0.01, f"Elopomorpha 2-marker mismatch: {elo2m_n}/{elo2m_obs}/{elo2m_end}")
    require(elo_nfree_n == 3 and elo_nfree_obs == 0 and abs(elo_nfree_end - 14.3472) < 0.01, f"Elopomorpha N-free mismatch: {elo_nfree_n}/{elo_nfree_obs}/{elo_nfree_end}")

    # Verify sensitivity JSON, marker panel counts, and B-vs-A 126-nt clade margin sanity check
    sens = json.loads((res / "evo_rna_pillar_b_bounded_neutral_sensitivity.json").read_text(encoding="utf-8"))
    sc = sens["bounded_neutral_sensitivity_contrasts"]
    require(
        sc["gadiformes_8_both_scored_tga_stop"]["n_pairs"] == 8
        and sc["gadiformes_8_both_scored_tga_stop"]["observed_aa_diffs"] == 1
        and abs(sc["gadiformes_8_both_scored_tga_stop"]["bounded_endpoint_exp_aa_flank"] - gad8_end) < 0.01
        and sc["gadiformes_2_n_free_400kb"]["n_pairs"] == 2
        and abs(sc["gadiformes_2_n_free_400kb"]["bounded_endpoint_exp_aa_flank"] - gad_nfree_end) < 0.01
        and sc["elopomorpha_2_multi_marker_b"]["n_pairs"] == 2
        and abs(sc["elopomorpha_2_multi_marker_b"]["bounded_endpoint_exp_aa_flank"] - elo2m_end) < 0.01
        and sc["elopomorpha_3_n_free_400kb"]["n_pairs"] == 3
        and abs(sc["elopomorpha_3_n_free_400kb"]["bounded_endpoint_exp_aa_flank"] - elo_nfree_end) < 0.01,
        "evo_rna_pillar_b_bounded_neutral_sensitivity.json contrast mismatch",
    )
    elo_b_rows = [r for r in master if r["clade"] == "Elopomorpha" and r["blinded_synteny_class"] == "Ohnolog_B_syntenic"]
    elo_sh3_only = sum(markers_of(r) == ["SH3RF3"] for r in elo_b_rows)
    elo_two_mk = sum(markers_of(r) == ["NLGN4XB", "SH3RF3"] for r in elo_b_rows)
    distinct_mk = sorted({m for r in master for m in markers_of(r)})
    require(
        len(elo_b_rows) == 15 and elo_sh3_only == 11 and elo_two_mk == 4 and len(distinct_mk) == 14
        and sens["synteny_marker_panel_audit"]["elopomorpha_b_sh3rf3_alone_count"] == 11
        and sens["synteny_marker_panel_audit"]["distinct_markers_recorded_count"] == 14,
        "Elopomorpha marker audit mismatch",
    )
    for cl, req_min in (("Gadiformes", 3), ("Elopomorpha", 4)):
        aset = {r["species"]: r["dna_129"][:126] for r in master if r["clade"] == cl and r["blinded_synteny_class"] == "Ohnolog_A_syntenic" and r["intact_42aa_orf"] == "True"}
        bs = {r["species"]: r["dna_129"][:126] for r in master if r["clade"] == cl and r["blinded_synteny_class"] == "Ohnolog_B_syntenic" and r["intact_42aa_orf"] == "True"}
        margins = [
            min(sum(a != b for a, b in zip(x, y)) for y in aset.values())
            - min(sum(a != b for a, b in zip(x, y)) for k, y in bs.items() if k != s)
            for s, x in bs.items()
        ]
        require(min(margins) == req_min and sens["b_vs_a_126nt_clade_margin_sanity_check"]["clades"][cl]["min_margin_nt"] == req_min, f"B-vs-A clade margin mismatch for {cl}: {min(margins)}")

    deep_bench = json.loads((res / "evo_rna_pillar_b_deep_postloss_benchmarks.json").read_text(encoding="utf-8"))["deep_postloss_benchmarks"]
    require(len(deep_bench) == 4, f"Expected 4 deep post-loss benchmarks, got {len(deep_bench)}")
    for b in deep_bench:
        check_fish_pair(b, f"Deep:{b['label']}")
        e = 0.5 * (endpoint_expected_aa(fish_by_sp[b["sp1"]], b["pS"]) + endpoint_expected_aa(fish_by_sp[b["sp2"]], b["pS"]))
        require(e <= 41.0 and abs(e - b["bounded_endpoint_exp_aa_pS"]) < 1e-3, f"Deep bounded endpoint mismatch: {b['label']}")

    # Direct recomputation of all 3 compact fish block controls (5*C >= 2*L, L=324)
    ctrl_json = json.loads((res / "evo_rna_pillar_b_audit25_fish_controls.json").read_text(encoding="utf-8"))
    expected_ctrls = [
        ("Zeus_faber_OhnologB_intact_ancestral", "evo_rna_pillar_b_ctrl_zeus_faber_ohnB.fa", "evo_rna_pillar_b_ctrl_zeus_faber_ohnB_blocks.tsv", 191, True),
        ("Gadus_morhua_OhnologA_intact_sister_copy", "evo_rna_pillar_b_ctrl_gadus_morhua_ohnA.fa", "evo_rna_pillar_b_ctrl_gadus_morhua_ohnA_blocks.tsv", 195, True),
        ("Gadus_morhua_OhnologB_post_loss_ex3_tga_scar", "evo_rna_pillar_b_scar_gadus_morhua_ohnB.fa", "evo_rna_pillar_b_scar_gadus_morhua_ohnB_blocks.tsv", 26, False),
    ]
    for label, fa_name, blk_name, exp_paired, exp_pass in expected_ctrls:
        win_dna = next(iter(read_fasta(inp / fa_name).values()))
        with (inp / blk_name).open(encoding="utf-8") as fh:
            brows = list(csv.DictReader(fh, delimiter="\t"))
        paired = ident = prev_q1 = prev_g1 = 0
        for br in brows:
            q0, q1, g0, g1 = int(br["q0"]), int(br["q1"]), int(br["g0"]), int(br["g1"])
            require(0 <= prev_q1 <= q0 < q1 <= len(zf_prot), f"Invalid query block coords in {label}")
            require(prev_g1 <= g0 < g1 <= len(win_dna) and (g1 - g0) == 3 * (q1 - q0), f"Invalid genome block coords in {label}")
            subj_aa = translate(win_dna[g0:g1])
            require(subj_aa == br["subject_aa"] and "*" not in subj_aa, f"Block translation mismatch or internal stop in {label}")
            paired += (q1 - q0)
            ident += sum(a == b for a, b in zip(zf_prot[q0:q1], subj_aa))
            prev_q1, prev_g1 = q1, g1
        passes_40 = (5 * paired >= 2 * len(zf_prot))
        require(paired == exp_paired and passes_40 == exp_pass, f"fish block control mismatch in {label}: paired={paired}, pass={passes_40}")
        cj = ctrl_json[label]["result"]
        require(cj["paired_residues"] == paired and cj["identities"] == ident and cj["paired_at_least_40_percent"] == passes_40, f"Control JSON mismatch in {label}")

    # Pillar C: PB.27739.1 sequence, 28 ATG-ORFs, GMST partial ORF, exact GC counts, nt 455 His36Leu confound, recount3 & H9 mates
    pb_seq = next(iter(read_fasta(inp / "evo_rna_pillar_c_leung2021_pb27739_1.fa").values()))
    require(len(pb_seq) == 2033, f"PB.27739.1 length mismatch: {len(pb_seq)}")
    require(translate(pb_seq[454:583]) == target_aa, "PB.27739.1 42-aa ORF mismatch")
    require(pb_seq[348:351] == "ATG" and len(translate(pb_seq[348:570])) == 74 and translate(pb_seq[348:570]).endswith("*"), "PB.27739.1 -106 ovORF mismatch")

    gc_up = sum(c in "GC" for c in pb_seq[348:454])
    gc_126 = sum(c in "GC" for c in pb_seq[454:580])
    gc_129 = sum(c in "GC" for c in pb_seq[454:583])
    require((gc_up, gc_126, gc_129) == (97, 73, 74), f"PB.27739.1 GC count mismatch: {gc_up}/{gc_126}/{gc_129}")
    require(
        pb_seq[454:457] == "ATG" and pb_seq[453:456] == "CAT"
        and CODON_TABLE["CAT"] == "H" and CODON_TABLE["CTT"] == "L",
        "PB.27739.1 nt 455 His36Leu confound check failed",
    )

    atg_starts = [i for i in range(len(pb_seq) - 2) if pb_seq[i:i + 3] == "ATG"]
    complete_orfs = []
    for i in atg_starts:
        for j in range(i + 3, len(pb_seq) - 2, 3):
            if pb_seq[j:j + 3] in ("TAA", "TAG", "TGA"):
                complete_orfs.append(((j - i) // 3, i + 1, j + 3))
                break
    complete_orfs.sort(key=lambda x: (-x[0], x[1]))
    require(len(atg_starts) == 30 and len(complete_orfs) == 28, f"PB.27739.1 ATG-ORF enumeration mismatch: {len(atg_starts)}/{len(complete_orfs)}")
    require(complete_orfs[0] == (110, 979, 1311), f"PB.27739.1 rank #1 mismatch: {complete_orfs[0]}")
    require(complete_orfs[4] == (73, 349, 570), f"PB.27739.1 rank #5 mismatch: {complete_orfs[4]}")
    require(complete_orfs[9] == (42, 455, 583), f"PB.27739.1 rank #10 mismatch: {complete_orfs[9]}")

    gmst_dna = pb_seq[2:479]
    gmst_aa = translate(gmst_dna)
    require(
        len(gmst_dna) == 477 and gmst_dna[:3] == "ACG" and len(gmst_aa) == 159
        and gmst_aa.endswith("*") and "*" not in gmst_aa[:-1],
        "PB.27739.1 GMST start-less frame-2 158-aa ORF mismatch",
    )

    junc = json.loads((res / "evo_rna_pillar_c_recount3_junctions.json").read_text(encoding="utf-8"))
    require(junc["gtexv2_brain"]["to_linc03112_last_exon_reads"] == 16786 and junc["gtexv2_brain"]["exact_donor_total_reads"] == 16894, "GTEx brain junction mismatch")
    require(junc["target_als"]["to_linc03112_last_exon_reads"] == 8882 and junc["target_als"]["exact_donor_total_reads"] == 8924, "Target ALS junction mismatch")
    require(junc["gtexv2_brain"]["direct_to_dhrsx_reads"] == 0 and junc["target_als"]["direct_to_dhrsx_reads"] == 0, "Direct DHRSX junction mismatch")
    require(junc["srav3h_pan_sra_exact_donor_long_range_check"]["exact_donor_to_dhrsx_coding_exon_reads"] == 0, "srav3h DHRSX coding junction mismatch")

    with (res / "evo_rna_pillar_c_h9_rnaseq_runs.tsv").open(encoding="utf-8") as fh:
        h9 = list(csv.DictReader(fh, delimiter="\t"))
    require(len(h9) == 8 and all(float(r["mean_read_len_per_mate_bp"]) < 182.0 for r in h9), "H9 mate-length check failed")

    return {
        "pillar_a_zf1_syn": zf1_diffs,
        "pillar_b_species": len(species),
        "pillar_b_linked_34_split": {"intact_A": 29, "disrupted_A": 1, "linked_A_no_orf": 3, "pre3R": 1},
        "pillar_b_blinded_b_disrupted": len(b_disrupted),
        "pillar_b_assembled_dhrsx_species": n_present,
        "pillar_b_tga_scars_res38_verified": fa_tga,
        "pillar_b_gad8_tga_obs_vs_bounded": [gad8_obs, round(gad8_end, 4)],
        "pillar_b_gad9_obs_vs_bounded": [gad_obs, round(gad_end, 4)],
        "pillar_b_elo6_obs_vs_bounded": [elo6_obs, round(elo6_end, 4)],
        "pillar_b_fish_controls_verified": 3,
        "pillar_c_pb27739_gc_up_orf126_orf129": [gc_up, gc_126, gc_129],
        "pillar_c_pb27739_his36leu_confound": True,
        "pillar_c_gtex_brain_canon": 16786,
        "pillar_c_tals_canon": 8882,
    }


def verify_pillar_d(root: pathlib.Path) -> dict:
    inp = root / "inputs"
    res = root / "results"

    rat_fa = read_fasta(inp / "ribo_rat_dhrsxl1_window.fa")
    hdr, wseq = next(iter(rat_fa.items()))
    orf_s = int(hdr.split("orf_start0_")[-1])
    rat_aa = translate(wseq[orf_s:orf_s + 129])
    require(rat_aa == "MQPLVSPVTKALLVALFVFAILLILYVILWYICRDADCDHGL*", f"Rat 42-aa ORF mismatch: {rat_aa}")

    rat_sum = json.loads((res / "ribo_pillar_d_rat_15runs_attrition_and_cohorts.json").read_text(encoding="utf-8"))

    def umi_frames(rows):
        seen = set()
        fr = [0, 0, 0]
        for r in rows:
            mk = (r["run"], r["umi5"], r["umi3"], int(r["rel5"]), int(r["ilen"]))
            if mk not in seen:
                seen.add(mk)
                fr[int(r["frame"])] += 1
        return fr

    def check_rat_cohort(filename: str):
        with (inp / filename).open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        fr_raw = [0, 0, 0]
        fr_umi = [0, 0, 0]
        seen_umi = set()
        c1_raw = c1_umi = c7_19_raw = c20_26_raw = 0
        c35_t102_raw = c35_t102_umi = pos103_raw = 0
        c35_whole_raw = [0, 0, 0]
        c35_whole_umi = [0, 0, 0]
        c35_36_umi = [0, 0, 0]
        t_hist = Counter()
        overlaps_20_26 = 0
        for r in rows:
            rel5 = int(r["rel5"])
            ilen = int(r["ilen"])
            off = int(r["offset_p"])
            pr = int(r["psite_rel"])
            cod1 = int(r["codon1"])
            fr = int(r["frame"])
            ins = r["insert"]
            require(len(ins) == ilen and 25 <= ilen <= 33, f"Bad insert length in {filename}: {r['spot']}")
            require(wseq[orf_s + rel5 : orf_s + rel5 + ilen] == ins, f"Insert mismatch in {filename}: {r['spot']}")
            require(pr == rel5 + off and 0 <= pr < 126, f"Bad P-site arithmetic in {filename}: {r['spot']}")
            require(cod1 == pr // 3 + 1 and fr == pr % 3, f"Bad codon/frame arithmetic in {filename}: {r['spot']}")
            t_hist[pr] += 1
            fr_raw[fr] += 1
            if cod1 == 1: c1_raw += 1
            if 7 <= cod1 <= 19: c7_19_raw += 1
            if 20 <= cod1 <= 26: c20_26_raw += 1
            if rel5 < 78 and rel5 + ilen > 57: overlaps_20_26 += 1
            if pr == 102: c35_t102_raw += 1
            if pr == 103: pos103_raw += 1
            if pr not in (102, 103, 104):
                c35_whole_raw[fr] += 1
            mk = (r["run"], r["umi5"], r["umi3"], rel5, ilen)
            if mk not in seen_umi:
                seen_umi.add(mk)
                fr_umi[fr] += 1
                if cod1 == 1: c1_umi += 1
                if pr == 102: c35_t102_umi += 1
                if pr not in (102, 103, 104):
                    c35_whole_umi[fr] += 1
                if pr not in range(102, 108):
                    c35_36_umi[fr] += 1
        hi_rows = [r for r in rows if int(r["ilen"]) in rat_sum["per_run"][r["run"]]["hiper_lens"]]
        return {
            "rows": rows, "n_raw": len(rows), "fr_raw": fr_raw, "n_umi": sum(fr_umi), "fr_umi": fr_umi,
            "c1_raw": c1_raw, "c1_umi": c1_umi, "c7_19_raw": c7_19_raw, "c20_26_raw": c20_26_raw,
            "c20_26_overlaps": overlaps_20_26, "t102_103_104": [t_hist[102], t_hist[103], t_hist[104]],
            "t105_106_107": [t_hist[105], t_hist[106], t_hist[107]],
            "c35_t102_raw": c35_t102_raw, "c35_t102_umi": c35_t102_umi,
            "c35_whole_raw": c35_whole_raw, "c35_whole_umi": c35_whole_umi,
            "c35_36_umi": c35_36_umi, "pos103_raw": pos103_raw,
            "hi_no102_umi": umi_frames([r for r in hi_rows if int(r["psite_rel"]) != 102]),
            "hi_noc35_umi": umi_frames([r for r in hi_rows if int(r["psite_rel"]) not in (102, 103, 104)]),
            "hi_noc35_36_umi": umi_frames([r for r in hi_rows if int(r["psite_rel"]) not in range(102, 108)]),
        }

    bb = check_rat_cohort("ribo_rat_batch_b_orf_hits.tsv")
    ba = check_rat_cohort("ribo_rat_batch_a_orf_hits.tsv")
    so = check_rat_cohort("ribo_rat_adult_somata_orf_hits.tsv")
    bv = check_rat_cohort("ribo_rat_biever_neuropil_orf_hits.tsv")
    bs = check_rat_cohort("ribo_rat_biever_somata_polysome_orf_hits.tsv")

    four_n = bb["n_raw"] + ba["n_raw"] + so["n_raw"] + bv["n_raw"]
    five_n = four_n + bs["n_raw"]
    require(four_n == 916 and bs["n_raw"] == 154 and five_n == 1070, f"Rat 4/5-cohort totals mismatch: {four_n}/{bs['n_raw']}/{five_n}")
    require(bb["fr_raw"] == [254, 20, 14] and bb["fr_umi"] == [136, 9, 10], f"Rat Batch B mismatch: {bb['fr_raw']}/{bb['fr_umi']}")
    require(bb["c35_t102_raw"] == 95 and bb["c35_t102_umi"] == 42 and bb["pos103_raw"] == 4, "Rat Batch B codon-35 counts mismatch")
    require(bb["c35_whole_raw"] == [159, 16, 14] and bb["c35_whole_umi"] == [94, 8, 10], f"Rat Batch B whole-c35 mismatch: {bb['c35_whole_raw']}/{bb['c35_whole_umi']}")
    require(bb["hi_no102_umi"] == [89, 5, 1] and bb["hi_noc35_umi"] == [89, 4, 1], "Rat Batch B hi-per UMI mask mismatch")

    # All 5 cohorts whole-c35 (t=102/103/104) & whole c35+36 checks
    c35_map = {
        "Batch_B": (bb, [95, 4, 0], [159, 16, 14], [94, 8, 10], [82, 6, 10]),
        "Batch_A": (ba, [7, 6, 10], [163, 81, 29], [95, 49, 17], [78, 48, 16]),
        "Adult_Somata": (so, [4, 9, 1], [76, 28, 18], [53, 15, 12], [40, 11, 12]),
        "Biever_Neuropil": (bv, [4, 10, 1], [149, 22, 10], [55, 12, 7], [34, 10, 7]),
        "Biever_Somata_Polysome": (bs, [21, 34, 14], [54, 31, 0], [16, 9, 0], [8, 4, 0]),
    }
    aud5 = rat_sum["all_five_cohorts_codon35_and_codon36_audit"]["cohorts"]
    for cname, (coh, exp_t, exp_r35, exp_u35, exp_u3536) in c35_map.items():
        require(
            coh["t102_103_104"] == exp_t
            and coh["c35_whole_raw"] == exp_r35
            and coh["c35_whole_umi"] == exp_u35
            and coh["c35_36_umi"] == exp_u3536
            and aud5[cname]["raw_t102_103_104"] == exp_t
            and aud5[cname]["raw_excl_whole_c35"]["frames"] == exp_r35
            and aud5[cname]["umi_excl_whole_c35"]["frames"] == exp_u35
            and aud5[cname]["umi_excl_whole_c35_and_c36"]["frames"] == exp_u3536,
            f"5-cohort codon-35/36 audit mismatch in {cname}",
        )
    require(bb["hi_noc35_36_umi"] == [77, 3, 1] and bv["t105_106_107"][0] == 48, "Batch B hi-per c35+36 or Neuropil t=105 mismatch")

    total_c20_26_ov = sum(c["c20_26_overlaps"] for c in (bb, ba, so, bv, bs))
    require(total_c20_26_ov == 131 and rat_sum["exported_hit_tables_reconciliation"]["five_cohort_codons_20_26_overlapping_inserts_raw"] == 131, f"Rat c20-26 overlaps mismatch: {total_c20_26_ov}")

    bb_c7_19_ins = {r["insert"] for r in bb["rows"] if 7 <= int(r["codon1"]) <= 19}
    bb_c7_19_plus103_ins = bb_c7_19_ins | {r["insert"] for r in bb["rows"] if int(r["psite_rel"]) == 103}
    require(len(bb_c7_19_ins) == 8 and len(bb_c7_19_plus103_ins) == 9, "Batch B distinct insert count mismatch (8 for c7-19, 9 with t=103)")

    require(ba["fr_raw"] == [170, 87, 39] and ba["c1_raw"] == 58 and ba["c1_umi"] == 32, "Rat Batch A mismatch")
    require(so["fr_raw"] == [80, 37, 19] and so["fr_umi"] == [57, 19, 13], "Rat Adult Somata mismatch")
    require(bv["fr_raw"] == [153, 32, 11] and bv["fr_umi"] == [59, 17, 8], "Rat Biever Neuropil mismatch")
    require(bs["fr_raw"] == [75, 65, 14] and bs["fr_umi"] == [18, 14, 1], "Rat Biever Somata Polysome mismatch")
    require(bb["c7_19_raw"] + ba["c7_19_raw"] + so["c7_19_raw"] + bv["c7_19_raw"] == 125, "Rat 4-cohort codons 7-19 mismatch")
    require(bb["c7_19_raw"] + ba["c7_19_raw"] + so["c7_19_raw"] + bv["c7_19_raw"] + bs["c7_19_raw"] == 129, "Rat 5-cohort codons 7-19 mismatch")
    require(bb["c20_26_raw"] + ba["c20_26_raw"] + so["c20_26_raw"] + bv["c20_26_raw"] + bs["c20_26_raw"] == 3, "Rat codons 20-26 P-site mismatch")

    require(round(100 * 189 / 217) == 87 and round(100 * 103 / 131) == 79 and 189 - 86 == 103 and 217 - 86 == 131, "Rat published checksum failed")

    # Verify Mouse per-study breakdown + exported Mouse L=29 control calibration counts
    with (inp / "ribo_mouse_t2t_orf_hits.tsv").open(encoding="utf-8") as fh:
        mrows = list(csv.DictReader(fh, delimiter="\t"))
    mouse_frames = [0, 0, 0]
    by_st = {"ERP111066": [], "SRP429843": []}
    for r in mrows:
        pr = int(r["psite_rel"])
        require(pr == int(r["rel5"]) + int(r["offset_p"]) and 0 <= pr < 126, f"Bad mouse P-site: {r['spot']}")
        require(int(r["codon1"]) == pr // 3 + 1 and int(r["frame"]) == pr % 3, f"Bad mouse frame: {r['spot']}")
        mouse_frames[pr % 3] += 1
        by_st[r["study"]].append(r)
    require(len(mrows) == 242 and mouse_frames == [161, 67, 14], f"Mouse T2T ORF frame mismatch: {len(mrows)} {mouse_frames}")
    erp_fr = [sum(int(r["frame"]) == f for r in by_st["ERP111066"]) for f in range(3)]
    srp_fr = [sum(int(r["frame"]) == f for r in by_st["SRP429843"]) for f in range(3)]
    require(
        erp_fr == [150, 59, 11]
        and len({int(r["codon1"]) for r in by_st["ERP111066"]}) == 25
        and len({int(r["codon1"]) for r in by_st["ERP111066"] if int(r["frame"]) == 0}) == 23
        and sum(int(r["psite_rel"]) == 0 for r in by_st["ERP111066"]) == 5
        and sum(int(r["psite_rel"]) == 123 for r in by_st["ERP111066"]) == 8,
        "Mouse ERP111066 per-study check failed",
    )
    require(
        srp_fr == [11, 8, 3]
        and len({int(r["codon1"]) for r in by_st["SRP429843"] if int(r["frame"]) == 0}) == 5
        and sum(int(r["psite_rel"]) == 123 for r in by_st["SRP429843"]) == 0,
        "Mouse SRP429843 per-study check failed",
    )

    ms_json = json.loads((res / "ribo_pillar_d_mouse_replication.json").read_text(encoding="utf-8"))
    erp_l29_ctrl = [
        sum(ms_json["per_run"][acc]["calibration_L25_34"]["29"]["psite_frame_counts"][f] for acc in ("ERR2812382", "ERR2812383"))
        for f in range(3)
    ]
    require(
        erp_l29_ctrl == [1125971, 32578, 27504]
        and ms_json["pooled_erp111066_L29_control_calibration"]["psite_frame_counts"] == erp_l29_ctrl
        and sum(erp_l29_ctrl) == ms_json["pooled_erp111066_L29_control_calibration"]["n_cds"] == 1186053,
        "Mouse ERP111066 L=29 control calibration counts mismatch",
    )

    return {
        "rat_five_cohort_total_hits": five_n,
        "rat_raw_t102_103_104": {k: v[0]["t102_103_104"] for k, v in c35_map.items()},
        "rat_inserts_overlapping_c20_26": total_c20_26_ov,
        "rat_batch_b_whole_c35_excl_umi": bb["c35_whole_umi"],
        "rat_batch_b_hiper_whole_c35_excl_umi": bb["hi_noc35_umi"],
        "rat_batch_b_c35_36_excl_umi_and_hiper": [bb["c35_36_umi"], bb["hi_noc35_36_umi"]],
        "mouse_erp111066_frames": erp_fr,
        "mouse_srp429843_frames": srp_fr,
        "mouse_erp111066_l29_ctrl_counts": erp_l29_ctrl,
    }


def verify_exported_positions(root: pathlib.Path, exported: dict) -> int:
    """Deterministically rebuild all 31 sparse positional arrays and all 3 control kernels from frozen files."""
    def load_hits(name: str):
        with (root / "inputs" / f"ribo_{name}_hits.tsv").open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        require(len({v["spot"] for v in rows}) == len(rows), f"Duplicate spot in {name}")
        for v in rows:
            for key in ("rel5", "offset_p", "ilen"):
                v[key] = int(v[key])
            obs_t = int(v["t"] if "t" in v else v["psite_rel"])
            v["t"] = v["rel5"] + v["offset_p"]
            require(v["t"] == obs_t and v["t"] % 3 == int(v["frame"]), f"Invalid position/frame in {v['spot']}")
        return rows

    def dedup(rows, keys):
        return list({tuple(v[k] for k in keys): v for v in rows}.values())

    def frames(rows):
        c = Counter(v["t"] % 3 for v in rows)
        return [c[0], c[1], c[2]]

    def load_res(stem: str):
        return json.loads((root / "results" / f"{stem}.json").read_text(encoding="utf-8"))

    entries = exported["runs"]
    tab = {r["run_label"]: r for r in entries}
    require(len(entries) == len(tab) == 31, f"Expected 31 unique run labels, got {len(entries)}/{len(tab)}")
    suites = load_res("lixiviant_pillar_def_workflow_summaries")["runs"]
    ss = {r["run_label"]: r["outcome"] for r in suites}
    rat = ss["rat_batch_b_L28_known_raw_poisson95_suite"]
    mouse = ss["mouse_brain_L29_known_raw_poisson95"]
    mac = ss["macaque_brain_L29_known_raw_poisson95_dual_frame_and_sensitivity"]

    checked = {}
    vectors = set()

    def compare(name, allrows, length, a, b, omit, source, species, interval, sens=False, expected_runs=None):
        require(name in tab, f"Missing run_label {name} in ribo_microprotein_input_arrays.json")
        r = tab[name]
        lo, hi = 3 * (a - 1), 3 * b
        w = [v for v in allrows if v["ilen"] == length and lo <= v["t"] < hi and v["t"] not in omit]
        positions = sorted(Counter(v["t"] for v in w).items())
        require(all(v["offset_p"] == 12 for v in w), f"Unexpected offset_p in {name}")
        fields = {
            "total_kept": len(w),
            "frame_counts": frames(w),
            "read_length": length,
            "target_source": source,
            "species": species,
            "window": f"codons {a}-{b} [{lo},{hi})",
            "psite_rel_counts": [list(x) for x in positions],
            "outward_4dp_bounds": interval,
            "suite": ("sensitivity" if sens else "baseline") + "_known_raw",
        }
        if sens:
            fields["excluded_psite_rel"] = sorted(omit)
            fields["runs_included"] = expected_runs
        for k, v in fields.items():
            require(v == r.get(k), f"{name}.{k} expected {v}, received {r.get(k)}")
        require(0 <= interval[0] <= interval[1] <= 1, f"Invalid interval bounds in {name}")
        require(name not in checked, f"Duplicate verification of {name}")
        vectors.add((species, lo, hi, length, tuple(positions)))
        checked[name] = True

    raw_rat = load_hits("rat_batch_b_orf")
    umi_rat = dedup(raw_rat, ["run", "umi5", "umi3", "rel5", "ilen"])
    for a, b in ((30, 37), (27, 41)):
        for suffix, rows, omit, field, sens in (
            ("raw", raw_rat, [], "raw", False),
            ("umi", umi_rat, [], "umi", False),
            ("umi_no_c35", umi_rat, [102], "umi_excl_psite102", False),
            ("umi_no_c35_whole", umi_rat, [102, 103, 104], "umi_excl_whole_c35_102_104", True),
            ("raw_no_c35_whole", raw_rat, [102, 103, 104], "raw_excl_whole_c35_102_104", True),
            ("umi_no_c35_whole_no_p99", umi_rat, [99, 102, 103, 104], "umi_excl_whole_c35_and_pos99", True),
        ):
            compare(
                f"rat_bb_L28_c{a}_{b}_{suffix}", rows, 28, a, b, omit,
                "Rat_Dhrsxl1_42aa", "Rattus_norvegicus", rat[f"codons_{a}_{b}_{field}"], sens,
            )

    mouse_brain = [r for r in load_hits("mouse_t2t_orf") if r["study"] == "ERP111066"]
    compare(
        "mouse_brain_L29_c27_42_known_raw", mouse_brain, 29, 27, 42, [],
        "Mouse_42aa", "Mus_musculus", mouse["mouse_42aa_frame0_share_bounds"],
    )

    animals = ["ERR2812364", "ERR2812365", "ERR2812366"]
    mac_rows = load_hits("macaque_brain_erp111066")
    require(sorted({r["run"] for r in mac_rows}) == animals, "Unexpected macaque run IDs")
    for target, prefix in (("42aa", "target_"), ("ov129aa", "rival_")):
        def mcase(label, start, select, omit, obj, base=False):
            name = (f"macaque_L29_c26_38_{prefix}" if base else f"mac_L29_c{start}_38_{label}_") + target
            bounds = obj[f"{target}_bounds"] if f"{target}_bounds" in obj else obj[target]
            compare(
                name, [r for r in mac_rows if r["run"] in select], 29, start, 38, omit,
                f"Macaque_{target}", "Macaca_mulatta", bounds, not base, select,
            )
        mcase("", 26, animals, [], mac["pooled_c26_38_all_3_animals"], True)
        for site in (78, 113):
            mcase(f"drop{site}", 26, animals, [site], mac[f"pooled_c26_38_excl_pos{site}"])
        for k in animals:
            mcase("loao_no" + k[-2:], 26, [v for v in animals if v != k], [], mac["leave_one_animal_out_c26_38"]["excl_" + k])
            mcase("animal" + k[-2:], 27, [k], [], mac["single_animal_c27_38"][k])

    require(set(checked.keys()) == set(tab.keys()), "Incomplete coverage of ribo_microprotein_input_arrays.json")
    require(len(vectors) == 22, f"Expected 22 distinct positional vectors across 31 runs, got {len(vectors)}")

    # Verify ALL 3 control kernels (rat L=28, mouse L=29, macaque L=29) directly from exported control counts
    rt = load_res("ribo_pillar_d_rat_15runs_attrition_and_cohorts")
    ms = load_res("ribo_pillar_d_mouse_replication")
    maca = load_res("ribo_pillar_e_human_h9_and_macaque")["macaque_brain_erp111066"]
    for key, L, cal_list in (
        ("rat_batch_b_L28", 28, [rt["separate_22gene_calibrations_L25_33"][k]["28"] for k in sorted({v["run"] for v in raw_rat})]),
        ("mouse_brain_L29", 29, [ms["per_run"][k]["calibration_L25_34"]["29"] for k in ("ERR2812382", "ERR2812383")]),
        ("macaque_brain_L29", 29, [v["calibration_L27_35"]["29"] for v in maca["per_run"].values()]),
    ):
        obs = exported["kernels"][key]
        require([r[:2] for r in obs] == [[L, 12], [L, 11], [L, 10]] and sum(Q(r[2]) for r in obs) == 1, f"Bad kernel spec {key}")
        z = [sum(c["psite_frame_counts"][f] for c in cal_list) for f in range(3)]
        require(sum(z) == sum(c["n_cds"] for c in cal_list), f"Control depth mismatch for {key}")
        require([round(Q(x, sum(z)), 4) for x in z] == [Q(r[2]) for r in obs], f"Control calibration kernel mismatch for {key}")

    return len(checked)


def verify_pillar_e(root: pathlib.Path) -> dict:
    inp = root / "inputs"
    res = root / "results"
    Y = (Q(47), Q(25), Q(52))
    BG = (Q(1, 3), Q(1, 3), Q(1, 3))

    def rival(p):
        return (p[1], p[2], p[0])

    # 1. Exact linear-mixture single-kernel identity, sharp [0, 550/2263] interval, & all-empirical L34+L28
    allocs = {}
    targets = []
    with (inp / "ribo_human_71studies_mixture_weights.tsv").open(encoding="utf-8") as fh:
        wrows = list(csv.DictReader(fh, delimiter="\t"))
    require(len(wrows) == 4, f"Expected 4 sources in mixture weights, got {len(wrows)}")
    for r in wrows:
        src = r["source"]
        require(src not in allocs and r["is_target"] in ("0", "1"), f"Bad mixture source: {src}")
        z0, p1 = Q(r["zero_model"]), Q(r["positive_model"])
        require(z0 >= 0 and p1 >= 0, f"Negative mixture weight for {src}")
        allocs[src] = (z0, p1)
        if r["is_target"] == "1":
            targets.append(src)
    require(len(targets) == 1 and all(allocs[s][0] == 0 for s in targets), "zero_model must assign 0 to target")
    require(sum(v[0] for v in allocs.values()) == Q(124) and sum(v[1] for v in allocs.values()) == Q(124), "Mixture weights must sum to 124")

    with (inp / "ribo_human_71studies_mixture_matrix.tsv").open(encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        hdr = next(reader, [])
        require(hdr == ["bin", "observed"] + list(allocs.keys()), f"Bad mixture matrix header: {hdr}")
        mat_rows = list(reader)
    require(len(mat_rows) == 3, "Expected 3 frame bins in mixture matrix")
    fixed_cols = [tuple(Q(mat_rows[r][2 + c]) for r in range(3)) for c in range(4)]
    obs_vals = [int(Q(mat_rows[r][1])) for r in range(3)]
    require(obs_vals == [47, 25, 52] and all(sum(col) == Q(1) and min(col) >= 0 for col in fixed_cols), "Malformed fixed mixture matrix")

    fixed_verts = enumerate_vertices(fixed_cols, Y)
    require(
        len(fixed_verts) == 2
        and fixed_verts[0][0] == Q(0)
        and fixed_verts[1][0] / 124 == Q(550, 2263)
        and fixed_verts[0] == tuple(allocs[s][0] for s in allocs)
        and fixed_verts[1] == tuple(allocs[s][1] for s in allocs),
        f"Fixed-matrix sharp interval [0, 550/2263] mismatch: {fixed_verts}",
    )

    p_l28 = (Q(8481, 16570), Q(7212, 16570), Q(877, 16570))
    ratio_l28 = (p_l28[1] - p_l28[2]) / (p_l28[0] - p_l28[2])
    require(ratio_l28 == Q(6335, 7604) and ratio_l28 != Q(22, 27) and ratio_l28 > Q(22, 27), "H9 L=28 asymmetry ratio check failed")
    require(Q(52, 124) == Q(13, 31) and Q(1, 1 + Q(22, 27)) == Q(27, 49), "Single-kernel p0 range [13/31, 27/49] failed")

    pe = json.loads((res / "ribo_pillar_e_human_h9_and_macaque.json").read_text(encoding="utf-8"))
    h9_runs = pe["human_h9_srp328685"]["per_run"]
    l34_cal = h9_runs["SRR19165065"]["calibration_L25_36"]["34"]
    p_l34 = tuple(Q(v, l34_cal["n_cds"]) for v in l34_cal["psite_frame_counts"])
    require(l34_cal["psite_frame_counts"] == [33422, 10343, 3897], "SRR19165065 L=34 calibration mismatch")
    emp_verts = enumerate_vertices([p_l34, rival(p_l34), rival(p_l28), BG], Y)
    require(
        len(emp_verts) == 2
        and emp_verts[0][0] == Q(0)
        and emp_verts[1][0] / 124 == Q(5665915574, 22411710121),
        f"All-empirical L34+L28 interval mismatch: {emp_verts}",
    )

    # 2. ALL 4 LP profile sets (27, 36, 23, 28) with exact primal-dual equality AND outward-floor inequalities
    em = json.loads((res / "ribo_pillar_e_exact_mixture_identifiability.json").read_text(encoding="utf-8"))
    require(
        em["sharp_fixed_matrix_interval"]["feasible_target_share_upper_outward_4dp_pct"] == ceil_pct(Q(550, 2263), 4) == 24.3041
        and em["all_empirical_single_library_variant"]["feasible_target_share_upper_outward_4dp_pct"] == ceil_pct(Q(5665915574, 22411710121), 4) == 25.2811,
        "Sharp interval outward ceiling mismatch",
    )

    def verify_lp_set(lp_obj: dict, lengths, floor_frac: Q, exp_bg_exact: str, exp_l28_exact: str):
        kernels = {}
        for acc in ("SRR19165065", "SRR19165066", "SRR19165067"):
            cal = h9_runs[acc]["calibration_L25_36"]
            for L in lengths:
                d = cal[str(L)]
                p = tuple(Q(v, d["n_cds"]) for v in d["psite_frame_counts"])
                if p[0] >= floor_frac:
                    kernels[f"{acc}_L{L}"] = p
        labels = list(kernels.keys()) + ["uniform_bg"]
        cols = [rival(p) for p in kernels.values()] + [BG]
        require(len(kernels) == lp_obj["n_profiles"], "LP profile count mismatch")
        max_r = max((p[1] - p[2]) / (p[0] - p[2]) for p in kernels.values())
        require(all(p[0] > p[2] for p in kernels.values()) and max_r == Q(6335, 7604), "LP max ratio check failed")
        require(Q(23, 26) > max_r, "1-read transfer [48,25,51] exclusion check failed")

        for key, exp_exact in (("uniform_bg", exp_bg_exact), ("SRR19165065_L28", exp_l28_exact)):
            idx = labels.index(key)
            rec = lp_obj[f"min_{key}"]
            dual = [Q(z) for z in rec["dual_lower_bound_vector"]]
            cost = [Q(1 if j == idx else 0) for j in range(len(cols))]
            for j, col in enumerate(cols):
                require(sum(dual[r] * col[r] for r in range(3)) <= cost[j], f"Dual infeasible for {key} at {labels[j]}")
            dual_share = sum(dual[r] * Y[r] for r in range(3)) / 124
            require(str(dual_share) == exp_exact and rec["exact_share"] == exp_exact, f"Dual lower bound mismatch for {key}: {dual_share} vs {exp_exact}")
            # Verify strict outward flooring
            require(
                rec["outward_floor_2dp_pct"] == floor_pct(dual_share, 2)
                and rec["outward_floor_4dp_pct"] == floor_pct(dual_share, 4)
                and rec["outward_floor_4dp_pct"] <= 100.0 * float(dual_share),
                f"Outward lower-bound floor check failed for {key}",
            )
            alloc = rec["minimizing_allocation_shares"]
            x_vec = [Q(alloc.get(lbl, "0")) * 124 for lbl in labels]
            require(all(v >= 0 for v in x_vec), f"Negative primal allocation for {key}")
            for r in range(3):
                require(sum(x_vec[j] * cols[j][r] for j in range(len(cols))) == Y[r], f"Primal residual mismatch for {key}")
            require(x_vec[idx] / 124 == dual_share, f"Primal-dual gap nonzero for {key}")

    lp_root = em["zero_target_lp_lower_bounds"]
    verify_lp_set(lp_root["h9_dmso_27_profiles_L27_35"], range(27, 36), Q(0), "28480587/55921396", "2062965/4763894")
    verify_lp_set(lp_root["h9_dmso_36_profiles_L25_36"], range(25, 37), Q(0), "28480587/55921396", "2062965/4763894")
    verify_lp_set(lp_root["h9_dmso_23_profiles_L27_35_ge50pct"], range(27, 36), Q(1, 2), "371717933/715004336", "2062965/4763894")
    verify_lp_set(lp_root["h9_dmso_28_profiles_L25_36_ge50pct"], range(25, 37), Q(1, 2), "480952949/928655220", "2062965/4763894")

    # 2b. Exact finite-sample multinomial 7,875-table illustration (75% rotated SRR19165065 L33 + 25% uniform)
    l33 = h9_runs["SRR19165065"]["calibration_L25_36"]["33"]
    k33 = tuple(Q(v, l33["n_cds"]) for v in l33["psite_frame_counts"])
    p_ill = [Q(3, 4) * q + Q(1, 12) for q in rival(k33)]
    n_m = 124
    den_m = math.lcm(*(x.denominator for x in p_ill))
    a_m, b_m, c_m = [int(den_m * x) for x in p_ill]
    # Fast exact multinomial enumeration using incremental binomial/power factors
    a_pows = [1] * (n_m + 1)
    b_pows = [1] * (n_m + 1)
    c_pows = [1] * (n_m + 1)
    for k in range(1, n_m + 1):
        a_pows[k] = a_pows[k - 1] * a_m
        b_pows[k] = b_pows[k - 1] * b_m
        c_pows[k] = c_pows[k - 1] * c_m
    fact = [1] * (n_m + 1)
    for k in range(1, n_m + 1):
        fact[k] = fact[k - 1] * k
    fn = fact[n_m]
    masses = []
    w_47_25 = w_48_25 = 0
    for i in range(n_m + 1):
        fi = fn // fact[i]
        ai = a_pows[i]
        for j in range(n_m - i + 1):
            k = n_m - i - j
            w_ij = (fi // (fact[j] * fact[k])) * ai * b_pows[j] * c_pows[k]
            masses.append(w_ij)
            if i == 47 and j == 25:
                w_47_25 = w_ij
            elif i == 48 and j == 25:
                w_48_25 = w_ij
    den_pow = den_m ** n_m
    require(len(masses) == 7875 and sum(masses) == den_pow, "Multinomial 7,875-table normalization mismatch")
    p_tail_47 = sum(v for v in masses if v <= w_47_25) / den_pow
    p_tail_48 = sum(v for v in masses if v <= w_48_25) / den_pow
    fs_exp = em["finite_sample_multinomial_illustration"]
    require(
        round(p_tail_47, 5) == 0.22514 == fs_exp["exact_probability_ordered_tail_47_25_52_5dp"]
        and round(p_tail_48, 5) == 0.17276 == fs_exp["exact_probability_ordered_tail_48_25_51_5dp"]
        and fs_exp["expected_counts_n124_2dp"] == [43.06, 20.13, 60.81],
        f"Finite-sample multinomial illustration mismatch: {p_tail_47:.6f}/{p_tail_48:.6f}",
    )

    # 3. Independently replay Macaque brain ERP111066 hits (-pos113, F0 sites, 0 P-sites vs 74 overlapping inserts)
    with (inp / "ribo_macaque_brain_erp111066_hits.tsv").open(encoding="utf-8") as fh:
        mrows = list(csv.DictReader(fh, delimiter="\t"))
    mac_all = [0, 0, 0]
    mac_l29 = [0, 0, 0]
    mac_l29_no113 = [0, 0, 0]
    mac_c26_38 = [0, 0, 0]
    mac_c26_38_no113 = [0, 0, 0]
    mac_f0_sites = set()
    mac_up_psites = mac_up_overlaps = mac_l29_m132 = 0
    for r in mrows:
        rel5 = int(r["rel5"])
        L = int(r["ilen"])
        t = int(r["t"])
        require(t == rel5 + int(r["offset_p"]) and int(r["frame"]) == t % 3, f"Bad macaque coords: {r['spot']}")
        if 25 <= L <= 36:
            if -106 <= t < 0:
                mac_up_psites += 1
            if rel5 < 0 and rel5 + L > -106:
                mac_up_overlaps += 1
            if L == 29 and rel5 == -132:
                mac_l29_m132 += 1
            if 0 <= t < 126:
                mac_all[t % 3] += 1
                if L == 29:
                    mac_l29[t % 3] += 1
                    if t != 113:
                        mac_l29_no113[t % 3] += 1
                    if 75 <= t < 114:
                        mac_c26_38[t % 3] += 1
                        if t != 113:
                            mac_c26_38_no113[t % 3] += 1
                        if t % 3 == 0:
                            mac_f0_sites.add(t)
    require(mac_all == [48, 13, 96] and mac_l29 == [23, 9, 49] and mac_l29_no113 == [23, 9, 28], "Macaque L25-36/L29 mismatch")
    require(mac_c26_38 == [20, 7, 43] and mac_c26_38_no113 == [20, 7, 22] and sorted(mac_f0_sites) == [78, 84, 90, 99], "Macaque c26-38/-pos113 mismatch")
    require(mac_up_psites == 0 and mac_up_overlaps == 74 and mac_l29_m132 == 61, f"Macaque upstream overlaps mismatch: {mac_up_psites}/{mac_up_overlaps}/{mac_l29_m132}")

    # 4. Human H9 SRP328685: 157/157 PB.27739.1 match, L=25..36 calibration, all 4 offset rules,
    #    exact-fraction joint-rephasing invariance, defined control denominators & exact P-site initiation counts
    pb_seq = next(iter(read_fasta(inp / "evo_rna_pillar_c_leung2021_pb27739_1.fa").values()))
    with (inp / "ribo_human_h9_srp328685_hits.tsv").open(encoding="utf-8") as fh:
        hrows = list(csv.DictReader(fh, delimiter="\t"))
    require(len(hrows) == 157, f"Expected 157 H9 frozen hits, got {len(hrows)}")
    require(h9_runs["SRR19165065"]["calibration_L25_36"]["26"]["offset_p"] == 13, "Missing SRR19165065 L=26 calibration")

    dmso_keys = ("SRR19165065", "SRR19165066", "SRR19165067")
    dmso_ctrl_25_35 = [sum(h9_runs[k]["calibration_L25_36"][str(L)]["psite_frame_counts"][f] for k in dmso_keys for L in range(25, 36)) for f in range(3)]
    dmso_ctrl_25_36 = [sum(h9_runs[k]["calibration_L25_36"][str(L)]["psite_frame_counts"][f] for k in dmso_keys for L in range(25, 37)) for f in range(3)]
    require(dmso_ctrl_25_35 == [673133, 194870, 133065] and sum(dmso_ctrl_25_35) == 1001068, "DMSO pooled L25-35 control counts mismatch")
    require(dmso_ctrl_25_36 == [689181, 204089, 140098] and sum(dmso_ctrl_25_36) == 1033368, "DMSO pooled L25-36 control counts mismatch")

    dmso_stored = [0, 0, 0]
    dmso_strict = [0, 0, 0]
    dmso_fixed12 = [0, 0, 0]
    dmso_startpk_25_36 = [0, 0, 0]
    dmso_startpk_27_35 = [0, 0, 0]
    dmso_dedup = [0, 0, 0]
    dmso_by_rep = {"SRR19165065": [0, 0, 0], "SRR19165066": [0, 0, 0], "SRR19165067": [0, 0, 0]}
    dmso_le30 = [0, 0, 0]
    dmso_31_35 = [0, 0, 0]
    harr_stored = [0, 0, 0]
    harr_rel5_m118 = [0, 0, 0]
    dmso_rel5_m118 = [0, 0, 0]
    harr_t_m106 = [0, 0, 0]
    dmso_t_m106 = [0, 0, 0]
    harr_rel5_m12 = [0, 0, 0]
    dmso_rel5_m12 = [0, 0, 0]
    harr_t_0 = [0, 0, 0]
    dmso_t_0 = [0, 0, 0]
    seen_dmso = set()
    dmso_idx = {"SRR19165065": 0, "SRR19165066": 1, "SRR19165067": 2}
    harr_idx = {"SRR19165068": 0, "SRR19165069": 1, "SRR19165070": 2}
    dmso_l25_36_rows = []
    for r in hrows:
        rel5, L, off, t = int(r["rel5"]), int(r["ilen"]), int(r["offset_p"]), int(r["t"])
        bed_l, bed_r, p0 = int(r["grch38_bed_l"]), int(r["grch38_bed_r"]), int(r["grch38_p0"])
        ins = r["insert"]
        require(len(ins) == L and pb_seq[454 + rel5 : 454 + rel5 + L] == ins, f"H9 insert mismatch: {r['spot']}")
        require(bed_r - bed_l == L and bed_r == 2584154 - rel5, f"Bad GRCh38 BED interval: {r['spot']}")
        require(p0 == bed_r - 1 - off and t == 2584153 - p0 and int(r["frame"]) == t % 3, f"Bad GRCh38 P-site math: {r['spot']}")
        if 25 <= L <= 36:
            cal_l = h9_runs[r["run"]]["calibration_L25_36"][str(L)]
            require(off == int(cal_l["offset_p"]), f"H9 stored offset does not match L25..36 calibration: {r['spot']}")
            sp_off_25_36 = -int(cal_l["start_peak"]) if cal_l.get("start_peak") is not None else off
            sp_off_27_35 = sp_off_25_36 if 27 <= L <= 35 else off
            if r["group"] == "human_h9_dmso":
                dmso_l25_36_rows.append(r)
                ri = dmso_idx[r["run"]]
                if rel5 == -118: dmso_rel5_m118[ri] += 1
                if t == -106: dmso_t_m106[ri] += 1
                if rel5 == -12: dmso_rel5_m12[ri] += 1
                if t == 0: dmso_t_0[ri] += 1
                if 0 <= t < 126:
                    dmso_stored[t % 3] += 1
                    dmso_by_rep[r["run"]][t % 3] += 1
                    if L <= 30: dmso_le30[t % 3] += 1
                    elif L <= 35: dmso_31_35[t % 3] += 1
                    dk = (r["run"], rel5, L)
                    if dk not in seen_dmso:
                        seen_dmso.add(dk)
                        dmso_dedup[t % 3] += 1
                ts = rel5 + (13 if L >= 31 else 12)
                if 0 <= ts < 126: dmso_strict[ts % 3] += 1
                t12 = rel5 + 12
                if 0 <= t12 < 126: dmso_fixed12[t12 % 3] += 1
                tsp1 = rel5 + sp_off_25_36
                if 0 <= tsp1 < 126: dmso_startpk_25_36[tsp1 % 3] += 1
                tsp2 = rel5 + sp_off_27_35
                if 0 <= tsp2 < 126: dmso_startpk_27_35[tsp2 % 3] += 1
            elif r["group"] == "human_h9_harr":
                ri = harr_idx[r["run"]]
                if rel5 == -118: harr_rel5_m118[ri] += 1
                if t == -106: harr_t_m106[ri] += 1
                if rel5 == -12: harr_rel5_m12[ri] += 1
                if t == 0: harr_t_0[ri] += 1
                if 0 <= t < 126:
                    harr_stored[t % 3] += 1

    require(
        dmso_stored == [16, 4, 5] and dmso_strict == [16, 5, 4] and dmso_fixed12 == [5, 3, 17]
        and dmso_startpk_25_36 == [10, 5, 10] and dmso_startpk_27_35 == [10, 4, 11],
        f"H9 DMSO offset rules failed: {dmso_stored}/{dmso_strict}/{dmso_fixed12}/{dmso_startpk_25_36}/{dmso_startpk_27_35}",
    )
    require(dmso_dedup == [12, 4, 5] and dmso_by_rep["SRR19165065"] == [8, 1, 1] and dmso_by_rep["SRR19165066"] == [7, 2, 1] and dmso_by_rep["SRR19165067"] == [1, 1, 3], "H9 DMSO replicate check failed")
    require(dmso_le30 == [2, 1, 4] and dmso_31_35 == [14, 3, 1] and harr_stored == [17, 6, 3], "H9 length/Harr check failed")
    require(harr_rel5_m118 == [2, 6, 7] and dmso_rel5_m118 == [0, 1, 3] and harr_t_m106 == [0, 6, 7] and dmso_t_m106 == [0, 0, 3], "H9 -118/-106 initiation check failed")
    require(harr_rel5_m12 == [1, 2, 0] and dmso_rel5_m12 == [0, 0, 0] and harr_t_0 == [0, 1, 0] and dmso_t_0 == [0, 0, 0], "H9 -12/0 initiation check failed")

    # Exact-fraction joint-rephasing invariance across all 4 offset rules on the identical 25 DMSO spots
    dmso_25 = [r for r in dmso_l25_36_rows if 0 <= int(r["t"]) < 126]
    require(len(dmso_25) == 25, "Expected 25 DMSO target-window spots")
    def cal_h9(r):
        return h9_runs[r["run"]]["calibration_L25_36"][str(int(r["ilen"]))]

    rule_fns = {
        "stored_per_length_L25_36": (lambda r: int(r["offset_p"]), [16.50, 5.15, 3.35]),
        "strict_o12_le30_o13_ge31": (lambda r: 13 if int(r["ilen"]) >= 31 else 12, [16.27, 5.12, 3.61]),
        "start_peak_L25_36": (lambda r: -int(cal_h9(r)["start_peak"]), [11.05, 3.39, 10.56]),
        "fixed_o12": (lambda r: 12, [9.14, 3.03, 12.83]),
    }
    def eval_h9_set(rows_sub, fn):
        exp_t = [Q(0), Q(0), Q(0)]
        lr_riv = Q(1)
        lr_uni = Q(1)
        for r in rows_sub:
            c = cal_h9(r)
            d = fn(r) - int(r["offset_p"])
            f = (int(r["rel5"]) + fn(r)) % 3
            p = [Q(c["psite_frame_counts"][(j - d) % 3], c["n_cds"]) for j in range(3)]
            for j in range(3):
                exp_t[j] += p[j]
            lr_riv *= p[f] / p[(f + 1) % 3]
            lr_uni *= 3 * p[f]
        return exp_t, lr_riv, lr_uni

    ref_ratios = None
    jra = pe["human_h9_srp328685"]["dmso_matched_control_joint_rephasing_audit"]
    for rname, (fn, exp2dp) in rule_fns.items():
        inc = [r for r in dmso_l25_36_rows if 0 <= int(r["rel5"]) + fn(r) < 126]
        require([r["spot"] for r in inc] == [r["spot"] for r in dmso_25], f"DMSO membership changed under {rname}")
        exp_t, lr_riv, lr_uni = eval_h9_set(dmso_25, fn)
        if ref_ratios is None:
            ref_ratios = (lr_riv, lr_uni)
        else:
            require((lr_riv, lr_uni) == ref_ratios, f"Exact joint-rephasing ratio invariance failed for {rname}")
        require([round(float(v), 2) for v in exp_t] == exp2dp, f"Matched target expectation mismatch for {rname}")
        require(jra["by_offset_rule"][rname]["matched_target_expected_exact"] == [str(v) for v in exp_t], f"Stored expectation mismatch for {rname}")
    require(
        round(math.log(float(ref_ratios[0])), 2) == 14.77
        and round(math.log(float(ref_ratios[1])), 2) == 4.72,
        "H9 overall descriptive log-score mismatch",
    )
    # Check strata log-score differences
    dedup21 = list({(r["run"], int(r["rel5"]), int(r["ilen"])): r for r in dmso_25}.values())
    for sname, srows, exp_riv in (
        ("collapsed_21_unique_run_start_len", dedup21, 9.83),
        ("SRR19165065_rep1", [r for r in dmso_25 if r["run"] == "SRR19165065"], 8.51),
        ("SRR19165066_rep2", [r for r in dmso_25 if r["run"] == "SRR19165066"], 9.91),
        ("SRR19165067_rep3", [r for r in dmso_25 if r["run"] == "SRR19165067"], -3.65),
        ("L_le_30", [r for r in dmso_25 if int(r["ilen"]) <= 30], -2.43),
        ("L_ge_31", [r for r in dmso_25 if int(r["ilen"]) >= 31], 17.20),
    ):
        _, lr_r, lr_u = eval_h9_set(srows, rule_fns["stored_per_length_L25_36"][0])
        require(
            round(math.log(float(lr_r)), 2) == exp_riv
            and jra["descriptive_log_score_differences"][sname]["log_score_target_minus_rival_2dp"] == exp_riv,
            f"H9 stratum log-score mismatch for {sname}",
        )
        if sname == "collapsed_21_unique_run_start_len":
            require(round(math.log(float(lr_u)), 2) == 2.09, "H9 collapsed-21 uniform log-score mismatch")

    # 5. Full independent rebuild of ALL 31 exported positional count arrays + ALL 3 control kernels
    mp_arr = json.loads((res / "ribo_microprotein_input_arrays.json").read_text(encoding="utf-8"))
    verified_arrays = verify_exported_positions(root, mp_arr)

    return {
        "dmso_pooled_ctrl_L25_35": dmso_ctrl_25_35,
        "dmso_pooled_ctrl_L25_36": dmso_ctrl_25_36,
        "human_h9_joint_rephasing_exact_invariant": True,
        "human_fixed_matrix_sharp_interval": ["0", "550/2263"],
        "human_empirical_l34_l28_interval": ["0", "5665915574/22411710121"],
        "human_4set_lp_min_bg": ["28480587/55921396", "28480587/55921396", "371717933/715004336", "480952949/928655220"],
        "human_4set_lp_min_h9_l28": "2062965/4763894",
        "human_multinomial_7875_tails": [round(p_tail_47, 5), round(p_tail_48, 5)],
        "human_h9_dmso_offset_rules": [dmso_stored, dmso_strict, dmso_fixed12, dmso_startpk_25_36, dmso_startpk_27_35],
        "human_h9_exact_psite_m106_harr_vs_dmso": [sum(harr_t_m106), sum(dmso_t_m106)],
        "human_h9_exact_psite_0_harr_vs_dmso": [sum(harr_t_0), sum(dmso_t_0)],
        "macaque_l29_c26_38_drop113": mac_c26_38_no113,
        "macaque_upstream_psites_vs_overlaps": [mac_up_psites, mac_up_overlaps],
        "microprotein_known_raw_arrays_verified": verified_arrays,
    }


def _build_subset_dp(vals, width: int):
    h = [{} for _ in range(width + 1)]
    h[0][0] = 1
    for i, v in enumerate(vals):
        hi = width if i + 1 >= width else i + 1
        for k in range(hi, 0, -1):
            dst = h[k]
            dg = dst.get
            for s, cnt in h[k - 1].items():
                ns = s + v
                dst[ns] = dg(ns, 0) + cnt
    return h


def _deconvolve_one(h, v: int, width: int):
    out = [dict(h[0])]
    for k in range(1, width + 1):
        prev = out[k - 1]
        cur = {}
        for s, cnt in h[k].items():
            rem = cnt - prev.get(s - v, 0)
            if rem:
                cur[s] = rem
        out.append(cur)
    return out


def _kd19_adjacent_joint_dual_dp(scores: list[int], width: int, cutoff: int) -> int:
    """Compute exact qualifying adjacent-window numerator via two independent DP formulations."""
    n = len(scores)
    freq = Counter(scores)
    uniq = sorted(freq)

    # Formulation 1: condition on ordered outer pair (a, b) via exact polynomial deconvolution
    h_full = _build_subset_dp(scores, width - 1)
    h_minus_a = {a: _deconvolve_one(h_full, a, width - 1) for a in uniq}
    num1 = 0
    for a, b in itertools.combinations_with_replacement(uniq, 2):
        mult = freq[a] * (freq[b] - (a == b))
        if not mult:
            continue
        ha = h_minus_a[a]
        thr = cutoff - a
        qual = 0
        sign = 1
        for j in range(width):
            layer = ha[width - 1 - j]
            t_j = thr - j * b
            qual += sign * sum(cnt for s, cnt in layer.items() if s >= t_j)
            sign = -sign
        num1 += mult * (1 + (a != b)) * qual

    # Formulation 2: partition sorted residues by score >= v vs < v and convolve 18-subset sums
    s_desc = sorted(scores, reverse=True)
    max_18 = sum(s_desc[:width - 1])
    num2 = 0
    for idx, v in enumerate(uniq):
        s_lo = cutoff - v
        s_hi = (cutoff - uniq[idx - 1] - 1) if idx > 0 else 10 ** 9
        if max_18 < s_lo:
            continue
        tot_ge = sum(1 for x in s_desc if x >= v)
        if tot_ge < 2:
            continue
        dp_ge = _build_subset_dp(s_desc[:tot_ge], min(width - 1, tot_ge))
        dp_lt = _build_subset_dp(s_desc[tot_ge:], min(width - 1, n - tot_ge))
        for g in range(max(0, (width - 1) - (n - tot_ge)), min(width - 1, tot_ge) + 1):
            rem_ge = tot_ge - g
            if rem_ge < 2:
                continue
            r = (width - 1) - g
            wt = rem_ge * (rem_ge - 1)
            lt_items = sorted(dp_lt[r].items())
            if not lt_items:
                continue
            lt_keys = [kv[0] for kv in lt_items]
            lt_pref = [0]
            acc = 0
            for _, c in lt_items:
                acc += c
                lt_pref.append(acc)
            for s_ge, c_ge in dp_ge[g].items():
                i0 = bisect.bisect_left(lt_keys, s_lo - s_ge)
                i1 = bisect.bisect_right(lt_keys, s_hi - s_ge)
                if i1 > i0:
                    num2 += c_ge * (lt_pref[i1] - lt_pref[i0]) * wt

    require(num1 == num2, f"KD19 dual-DP formulation disagreement: {num1} != {num2}")
    return num1


def verify_pillar_f(root: pathlib.Path) -> dict:
    inp = root / "inputs"
    res = root / "results"
    with (inp / "proteomics_peptides_and_controls.tsv").open(encoding="utf-8") as fh:
        peps = {r["id"]: r["sequence"] for r in csv.DictReader(fh, delimiter="\t")}
    hu = peps["human_LINC03112_42aa"]
    actb = peps["human_ACTB_316_326"]
    require(len(hu) == 42 and hu == "MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI", "Human peptide mismatch")

    scores = [KD10[a] for a in hu]
    gravy = sum(scores) / (10.0 * len(hu))
    width = 19
    n = len(scores)
    n_win = n - width + 1
    win_sums = [sum(scores[i:i + width]) for i in range(n_win)]
    cutoff = max(win_sums)
    require(abs(gravy - 1.52142857) < 1e-4 and cutoff == 634 and win_sums.index(cutoff) + 1 == 11 and n_win == 24, "KD19 native peak mismatch")

    # Exact combinatorial KD19 subset-sum DP + union bound (outward <= 0.002420)
    dist = _build_subset_dp(scores, width)[width]
    total = comb(n, width)
    qual = sum(cnt for s, cnt in dist.items() if s >= cutoff)
    require(sum(dist.values()) == total and total == 446775310800 and qual == 45038376, f"KD19 DP count mismatch: {qual}/{total}")
    p_single = Q(qual, total)
    p_upper = min(Q(1), Q(n_win * qual, total))
    require(str(p_single) == "625533/6205212650" and str(p_upper) == "7506396/3102606325", f"KD19 union bound mismatch: {p_upper}")
    require(float(p_upper) <= 0.002420 and math.ceil(float(p_upper) * 1_000_000) / 1_000_000 == 0.002420, "KD19 outward union cap check failed")

    def binom_tail_1000_17(p_frac: Q) -> float:
        a, b = p_frac.numerator, p_frac.denominator
        b_pow = b ** 1000
        cdf_lt17 = sum(comb(1000, i) * (a ** i) * ((b - a) ** (1000 - i)) for i in range(17))
        return float(Q(b_pow - cdf_lt17, b_pow))

    tail_17_union = binom_tail_1000_17(p_upper)
    require(tail_17_union < 8.71e-10 and abs(tail_17_union - 8.701325418220335e-10) < 1e-15, f"KD19 union binomial tail mismatch: {tail_17_union}")

    # Sharper exact run-transition bound p + 23*(p - q) cross-checked by two independent DP formulations
    q_num = _kd19_adjacent_joint_dual_dp(scores, width, cutoff)
    q_den = n * (n - 1) * comb(n - 2, width - 1)
    require(q_num == 6950004144 and q_den == 195240810819600, f"KD19 run-transition joint count mismatch: {q_num}/{q_den}")
    q_frac = Q(q_num, q_den)
    p_run = p_single + (n_win - 1) * (p_single - q_frac)
    require(str(p_run) == "283072819/176848560525", f"KD19 run-transition fraction mismatch: {p_run}")
    require(float(p_run) <= 0.001601 and math.ceil(float(p_run) * 1_000_000) / 1_000_000 == 0.001601, "KD19 outward run cap check failed")
    tail_17_run = binom_tail_1000_17(p_run)
    require(tail_17_run < 1.654e-12 and abs(tail_17_run - 1.6530331162062442e-12) < 1e-17, f"KD19 run-transition binomial tail mismatch: {tail_17_run}")

    sb = json.loads((res / "biophysics_kd19_shuffle_bound.json").read_text(encoding="utf-8"))
    rt634 = sb["exact_run_transition_bound"]["by_cutoff_tenths"]["634"]
    require(
        sb["combinatorial_dp"]["qualifying_subsets_ge_native_634"] == qual
        and sb["combinatorial_dp"]["all_labelled_19_subsets"] == total
        and sb["combinatorial_dp"]["union_bound_any_window_ge_native_fraction"] == "7506396/3102606325"
        and sb["combinatorial_dp"]["union_bound_outward_6dp_cap"] == 0.002420
        and rt634["adjacent_joint_q_numerator"] == q_num
        and rt634["adjacent_joint_q_denominator"] == q_den
        and rt634["run_transition_any_hit_upper_fraction"] == "283072819/176848560525"
        and rt634["run_transition_any_hit_outward_6dp_cap"] == 0.001601
        and rt634["binomial_tail_ge_17_of_1000_outward_cap"] == 1.654e-12,
        "biophysics_kd19_shuffle_bound.json mismatch",
    )

    dibasic = [hu[i:i + 2] for i in range(len(hu) - 1) if hu[i:i + 2] in ("KK", "KR", "RK", "RR")]
    require(len(dibasic) == 0, f"Unexpected dibasic sites: {dibasic}")

    frags = []
    start = 0
    for i, aa in enumerate(hu):
        if aa in ("K", "R") and (i + 1 == len(hu) or hu[i + 1] != "P"):
            frags.append(hu[start:i + 1])
            start = i + 1
    if start < len(hu):
        frags.append(hu[start:])
    require(frags == ["MQSLISPVTK", "AILVALFIFAILLILYVILWYICR", "DVDCDHGI"], f"Tryptic fragments mismatch: {frags}")

    f_linc_mod = peptide_formula("MQSLISPVTK", add_c=2, add_h=2, add_o=2)
    f_actb = peptide_formula(actb)
    require(f_linc_mod == (50, 88, 12, 17, 1) and f_linc_mod == f_actb, f"Formula collision mismatch: {f_linc_mod} vs {f_actb}")
    require(peptide_formula("MQSLVSPVTK") == (47, 84, 12, 15, 1), "Mouse N-term peptide formula mismatch")

    pf = json.loads((res / "proteomics_pillar_f_biophysics_and_metadata.json").read_text(encoding="utf-8"))
    require("msv000080000_forensic_note" not in pf, "Unexpected stale MSV000080000 note key present")
    require(pf["massive_metadata"]["MSV000080000"]["associated_proteomexchange"] == "PXD004651", "Missing PXD004651 linkage")

    return {
        "human_gravy": round(gravy, 4),
        "peak_19aa_kd_tenths": cutoff,
        "kd19_dp_qualifying_subsets": qual,
        "kd19_union_bound_outward_cap": 0.002420,
        "kd19_binomial_tail_ge17_union": tail_17_union,
        "kd19_run_transition_exact_fraction": "283072819/176848560525",
        "kd19_run_transition_outward_cap": 0.001601,
        "kd19_binomial_tail_ge17_run_transition": tail_17_run,
        "actb_formula_collision_exact": "C50H88N12O17S1",
        "msv000080000_pxd004651_verified": True,
    }


def run_all_checks(root: pathlib.Path) -> dict:
    out = {}
    out.update(verify_manifest(root))
    out.update(verify_pillars_abc(root))
    out.update(verify_pillar_d(root))
    out.update(verify_pillar_e(root))
    out.update(verify_pillar_f(root))
    return out


def run_self_test(root: pathlib.Path) -> dict:
    """Verify deliberate negative mutations are ALL caught and rejected."""
    mutations = []

    def expect_fail(name: str, mutate_fn) -> None:
        with tempfile.TemporaryDirectory() as td:
            dst = pathlib.Path(td) / "sanitized"
            shutil.copytree(root, dst)
            mutate_fn(dst)
            failed = False
            reason = ""
            try:
                run_all_checks(dst)
            except VerificationError as exc:
                failed = True
                reason = str(exc)
            require(failed, f"SELF-TEST FAILURE: mutation '{name}' was NOT rejected!")
            mutations.append({"mutation": name, "rejected": True, "reason": reason})

    # 1. Missing manifested file
    expect_fail("missing_file", lambda d: (d / "inputs" / "ribo_rat_batch_b_orf_hits.tsv").unlink())

    # 2. Extra untracked file
    expect_fail("extra_untracked_file", lambda d: (d / "results" / "rogue.txt").write_bytes(b"rogue\n"))

    # 3. Altered human ORF codon
    def mut_human_orf(d: pathlib.Path):
        p = d / "inputs" / "evo_rna_human_grch38_chrX_plus129.fa"
        lines = p.read_text(encoding="utf-8").splitlines()
        seq = lines[1]
        lines[1] = ("G" if seq[0] != "G" else "A") + seq[1:]
        data = ("\n".join(lines) + "\n").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, "inputs/evo_rna_human_grch38_chrX_plus129.fa", data)
    expect_fail("altered_human_orf_sequence", mut_human_orf)

    # 4. Altered Rat Batch B offset/frame
    def mut_rat_offset(d: pathlib.Path):
        p = d / "inputs" / "ribo_rat_batch_b_orf_hits.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        cols = lines[1].split("\t")
        cols[7] = str(int(cols[7]) + 1)
        lines[1] = "\t".join(cols)
        data = ("\n".join(lines) + "\n").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, "inputs/ribo_rat_batch_b_orf_hits.tsv", data)
    expect_fail("altered_rat_psite_offset", mut_rat_offset)

    # 5. Swapped mixture weight
    def mut_mixture_weight(d: pathlib.Path):
        p = d / "inputs" / "ribo_human_71studies_mixture_weights.tsv"
        data = p.read_text(encoding="utf-8").replace("2200/73", "2201/73").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, "inputs/ribo_human_71studies_mixture_weights.tsv", data)
    expect_fail("altered_human_mixture_weight", mut_mixture_weight)

    # 6. Omitted rival source in mixture weights
    def mut_omitted_rival(d: pathlib.Path):
        p = d / "inputs" / "ribo_human_71studies_mixture_weights.tsv"
        lines = [ln for ln in p.read_text(encoding="utf-8").splitlines() if not ln.startswith("ovORF_H9_L28")]
        data = ("\n".join(lines) + "\n").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, "inputs/ribo_human_71studies_mixture_weights.tsv", data)
    expect_fail("omitted_rival_source", mut_omitted_rival)

    # 7. Injected CRLF line ending
    def mut_crlf(d: pathlib.Path):
        p = d / "baselines" / "published_arithmetic_checksums.json"
        p.write_bytes(p.read_bytes().replace(b"\n", b"\r\n"))
    expect_fail("injected_crlf_line_ending", mut_crlf)

    # 8. Mutated Gadiformes exon-3 residue-38 scar FASTA
    def mut_scar_fa(d: pathlib.Path):
        p = d / "inputs" / "evo_rna_pillar_b_gadiformes_ex3_scar_78nt.fa"
        lines = p.read_text(encoding="utf-8").splitlines()
        lines[1] = lines[1][:6] + "AGA" + lines[1][9:]
        data = ("\n".join(lines) + "\n").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, "inputs/evo_rna_pillar_b_gadiformes_ex3_scar_78nt.fa", data)
    expect_fail("mutated_gadiformes_scar_fasta", mut_scar_fa)

    # 9. Corrupted 27-profile LP dual lower-bound vector
    def mut_lp_dual(d: pathlib.Path):
        p = d / "results" / "ribo_pillar_e_exact_mixture_identifiability.json"
        data = p.read_text(encoding="utf-8").replace("2286597/450979", "2286598/450979").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, "results/ribo_pillar_e_exact_mixture_identifiability.json", data)
    expect_fail("corrupted_27profile_lp_dual_vector", mut_lp_dual)

    # 10. Corrupted KD19 DP qualifying subset count
    def mut_kd19_dp(d: pathlib.Path):
        p = d / "results" / "biophysics_kd19_shuffle_bound.json"
        data = p.read_text(encoding="utf-8").replace("45038376", "45038377").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, "results/biophysics_kd19_shuffle_bound.json", data)
    expect_fail("corrupted_kd19_dp_count", mut_kd19_dp)

    # 11. Within-frame positional transfer (90 -> 87) preserving frame counts, totals & valid manifest
    def mut_within_frame_shift(d: pathlib.Path):
        rel = "results/ribo_microprotein_input_arrays.json"
        p = d / rel
        doc = json.loads(p.read_text(encoding="utf-8"))
        row = next(x for x in doc["runs"] if x["run_label"] == "rat_bb_L28_c30_37_raw")
        for cell in row["psite_rel_counts"]:
            cell[1] += {87: 1, 90: -1}.get(cell[0], 0)
        data = (json.dumps(doc, indent=2) + "\n").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, rel, data)
    expect_fail("within_frame_transfer_90_to_87", mut_within_frame_shift)

    # 12. Pacific cod false intact Ohnolog A flag
    def mut_pacific_cod_flag(d: pathlib.Path):
        rel = "results/evo_rna_pillar_b_ohnolog_a_evidence.tsv"
        p = d / rel
        lines = p.read_text(encoding="utf-8").splitlines()
        out = []
        for ln in lines:
            if "Gadus_macrocephalus" in ln:
                cols = ln.split("\t")
                cols[17] = "True"
                ln = "\t".join(cols)
            out.append(ln)
        data = ("\n".join(out) + "\n").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, rel, data)
    expect_fail("pacific_cod_false_intact_flag", mut_pacific_cod_flag)

    # 13. Corrupted KD19 run-transition joint numerator
    def mut_kd19_run_num(d: pathlib.Path):
        rel = "results/biophysics_kd19_shuffle_bound.json"
        p = d / rel
        data = p.read_text(encoding="utf-8").replace("6950004144", "6950004145").encode("utf-8")
        p.write_bytes(data)
        _rehash(d, rel, data)
    expect_fail("corrupted_kd19_run_transition_num", mut_kd19_run_num)

    return {"self_test_passed": True, "mutations_rejected": len(mutations), "details": mutations}


def _rehash(root: pathlib.Path, rel: str, data: bytes) -> None:
    mpath = root / "results" / "sha256_manifest.json"
    m = json.loads(mpath.read_text(encoding="utf-8"))
    for e in m["files"]:
        if e["path"] == rel:
            e["bytes"] = len(data)
            e["sha256"] = hashlib.sha256(data).hexdigest()
    mpath.write_bytes((json.dumps(m, indent=2) + "\n").encode("utf-8"))


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify Claude Conjecture #25 frozen package.")
    ap.add_argument("--root", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parent,
                    help="Root directory containing inputs/, results/, and baselines/.")
    ap.add_argument("--self-test", action="store_true", help="Run negative-mutation self-test suite.")
    args = ap.parse_args()

    t0 = time.perf_counter()
    try:
        summary = run_all_checks(args.root)
        result = {"status": "PASS", "summary": summary}
        if args.self_test:
            result["self_test"] = run_self_test(args.root)
        result["elapsed_seconds"] = round(time.perf_counter() - t0, 3)
        print(json.dumps(result, indent=2))
        return 0
    except VerificationError as exc:
        sys.stderr.write(f"VERIFY FAILED: {exc}\n")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
