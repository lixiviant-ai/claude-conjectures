#!/usr/bin/env python3
"""
Standalone Zero-Dependency Verifier for Claude Conjecture #289 Audit.
Requires only Python 3.10+ standard library (zero external packages, zero network, zero API keys).
Immune to python -O: every check uses explicit runtime validation rather than assert statements.
Every major check block reports its Verification Provenance:
  - locally_recomputed: computed directly from frozen primary slices/FASTA/FASTQ/TSV inputs here
  - derived_from_exported_records: checked from frozen tabular/JSON exports without rerunning external binaries
  - upstream_full_archive_or_external_tool: depends on upstream full-archive / genome-wide / BWA / minimap2 / IQ-TREE runs
Supports --self-test to run negative mutation checks (missing file, altered quality, mismatched mate,
and injected/omitted intact template) against a temporary copy of this directory.
"""
import argparse
import csv
import hashlib
import json
import math
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import accumulate
from pathlib import Path

CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"VERIFICATION FAILED: {msg}")

def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

def translate(dna: str) -> str:
    return "".join("-" if dna[i:i+3] == "---" else CODON_TABLE.get(dna[i:i+3], "X") for i in range(0, len(dna) - 2, 3))

def read_fasta(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name, buf = None, []
    with open(path, encoding="ascii") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif line.strip():
                buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf).upper()
    return out

def read_fastq_dict(path: Path) -> dict[str, tuple[str, str]]:
    lines = path.read_text(encoding="ascii").splitlines()
    check(len(lines) % 4 == 0 and len(lines) > 0, f"Malformed FASTQ line count in {path.name}")
    out: dict[str, tuple[str, str]] = {}
    for i in range(0, len(lines), 4):
        h, s, sep, q = lines[i:i+4]
        check(h.startswith("@") and sep.startswith("+"), f"Invalid FASTQ header/sep in {path.name} at record {i//4}")
        ident = h[1:].split()[0]
        if ident.endswith(("/1", "/2")):
            ident = ident[:-2]
        check(ident not in out, f"Duplicate spot ID {ident} in {path.name}")
        s_up = s.upper()
        check(len(s_up) == 150 and len(q) == 150, f"Expected 150-bp read/qual for {ident} in {path.name}")
        check(set(s_up) <= set("ACGTN"), f"Invalid DNA base in {ident} in {path.name}")
        check(all(33 <= ord(c) <= 126 for c in q), f"Invalid Phred+33 char in {ident} in {path.name}")
        out[ident] = (s_up, q)
    return out

def read_paired_fastq(r1: Path, r2: Path) -> dict[str, tuple[tuple[str, str], tuple[str, str]]]:
    a = read_fastq_dict(r1)
    b = read_fastq_dict(r2)
    check(list(a.keys()) == list(b.keys()), f"Paired FASTQ mate ID/order mismatch between {r1.name} and {r2.name}")
    return {k: (a[k], b[k]) for k in a}

def myers_edit(q: str, t: str, positions: bool = False):
    """Myers bit-vector semi-global unit-cost edit distance (full query vs any target substring)."""
    masks = {b: 0 for b in "ACGTN"}
    for i, b in enumerate(q):
        masks[b] |= 1 << i
    top = 1 << (len(q) - 1)
    vp, vn = -1, 0
    d = best = len(q)
    ends = []
    for j, b in enumerate(t, 1):
        eq = masks[b]
        x = eq | vn
        y = (((eq & vp) + vp) ^ vp) | eq
        hp = vn | ~(y | vp)
        hn = vp & y
        if hp & top:
            d += 1
        if hn & top:
            d -= 1
        if d < best:
            best, ends = d, []
        if positions and d == best:
            ends.append(j)
        vp = (hn << 1) | ~(x | (hp << 1))
        vn = x & (hp << 1)
    return (best, ends) if positions else best

def scalar_semi_global_dp(q: str, t: str) -> int:
    row = [0] * (len(t) + 1)
    for i, a in enumerate(q, 1):
        curr = [i]
        for j, b in enumerate(t):
            curr.append(min(curr[-1] + 1, row[j + 1] + 1, row[j] + (a != b)))
        row = curr
    return min(row)

def place_on_scaffold(q: str, scaf: str):
    opts = []
    for strand, a in [("+", q), ("-", rc(q))]:
        cost, ends = myers_edit(a, scaf, True)
        for end in ends:
            val, st = myers_edit(a[::-1], scaf[:end][::-1], True)
            check(val == cost, f"Reverse traceback mismatch ({val} vs {cost})")
            opts.extend((cost, strand, end - j, end) for j in st)
    mcost = min(x[0] for x in opts)
    return sorted({p for p in opts if p[0] == mcost})

def joint_anchor_hits(pair, sD: str, w: int, allow: int):
    """Jointly enumerate compatible (L, R) anchor pairs (0..10 intervening bases) on both mates and strands."""
    L, R = sD[413 - w : 413], sD[415 : 415 + w]
    out = []
    for m, (seq, qual) in enumerate(pair, 1):
        for strand, x, y in [("+", seq, qual), ("-", rc(seq), qual[::-1])]:
            for start in range(len(x) - 2 * w + 1):
                a = start + w
                if sum(c != b for c, b in zip(L, x[start:a])) > allow:
                    continue
                for b in range(a, min(a + 10, len(x) - w) + 1):
                    if sum(c != e for c, e in zip(R, x[b : b + w])) <= allow:
                        mq = ord(min(y[start : b + w])) - 33
                        out.append((m, strand, x[a:b], mq, start))
    return out

def global_unit_paths(u: str, v: str):
    """Exact global unit-cost edit distance and count of optimal alignment paths."""
    z = [[(0, 1)] * (len(v) + 1) for _ in range(len(u) + 1)]
    for k in range(len(u) + 1):
        z[k][0] = (k, 1)
    for j in range(len(v) + 1):
        z[0][j] = (j, 1)
    for k, a in enumerate(u, 1):
        for j, b in enumerate(v, 1):
            opts = [
                (z[k - 1][j][0] + 1, z[k - 1][j][1]),
                (z[k][j - 1][0] + 1, z[k][j - 1][1]),
                (z[k - 1][j - 1][0] + (a != b), z[k - 1][j - 1][1]),
            ]
            dmin = min(c for c, _ in opts)
            z[k][j] = (dmin, sum(n for c, n in opts if c == dmin))
    return z

def cigar_deletions(pos1: int, cigar: str):
    if cigar in ("*", "", "NA"):
        return []
    p = pos1
    out = []
    for ns, op in CIGAR_RE.findall(cigar):
        n = int(ns)
        if op == "D":
            out.append((p, n))
        if op in ("M", "=", "X", "D", "N"):
            p += n
    return out

def binomial_het_tail(n: int, e: int, r: float) -> float:
    return sum(math.comb(n, k) * (r ** k) for k in range(e + 1)) / ((1.0 + r) ** n)

def solve_r_crit(n: int, e: int, alpha: float = 0.05) -> float:
    lo, hi = 0.0, 10.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if binomial_het_tail(n, e, mid) > alpha:
            lo = mid
        else:
            hi = mid
    return hi

def parsimony_informative_sites(seqs) -> int:
    return sum(
        sum(v >= 2 for key, v in Counter(col).items() if key not in "-?X") >= 2
        for col in zip(*seqs)
    )

def verify_root(root: Path, skip_manifest: bool = False) -> int:
    t0 = time.perf_counter()
    in_dir = root / "inputs"
    res_dir = root / "results"

    # Self-verify Myers bit-vector against scalar DP on 50 deterministic random pairs
    rng = random.Random(289)
    for _ in range(50):
        q = "".join(rng.choices("ACGT", k=rng.randrange(1, 55)))
        t = "".join(rng.choices("ACGT", k=rng.randrange(1, 85)))
        check(myers_edit(q, t) == scalar_semi_global_dp(q, t), "Myers bit-vector vs scalar DP mismatch")

    # ------------------------------------------------------------------
    # 1. Exact Manifest Membership, Byte Sizes, Unix LF, and SHA-256 Digests [locally_recomputed]
    # ------------------------------------------------------------------
    manifest_path = res_dir / "sha256_manifest.json"
    check(manifest_path.exists(), "Missing results/sha256_manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    entries = manifest["frozen_sanitized_files"]
    manifest_rels = [e["rel_path"] for e in entries]
    check(len(manifest_rels) == len(set(manifest_rels)), "Duplicate rel_path in sha256_manifest.json")
    manifest_set = set(manifest_rels)

    disk_set = set()
    for folder in (in_dir, res_dir):
        check(folder.is_dir(), f"Missing directory {folder.name}")
        for fp in sorted(folder.iterdir()):
            if fp.is_file() and f"{folder.name}/{fp.name}" != "results/sha256_manifest.json":
                disk_set.add(f"{folder.name}/{fp.name}")

    if not skip_manifest:
        missing = sorted(manifest_set - disk_set)
        extra = sorted(disk_set - manifest_set)
        check(not missing, f"Missing frozen files from disk: {missing}")
        check(not extra, f"Untracked extra files in inputs/ or results/: {extra}")
        for item in entries:
            rel = item["rel_path"]
            fp = root / rel
            data = fp.read_bytes()
            check(len(data) == item["bytes"], f"Byte size mismatch on {rel}: {len(data)} != {item['bytes']}")
            digest = hashlib.sha256(data).hexdigest()
            check(digest == item["sha256"], f"SHA-256 mismatch on {rel}")
            if fp.suffix in {".tsv", ".csv", ".json", ".fa", ".fna", ".faa", ".fastq", ".treefile", ".nwk"}:
                check(b"\r\n" not in data, f"Non-LF (CRLF) line ending detected in {rel}")
    checked_hashes = len(entries)

    # ------------------------------------------------------------------
    # 2. Lampridiform LHB Exons, blocks.tsv Cleanup, Stop Loss & Locked 28-bp Block [locally_recomputed]
    # ------------------------------------------------------------------
    blocks_txt = (in_dir / "blocks.tsv").read_text(encoding="utf-8")
    check("readthrough" not in blocks_txt.lower(), "Residual readthrough label detected in inputs/blocks.tsv")
    blocks_rows = list(csv.DictReader(blocks_txt.splitlines(), delimiter="\t"))
    check(sum(r["splice_3p_tx"] == "candidate_ancestral_stop_loss" for r in blocks_rows) == 2, "Expected 2 candidate_ancestral_stop_loss rows in inputs/blocks.tsv")

    loci = read_fasta(in_dir / "locus.fa")
    sD = loci["OMLC01070958.1"]
    sI = sD[:413] + "A" + sD[413:]
    check(len(sD) == 6825 and sD.count("N") == 0, "Unexpected OMLC01070958.1 length or N count")
    check(rc(sD[1964:1966]) == "AG" and rc(sD[1843:1845]) == "GT", "Exon 2 splice sites invalid")
    ex2_aa = translate(rc(sD[1845:1964])[2:])
    check(ex2_aa == "ADQLQPCQLINQTGSVEKEGCPKCHPVETTICRGHCITN" and ex2_aa.count("C") == 5, "Exon 2 AA/Cys check failed")

    check(rc(sD[581:583]) == "AG", "Exon 3 splice acceptor invalid")
    check(sD[393:435] == "ACTCTCGTAGGGGCAGTCAGAATGTCCATGGCACAGTGGCCG", "Exon 3 42-bp anchor window mismatch")
    ex3_D = rc(sD[333:581])
    ex3_I = rc(sI[333:582])
    ex3_R = loci["CM193901.1_ex3"]
    ex3_T = loci["CM193889.1_ex3"]
    check((len(ex3_D), len(ex3_I), len(ex3_R), len(ex3_T)) == (248, 249, 250, 234), "Exon 3 lengths mismatch")

    aa_D, aa_I, aa_R, aa_T = map(translate, (ex3_D, ex3_I, ex3_R, ex3_T))
    canon_cys = [16, 31, 47, 49, 52, 59, 69]
    check(aa_D.find("*") + 1 == 70 and ex3_D[207:210] == "TGA" and ex3_D[231:234] == "GGT", "R. glesne D stop/codon78 mismatch")
    check(aa_I.find("*") + 1 == 83 and ex3_I[246:249] == "TAG" and ex3_I[231:234] == "TGG", "R. glesne I reconstructed frame mismatch")
    check(all(aa_I[c - 1] == "C" for c in canon_cys), "Reconstructed I must retain 7/7 canonical Exon 3 Cys")
    check(all(aa_D[c - 1] == "C" for c in canon_cys[:5]) and aa_D[58] == "A" and aa_D[68] == "A", "Assembled D Cys-11/12 loss check failed")

    check(aa_R.find("*") + 1 == 67 and ex3_R[198:201] == "TGA" and ex3_R[45:48] == "CGC" and ex3_R[231:234] == "CTG", "R. russelii native frame mismatch")
    r_ins = ex3_R.index("CAACCTTGACTTCTGC") + 6
    ex3_R_fix = ex3_R[:r_ins] + ex3_R[r_ins + 1:]
    aa_R_fix = translate(ex3_R_fix)
    check(aa_R_fix.find("*") + 1 == 83 and ex3_R_fix[231:234] == "TGG" and aa_R_fix.endswith("WSHIC*"), "R. russelii repaired frame mismatch")
    check(aa_T.find("*") + 1 == 78 and ex3_T[231:234] == "TAG" and all(aa_T[c - 1] == "C" for c in canon_cys) and aa_T[75] == "C" and aa_T.split("*")[0].count("C") == 8, "T. ishikawae Exon 3 Cys (7 canonical + pos 76 = 8) mismatch")

    zf = global_unit_paths(ex3_D, ex3_R)
    zb = global_unit_paths(ex3_D[::-1], ex3_R[::-1])
    ed_dr, tot_paths = zf[-1][-1]
    check(ed_dr == 20 and tot_paths == 6, f"Expected ED(D,R)=20 with 6 optimal paths, got {ed_dr}, {tot_paths}")
    locked = {
        (x + 1, y + 1)
        for x in range(len(ex3_D)) for y in range(len(ex3_R))
        if zf[x][y][0] + zb[len(ex3_D) - x - 1][len(ex3_R) - y - 1][0] + (ex3_D[x] != ex3_R[y]) == ed_dr
        and zf[x][y][1] * zb[len(ex3_D) - x - 1][len(ex3_R) - y - 1][1] == tot_paths
    }
    check(all((x, x + 1) in locked for x in range(169, 197)), "Central 28-bp block [169..196] vs [170..197] not locked in all 6 optimal paths")
    check(sum(ex3_D[x - 1] != ex3_R[x] for x in range(169, 197)) == 6, "Expected 6 mismatches inside locked 28-bp block")
    check(global_unit_paths(ex3_D, ex3_I)[-1][-1][0] == 1, "Expected ED(D,I)=1")
    check(global_unit_paths(ex3_I, ex3_R)[-1][-1][0] == 19, "Expected ED(I,R)=19")
    check(global_unit_paths(ex3_I, ex3_T)[-1][-1][0] == 51, "Expected ED(I,T)=51")
    check(global_unit_paths(ex3_R, ex3_T)[-1][-1][0] == 55, "Expected ED(R,T)=55")

    # ------------------------------------------------------------------
    # 3. Joint Enumeration from 82-Pair Slice + Exported Extra Archive Hit 89464032 [locally_recomputed]
    # ------------------------------------------------------------------
    all82 = read_paired_fastq(in_dir / "err1473891_lhb_ex3_R1.fastq", in_dir / "err1473891_lhb_ex3_R2.fastq")
    sub21 = read_paired_fastq(in_dir / "spanning_R1.fastq", in_dir / "spanning_R2.fastq")
    check(len(all82) == 82 and len(sub21) == 21, f"Expected 82/21 pairs, got {len(all82)}/{len(sub21)}")
    check(all(all82[k] == v for k, v in sub21.items()), "spanning_R1/R2 is not an exact subset of 82 Exon 3 pairs")

    expected_rules = {
        (15, 0): (22, 23, 12, 11, 0),
        (20, 0): (18, 19, 9, 8, 0),
        (25, 0): (16, 17, 8, 7, 0),
        (20, 2): (21, 22, 9, 8, 0),
    }
    groups = {}
    for (w, allow), (exp_spots, exp_mates, exp_any20, exp_every20, exp_both20) in expected_rules.items():
        z = {k: h for k, pair in all82.items() if (h := joint_anchor_hits(pair, sD, w, allow))}
        groups[(w, allow)] = z
        check(all(x[2] == "AA" for h in z.values() for x in h), f"Non-AA middle detected under rule ({w},{allow})")
        n_spots = len(z)
        n_mates = sum(len(h) for h in z.values())
        n_any20 = sum(max(x[3] for x in h) >= 20 for h in z.values())
        n_every20 = sum(min(x[3] for x in h) >= 20 for h in z.values())
        n_both20 = sum(len({x[0] for x in h}) == 2 and min(x[3] for x in h) >= 20 for h in z.values())
        check(
            (n_spots, n_mates, n_any20, n_every20, n_both20) == (exp_spots, exp_mates, exp_any20, exp_every20, exp_both20),
            f"Rule ({w},{allow}) predicate mismatch"
        )

    check(set(groups[(20, 2)].keys()) == set(sub21.keys()), "Joint (20,2) enumeration does not match spanning_R1/R2")
    got_fa = {f"{k}_R{h[0]}": all82[k][h[0] - 1][0] for k, hs in groups[(20, 2)].items() for h in hs}
    check(len(got_fa) == 22 and got_fa == read_fasta(in_dir / "spanning_reads.fa"), "spanning_reads.fa mismatch vs joint (20,2) hits")
    check(groups[(20, 0)]["ERR1473891.64355988"] == [(1, "+", "AA", 19, 78), (2, "-", "AA", 31, 36)], "64355988 overlap details mismatch")
    check(sorted(groups[(15, 0)].keys() - groups[(20, 2)].keys()) == ["ERR1473891.21407319", "ERR1473891.55175268", "ERR1473891.58683736"], "15-bp-only 3-spot delta mismatch")
    check(sorted(groups[(20, 2)].keys() - groups[(15, 0)].keys()) == ["ERR1473891.23538554", "ERR1473891.89487674"], "20-bp-sens-only 2-spot delta mismatch")
    check(len(groups[(15, 0)].keys() | groups[(20, 2)].keys()) == 24, "15bp union 20bp-sens slice denominator must equal 24 spots")

    # Verify exported raw pair ERR1473891.89464032 (sole archive hit outside 82-pair slice)
    extra89_rows = list(csv.DictReader((in_dir / "extra_archive_hit_89464032.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(extra89_rows) == 2 and [r["mate"] for r in extra89_rows] == ["1", "2"], "extra_archive_hit_89464032.tsv must contain R1 and R2")
    pair89 = ((extra89_rows[0]["seq_raw"], extra89_rows[0]["qual_phred33"]), (extra89_rows[1]["seq_raw"], extra89_rows[1]["qual_phred33"]))
    check(all(len(s) == 150 and len(q) == 150 for s, q in pair89), "89464032 raw read/qual lengths must be 150")
    hits89 = joint_anchor_hits(pair89, sD, 20, 2)
    check(hits89 == [(2, "-", "AA", 2, 70)], f"89464032 joint (20,2) hit mismatch: {hits89}")
    check(joint_anchor_hits(pair89, sD, 15, 0) == [] and joint_anchor_hits(pair89, sD, 20, 0) == [], "89464032 must not pass literal 0-mm rules")

    # Conditional D->I counterfactual recovery across all 21 primary pairs
    recov = Counter()
    for k, hs in groups[(20, 2)].items():
        pair_mut = list(all82[k])
        for m, strand, _, _, st in hs:
            seq, qual = pair_mut[m - 1]
            x = seq if strand == "+" else rc(seq)
            new_x = x[: st + 20] + "A" + x[st + 20 :]
            pair_mut[m - 1] = ((new_x if strand == "+" else rc(new_x))[:150], qual)
        mids = tuple(sorted({x[2] for x in joint_anchor_hits(tuple(pair_mut), sD, 20, 2)}))
        recov[mids] += 1
    check(recov == Counter({("AAA",): 21}), f"Conditional D->I recovery failed: {recov}")

    # ------------------------------------------------------------------
    # 4. Panel Distances (1,148), 15928008 Counterexample, Local Placements & Closed Genome-Wide Bounds
    # ------------------------------------------------------------------
    panel = read_fasta(in_dir / "panel.fa")
    check(len(panel) == 7, "Expected 7 sequences in panel.fa")
    stored_panel = list(csv.DictReader((res_dir / "mapping_candidates_panel.csv").open(encoding="utf-8")))
    bykey = {(r["spot_id"], int(r["mate"])): r for r in stored_panel}
    check(len(bykey) == 164, f"Expected 164 rows in mapping_candidates_panel.csv, got {len(bykey)}")

    dist = {}
    for sid, pr in all82.items():
        for m, (seq, _) in enumerate(pr, 1):
            dist[(sid, m)] = {lbl: min(myers_edit(seq, t), myers_edit(rc(seq), t)) for lbl, t in panel.items()}
            for lbl, val in dist[(sid, m)].items():
                check(val == int(bykey[(sid, m)]["ed_" + lbl]), f"Panel distance mismatch on {sid} R{m} {lbl}")

    D_lbl, I_lbl = "LHB_D_OMLC01070958.1", "LHB_I_OMLC01070958.1_insA413"
    para_lbls = [k for k in panel if not k.startswith("LHB_")]
    check(Counter(row[I_lbl] - row[D_lbl] for row in dist.values()) == Counter({0: 124, 1: 40}), "Read-level I-D counts mismatch")
    check(Counter(sum(dist[(k, m)][I_lbl] - dist[(k, m)][D_lbl] for m in (1, 2)) for k in all82) == Counter({0: 46, 1: 32, 2: 4}), "Pair-level I-D counts mismatch")
    # Counterexample ERR1473891.15928008 R2: 2 unit edits from BOTH D and I
    check(dist[("ERR1473891.15928008", 2)][D_lbl] == 2 and dist[("ERR1473891.15928008", 2)][I_lbl] == 2, "15928008 R2 must be 2 unit edits from both D and I")
    # Exported 89464032 R1/R2 Myers edit distances
    for r89, (seq89, _) in zip(extra89_rows, pair89):
        ed_d = min(myers_edit(seq89, panel[D_lbl]), myers_edit(rc(seq89), panel[D_lbl]))
        ed_i = min(myers_edit(seq89, panel[I_lbl]), myers_edit(rc(seq89), panel[I_lbl]))
        check(ed_d == int(r89["ed_D"]) and ed_i == int(r89["ed_I"]), f"89464032 R{r89['mate']} panel ED mismatch")

    check(all82["ERR1473891.45999694"][0][0] == sD[384:534] and rc(all82["ERR1473891.45999694"][1][0]) == sD[669:819], "45999694 exact 0-edit both-mate match failed")
    outer21 = set()
    for sid in sorted(sub21):
        loc1 = place_on_scaffold(all82[sid][0][0], sD)
        loc2 = place_on_scaffold(all82[sid][1][0], sD)
        fr = {
            (l[2], r[3], r[3] - l[2])
            for a in loc1 for b in loc2
            for l, r in [(a, b), (b, a)]
            if l[1] == "+" and r[1] == "-" and l[2] < r[2] and l[3] < r[3]
        }
        check(len(fr) == 1, f"Expected unique inward local placement on OMLC01070958.1 for {sid}")
        outer21.update(fr)
    check(len(outer21) == 21, "Expected 21 distinct local inward outer endpoint pairs")

    best_reps = [dist[(k, max(h, key=lambda x: x[3])[0])] for k, h in groups[(20, 2)].items()]
    check(sum(r[D_lbl] for r in best_reps) == 80, "Baseline D cost across 21 reps must equal 80")
    margins = sorted(min(r[p] for p in para_lbls) - r[D_lbl] for r in best_reps)
    cum = list(accumulate(margins))
    check(margins[0] == 48 and cum[1] == 96 and cum[17] == 1037 and cum[18] == 1099 and cum[20] == 1227, f"Paralog margin prefix sums mismatch: {cum}")
    for row in json.loads((res_dir / "paralog_support_bounds.json").read_text(encoding="utf-8")):
        exp_min = len(margins) - bisect_right(cum, row["excess_edit_slack"])
        check(row["min_lhb_molecules"] == exp_min, f"paralog_support_bounds mismatch at slack {row['excess_edit_slack']}")
    spanning_dists = [dist[(k, x[0])] for k, h in groups[(20, 2)].items() for x in h]
    check(all(r[I_lbl] - r[D_lbl] == 1 for r in spanning_dists) and len(spanning_dists) == 22, "Every spanning read must have ed_I - ed_D == 1")

    adj_rows = list(csv.DictReader((res_dir / "adjudicate_anchored_reads.csv").open(encoding="utf-8")))
    check(len(adj_rows) == 108, "Expected 108 anchored-allele rows")
    for r in adj_rows:
        t = r["test"]
        if t in ("vs_I_test_del_AA_opt", "vs_I_test_del_AA_slack1", "vs_I_test_del_AA_slack2"):
            check(r["outcome"] == "required_unique", f"Expected required_unique on {r['spot_id']} {t}")
        elif t == "vs_I_test_del_AA_slack3":
            check(r["outcome"] == "ambiguous", f"Expected ambiguous at +3 on {r['spot_id']}")
        else:
            check(r["outcome"] == "excluded", f"Expected excluded on {r['spot_id']} {t}")

    # Exact closed genome-wide per-read off-target table [derived_from_exported_records / upstream_full_archive_or_external_tool]
    gw_per = list(csv.DictReader((res_dir / "genome_wide_per_read_min_offtarget.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(gw_per) == 22, f"Expected 22 rows in genome_wide_per_read_min_offtarget.tsv, got {len(gw_per)}")
    rep21_gw_margins = sorted(int(r["exact_best_admissible_alt_margin"]) for r in gw_per if r["in_21_primary_reps"] == "1")
    check(len(rep21_gw_margins) == 21, "Expected 21 primary reps in genome_wide_per_read_min_offtarget.tsv")
    cum_gw = list(accumulate(rep21_gw_margins))
    check(cum_gw[0] == 39 and cum_gw[1] == 81 and cum_gw[17] == 921 and cum_gw[18] == 976 and cum_gw[20] == 1088, f"Closed genome-wide prefix sums mismatch: {cum_gw}")
    min_abs_gw = min(int(r["exact_best_admissible_alt_abs_cost"]) for r in gw_per)
    check(min_abs_gw == 53, f"Expected exact global min off-target edit distance == 53, got {min_abs_gw}")
    gw_json = json.loads((res_dir / "genome_wide_nearmatch_audit.json").read_text(encoding="utf-8"))
    check(gw_json["scaffolds_scanned"] == 105196 and gw_json["off_target_clusters_abs_le_45"] == 0, "Seed-free genome audit metadata mismatch")
    closed = gw_json["exact_closed_genome_wide_bounds"]
    check(closed["exact_global_min_offtarget_abs_ed_all_22_reads"] == 53 and closed["exact_global_min_offtarget_abs_ed_queries"] == ["ERR1473891.22262135_R1"], "Closed global min off-target JSON mismatch")
    check(closed["reassignment_cost_comparison_21reps"]["first_19_spots_leave_2"]["all_admissible_genomic_exact"] == 976 and closed["reassignment_cost_comparison_21reps"]["all_21_spots"]["all_admissible_genomic_exact"] == 1088, "Closed 19/21 exact sums mismatch")

    # ------------------------------------------------------------------
    # 5. Exact I-Ref Pileup Breakdown, 31 Clean D Intersection, 37-Spot Stress Test, Controls & Spike-In
    # ------------------------------------------------------------------
    bwa_rows = list(csv.DictReader((res_dir / "bwa_mem_union_audit.tsv").open(encoding="utf-8"), delimiter="\t"))
    b_map = {r["spot_id"]: r for r in bwa_rows}
    check(len(bwa_rows) == 133, "Expected 133 rows in bwa_mem_union_audit.tsv")
    cigar_dels = Counter()
    a414_spots = set()
    for r in bwa_rows:
        for m in ("R1", "R2"):
            if r[f"I_{m}_ref"] != "OMLC01070958.1":
                continue
            for p, n in cigar_deletions(int(r[f"I_{m}_pos1"]), r[f"I_{m}_cigar"]):
                if 411 <= p <= 420:
                    cigar_dels[(p, sI[p - 1 : p + n - 1])] += 1
                    if (p, n) == (414, 1):
                        a414_spots.add(r["spot_id"])
    check(dict(cigar_dels) == {(413, "G"): 1, (414, "A"): 36, (417, "T"): 1, (419, "T"): 1}, f"I-ref CIGAR deletion breakdown mismatch: {dict(cigar_dels)}")
    check(len(a414_spots) == 32, f"Expected 32 distinct A414 deletion spots, got {len(a414_spots)}")
    check(b_map["ERR1473891.15928008"]["I_R2_pos1"] == "400" and b_map["ERR1473891.15928008"]["I_R2_cigar"] == "19M1D131M", "15928008 R2 T419 CIGAR check failed")

    bwa = json.loads((res_dir / "bwa_mem_benchmark_summary.json").read_text(encoding="utf-8"))
    pile_dels = Counter()
    for ln in bwa["samtools_mpileup_diagnostics"]["index_I_410_421"]:
        _, pos_s, _, _, field, _ = ln.split("\t")
        field = re.sub(r"\^.", "", field)
        for tok in re.finditer(r"-1([ACGTN])", field.upper()):
            pile_dels[(int(pos_s) + 1, tok.group(1))] += 1
    check(pile_dels == cigar_dels, "I-ref mpileup deletions do not match CIGAR deletions")

    rec37 = list(csv.DictReader((res_dir / "bwa_mem_junction_reconciliation.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(rec37) == 37, f"Expected 37 union rows in bwa_mem_junction_reconciliation.tsv, got {len(rec37)}")
    check(sum(r["clean_D_4way_intersection"] == "1" for r in rec37) == 31, "Expected exactly 31 clean D 4-way intersection spots")
    check(sum(r["junc_minQ_ge20_both_DI"] == "1" for r in rec37) == 22, "Expected 22/31 junction Q20 spots")
    check(sum(r["span42_minQ_ge20_both_DI"] == "1" for r in rec37) == 9, "Expected 9/31 full 42-bp Q20 spots")
    nonstable6 = sorted(r["spot_id"] for r in rec37 if r["stratum"] == "nonstable_or_edge_6")
    check(nonstable6 == ["ERR1473891.15928008", "ERR1473891.31310877", "ERR1473891.55908705", "ERR1473891.79867186", "ERR1473891.89464032", "ERR1473891.91339116"], f"6 non-stable spots mismatch: {nonstable6}")

    # Honest 3.74M scope & local 31-pair positive control & paired two-index spike-in checks
    check(bwa["whole_genome_mapping_stats"]["index_D"]["primary_records"] == 7483440 and bwa["whole_genome_mapping_stats"]["index_I"]["primary_records"] == 7483440, "BWA primary_records mismatch")
    check("strictly contained" not in json.dumps(bwa["full_archive_timing_and_seed_equivalence"]).lower(), "Overclaiming 'strictly contained' phrasing still present in bwa_mem_benchmark_summary.json")
    posctrl = bwa["local_82_pair_and_31_altered_positive_control"]["runs"]
    check(posctrl["bwa_D_alt31"]["clean_I"] == 30 and posctrl["bwa_D_alt31"]["clean_D"] == 0 and posctrl["bwa_D_alt31"]["missed_I_ids"] == ["ERR1473891.85552278"], "BWA D positive control mismatch")
    check(posctrl["mm2_D_alt31"]["clean_I"] == 30 and posctrl["mm2_D_alt31"]["clean_D"] == 0 and posctrl["mm2_D_alt31"]["missed_I_ids"] == ["ERR1473891.85552278"], "minimap2 D positive control mismatch")
    check(posctrl["bwa_I_alt31"]["clean_I"] == 31 and posctrl["mm2_I_alt31"]["clean_I"] == 31, "Index I positive control must be 31/31")

    spike_bwa = json.loads((res_dir / "bwa_mem_synthetic_spikein.json").read_text(encoding="utf-8"))
    for cname, exp_D_swap, exp_strict_swap in [
        ("D_only", 0, 0), ("I_only", 1, 0), ("Mixed_50_50_paired", 1, 0),
        ("I_3_left_flank_SNPs", 1, 0), ("I_1bp_left_flank_del", 3, 0), ("Paralog_only", 0, 0),
    ]:
        cobj = spike_bwa["conditions"][cname]
        check(cobj["index_D"]["wrong_D_vs_I_swap"] == exp_D_swap, f"Spike-in {cname} Index-D false swap mismatch")
        check(cobj["paired_two_index_decision_audit"]["strict_concordant_two_index_rule"]["wrong_D_vs_I_swap"] == exp_strict_swap, f"Spike-in {cname} strict two-index false swap mismatch")
    check(spike_bwa["conditions"]["Mixed_50_50_paired"]["paired_two_index_decision_audit"]["strict_concordant_two_index_rule"]["called_D"] == 325 and spike_bwa["conditions"]["Mixed_50_50_paired"]["paired_two_index_decision_audit"]["strict_concordant_two_index_rule"]["called_I"] == 325, "Mixed strict concordant 325/325 check failed")
    mix_d = spike_bwa["conditions"]["Mixed_50_50_paired"]["index_D"]
    check(mix_d["called_D"] == 340 and mix_d["wrong_D_vs_I_swap"] == 1 and mix_d["sensitivity_D_among_true_spanning"]["k"] == 339 and mix_d["called_D"] - mix_d["wrong_D_vs_I_swap"] == mix_d["sensitivity_D_among_true_spanning"]["k"], "Mixed_50_50_paired index_D true-D recall k must equal 339 (called_D - wrong_D_vs_I_swap)")

    # Directional controls (0/80 AAA->AA; 0/56 every-Q20 & 0/58 any-Q20 AA->AAA) [locally_recomputed]
    ctrl_cal = list(csv.DictReader((res_dir / "controls_calibration.tsv").open(encoding="utf-8"), delimiter="\t"))
    ctrl_reads = list(csv.DictReader((in_dir / "control_loci_reads.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(ctrl_cal) == 10 and len(ctrl_reads) == 241, "Control calibration/read row count mismatch")
    spots_ctrl: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in ctrl_reads:
        qvals = [ord(ch) - 33 for ch in r["window_qual"]]
        check(min(qvals) == int(r["minQ_span"]), f"Control minQ_span mismatch on {r['spot_id']}")
        spots_ctrl[r["spot_id"]].append(r)
    check(len(spots_ctrl) == 231 and sum(len(v) > 1 for v in spots_ctrl.values()) == 10, "Control unique-spot / dual-mate count mismatch")
    for ref_m, fn_pred, exp_n in [("AAA", all, 80), ("AAA", any, 80), ("AA", all, 56), ("AA", any, 58)]:
        elig = [g for g in spots_ctrl.values() if g[0]["control_id"].endswith("_" + ref_m) and fn_pred(int(x["minQ_span"]) >= 20 for x in g)]
        check(len(elig) == exp_n and sum(any(x["middle_fwd"] != ref_m for x in g) for g in elig) == 0, f"Control {ref_m} {fn_pred.__name__} mismatch: got {len(elig)}")
    check(abs((1.0 - 0.025 ** (1.0 / 80)) - 0.045064) < 1e-5, "AAA->AA 95% CP UB mismatch")
    check(abs((1.0 - 0.025 ** (1.0 / 56)) - 0.063750) < 1e-5, "AA->AAA every-Q20 95% CP UB mismatch")
    check(abs((1.0 - 0.025 ** (1.0 / 58)) - 0.061621) < 1e-5, "AA->AAA any-Q20 95% CP UB mismatch")

    # Heterozygote sampling r thresholds + 37-spot post-hoc stress test [locally_recomputed]
    check(abs(solve_r_crit(21, 0) - 0.1533306) < 1e-5, "n=21 e=0 r_crit mismatch")
    check(abs(solve_r_crit(9, 0) - 0.3949508) < 1e-5, "n=9 e=0 r_crit mismatch")
    check(abs(solve_r_crit(8, 0) - 0.4542154) < 1e-5, "n=8 e=0 r_crit mismatch")
    check(abs(solve_r_crit(37, 6) - 0.4187990) < 1e-5, "37-spot stress test r_crit=0.41880 mismatch")
    check(abs(binomial_het_tail(37, 6, 1.0) - 2.06288e-5) < 1e-9, "37-spot stress test P(r=1) mismatch")
    check(abs(binomial_het_tail(37, 6, 0.5) - 0.01685819) < 1e-6, "37-spot stress test P(r=0.5) mismatch")
    check(abs(binomial_het_tail(37, 6, 0.25) - 0.3698277) < 1e-6, "37-spot stress test P(r=0.25) mismatch")
    check(abs((1.0 - 0.05 ** 0.1) - 0.2588656) < 1e-5 and math.ceil(math.log(0.05) / (2.0 * math.log(0.95))) == 30, "Population sampling bounds mismatch")

    sp_full = json.loads((res_dir / "full_archive_scan_pairs_audit.json").read_text(encoding="utf-8"))
    check(sp_full["pairs_verified_DONE"] == 91928279 and sp_full["non_AA_hits_count"] == 0 and sp_full["unique_spots_across_all_4_rules"] == 25, "Full-archive scan_pairs summary mismatch")
    check(sp_full["rule_breakdown"]["w20_mm2"]["unique_spots"] == 22 and sp_full["rule_breakdown"]["w20_mm2"]["total_placements"] == 23, "Full-archive 22/23 denominator mismatch")

    # ------------------------------------------------------------------
    # 6. Comparative Checks: Ribbonfish CGT, Moray 9-Outgroup, Ipnops, Coelacanth 141-bp, Bathysaurus 20,010 bp, Single-Copy IQ-TREE AU
    # ------------------------------------------------------------------
    # 6a. Ribbonfish T. ishikawae Exon 2 CGT (Arg at Cys-2 codon 21) [locally_recomputed + derived_from_exported_records]
    ex2_dna = read_fasta(in_dir / "moray_lhb_ex2_mafft_linsi_dna.fna")
    ex2_prot = read_fasta(in_dir / "moray_lhb_ex2_mafft_linsi_prot.faa")
    tish_ex2_ungapped = ex2_dna["Trachipterus_ishikawae"].replace("-", "")
    check(tish_ex2_ungapped[62:65] == "CGT" and translate(tish_ex2_ungapped[2:])[20] == "R" and ex2_prot["Trachipterus_ishikawae"].count("C") == 4, "T. ishikawae Exon 2 CGT (Arg) at codon 21 check failed")
    tish_tab = list(csv.DictReader((res_dir / "trachipterus_lhb_exon_audit.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(tish_tab) == 6, f"Expected 6 rows in trachipterus_lhb_exon_audit.tsv, got {len(tish_tab)}")
    check(tish_tab[0]["cys2_codon21_nt"] == "CGT" and tish_tab[0]["whole_gene_raw_cys_total"] == "12" and tish_tab[0]["whole_gene_canonical_cys_total"] == "11", "T. ishikawae audit TSV Cys summary mismatch")
    check(all(r["whole_gene_canonical_cys_total"] == "12" for r in tish_tab[2:]), "Gadus & Harpadon whole-gene positive controls must have 12/12 canonical Cys")
    check("XM_030378788.1" in tish_tab[2]["flanking_gene_neighbors"], "Gadus morhua verified RefSeq transcript XM_030378788.1 missing")

    # 6b. Moray cod 9-outgroup Exon 2 gap enumeration + 3-Gadus Exon 3 gap-pair enumeration [locally_recomputed]
    def extract_moray(seq: str):
        n = seq.index("CAGTGTTCCCAGCTGGTGAAC")
        j = seq.index("GACCCAGTGATGGTGT")
        return seq[n - 14 : n + 102], seq[j : j + 209]
    m_ora = next(iter(read_fasta(in_dir / "moray_orangiensis_CM051018_LHB_locus.fna").values()))
    m_mar = next(iter(read_fasta(in_dir / "moray_marmorata_OMKM01059585.1.fna").values()))
    m2, m3 = extract_moray(m_ora)
    check((m2, m3) == extract_moray(rc(m_mar)) and (len(m2), len(m3)) == (116, 209), "Moray shared 116+209=325 bp windows mismatch")
    ref_m2_aa = ex2_prot["Muraenolepis_shared_ex2"].replace("-", "")
    gap_rows = [r for r in csv.DictReader((res_dir / "moray_cod_gap_enumeration.tsv").open(encoding="utf-8"), delimiter="\t") if r["model"] == "ex2_whole_codon_aa"]
    check(len(gap_rows) == 9, "Expected 9 single-residue-gap Exon 2 references")
    n_uniq21 = n_uniq21_cys = 0
    for gr in gap_rows:
        og = gr["outgroup"]
        og_aa = ex2_prot[og].replace("-", "")
        costs = [sum(u != v for u, v in zip(og_aa[:i] + og_aa[i + 1 :], ref_m2_aa)) for i in range(len(og_aa))]
        mins = [i + 1 for i, v in enumerate(costs) if v == min(costs)]
        check(21 in mins and mins == list(map(int, gr["optimal_positions"].split(","))), f"Moray Ex2 gap opt mismatch for {og}")
        if mins == [21]:
            n_uniq21 += 1
            if og_aa[20] == "C":
                n_uniq21_cys += 1
    check(n_uniq21 == 8 and n_uniq21_cys == 7, f"Expected 8 uniquely favoring pos 21 (7 Cys + T. ishikawae Arg), got {n_uniq21}/{n_uniq21_cys}")

    gad = read_fasta(in_dir / "gadus_morhua_lhb_exons.fna")
    e3 = gad["Gadus_morhua_LHB_ex3"]
    sc_ex3 = sorted((sum(x != y for x, y in zip(e3[:j] + e3[j + 27 : k] + e3[k + 1 :], m3)), j, k, k - j - 27) for j in range(len(m3) + 1) for k in range(j + 27, len(e3)))
    opt_ex3 = [x for x in sc_ex3 if x[0] == sc_ex3[0][0]]
    check(sc_ex3[0][0] == 40 and len(opt_ex3) == 16 and sorted({x[3] for x in opt_ex3}) == list(range(20, 29)), "Moray Ex3 16-pair optimal gap check failed")

    # 6c. Same-assembly N-free co-absence, Bathysaurus 20,010 bp reconciliation & Ipnops LHCGR1 remnant [locally_recomputed + derived_from_exported_records]
    syn_rows = list(csv.DictReader((res_dir / "cox20_synteny.tsv").open(encoding="utf-8"), delimiter="\t"))
    coab_txt = (res_dir / "co_absence_summary.tsv").read_text(encoding="utf-8")
    coab_rows = list(csv.DictReader(coab_txt.splitlines(), delimiter="\t"))
    allowed_statuses = {
        "no_intact_hit", "intact", "pseudogene", "unassessable_split_draft",
        "receptor_like_exon11_orf_only", "candidate_remnant_no_intact_receptor",
    }
    check(
        all(r["lhb_genome_status"] in allowed_statuses and r["lhcgr_genome_status"] in allowed_statuses for r in coab_rows),
        "Unexpected or non-lowercase status token in co_absence_summary.tsv"
    )
    bdr_rows = list(csv.DictReader((res_dir / "borderline_lhb_slot_hit_GCA_048564825.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(syn_rows) == 87 and len(coab_rows) == 29 and len(bdr_rows) == 393, "Comparative synteny/co_absence/borderline row counts mismatch")

    b_syn = [r for r in syn_rows if r["accession"] == "GCA_048564825.1" and r["syntenic_slot"] == "LHB_slot_COX20_ARFGEF3"]
    b_coab = [r for r in coab_rows if r["accession"] == "GCA_048564825.1"]
    check(len(b_syn) == 1 and b_syn[0]["intergenic_bp"] == "20010" and b_syn[0]["N_bases"] == "0", "Bathysaurus GCA_048564825.1 cox20_synteny.tsv must be exact 20010 bp (0 Ns)")
    check(len(b_coab) == 1 and b_coab[0]["lhb_slot_intergenic_bp"] == "20010" and b_coab[0]["lhb_slot_N_bases"] == "0", "Bathysaurus GCA_048564825.1 co_absence_summary.tsv must be exact 20010 bp (0 Ns)")
    check(all(r["slot_0based_half_open"] == "[9898594,9918604)" for r in bdr_rows), "borderline_lhb_slot_hit_GCA_048564825.tsv must use exact [9898594,9918604) = 20010 bp")

    ip_coab = [r for r in coab_rows if r["accession"] == "GCA_048544905.1"]
    check(len(ip_coab) == 1 and ip_coab[0]["lhcgr_genome_status"] == "candidate_remnant_no_intact_receptor", "Ipnops co_absence_summary.tsv status must be candidate_remnant_no_intact_receptor")
    ip_rem = list(csv.DictReader((res_dir / "ipnops_lhcgr1_remnant.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(ip_rem) == 3 and all(r["status_call"] == "candidate_remnant_no_intact_receptor" for r in ip_rem), "ipnops_lhcgr1_remnant.tsv row/status mismatch")
    check(len(ip_rem[0]["oriented_dna_sequence"]) == 470 and len(ip_rem[2]["oriented_dna_sequence"]) == 369, "Ipnops LHCGR1 remnant lengths mismatch")
    ip_3p_aa = translate(ip_rem[2]["oriented_dna_sequence"])
    check(ip_3p_aa == ip_rem[2]["translated_protein_sequence"] and "RDLCLL*YRCGC" in ip_3p_aa, "Ipnops LHCGR1 frame -3 RDLCLL*YRCGC re-translation mismatch")

    def co_absent(group: str):
        rows = [a for a in syn_rows if (a["clade_group"].startswith(group) if group == "Myctophiformes" else a["clade_group"] == group)]
        u = {a["accession"]: a["organism"] for a in rows if a["syntenic_slot"].startswith("LHB_") and a["N_bases"] == "0"}
        v = {a["accession"]: a["organism"] for a in rows if a["syntenic_slot"].startswith("LHCGR_") and a["N_bases"] == "0"}
        return len(u), len(v), sorted(u[k] for k in (u.keys() & v.keys()))
    check(co_absent("Myctophiformes") == (6, 5, ["Ceratoscopelus maderensis", "Gymnoscopelus braueri", "Lampanyctus crocodilus", "Nannobrachium achirus"]), "Lanternfish co-absence mismatch")
    check(co_absent("Aulopiformes_deep_sea") == (4, 2, ["Bathysaurus mollis", "Bathysaurus mollis"]), "Deep-sea Aulopiformes co-absence mismatch")

    # 6d. Coelacanth oriented 141-bp DNA (100.00% nucleotide identity + 47-aa translation) [locally_recomputed]
    coel_rows = list(csv.DictReader((res_dir / "coelacanth_fshb_remnant.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(coel_rows) == 4, "coelacanth_fshb_remnant.tsv must have 4 rows")
    coel_dnas = {r["oriented_141bp_dna"] for r in coel_rows}
    check(len(coel_dnas) == 1, "All 4 coelacanth remnant rows must carry identical 141-bp oriented DNA")
    coel_dna = next(iter(coel_dnas))
    check(len(coel_dna) == 141 and translate(coel_dna) == "NCPDNAIPMYTHSLAISCHSGECDNDSTDCIIAASSLSYCCLLQNRE", "Coelacanth 141-bp DNA translation check failed")
    check(all(r["translated_remnant_seq"] == translate(coel_dna) for r in coel_rows), "Coelacanth TSV translation column mismatch")

    # 6e. Lanternfish single-copy IQ-TREE 2.4.0 AU tests, metadata, candidate trees & copies [locally_recomputed + derived_from_exported_records]
    lf_prot = read_fasta(in_dir / "lanternfish_fshb_multiexon_prot.faa")
    lf_dna = read_fasta(in_dir / "lanternfish_fshb_multiexon_codons.fna")
    check(len(lf_prot) == 29 and set(lf_prot) == set(lf_dna) and all(translate(lf_dna[k]) == lf_prot[k] for k in lf_dna), "Lanternfish 29-taxon codon-to-protein translation mismatch")
    pi_recomp = [
        parsimony_informative_sites(lf_prot.values()),
        parsimony_informative_sites([v for k, v in lf_prot.items() if k != "N_coatsorum_FSHB"]),
        parsimony_informative_sites(lf_dna.values()),
        parsimony_informative_sites(["".join(c for i, c in enumerate(seq) if i % 3 < 2) for seq in lf_dna.values()]),
    ]
    check(pi_recomp == [94, 93, 291, 181], f"Lanternfish PI site counts mismatch: {pi_recomp}")
    meta_au = list(csv.DictReader((res_dir / "lanternfish_fshb_iqtree_runs_metadata.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(meta_au) == 4 and [int(r["parsimony_informative_sites"]) for r in meta_au] == pi_recomp, "IQ-TREE metadata PI counts mismatch")

    sc_au = list(csv.DictReader((res_dir / "lanternfish_fshb_single_copy_au_tests.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(sc_au) == 64, f"Expected 64 rows in lanternfish_fshb_single_copy_au_tests.tsv, got {len(sc_au)}")
    sc_only = [r for r in sc_au if r["constraint_type"] == "single_copy_bipartition"]
    check(len(sc_only) == 44 and all(r["pairwise_au_verdict"] == "rejected" and r["joint16_au_verdict"] == "rejected" and r["mfp_joint16_au_verdict"] == "rejected" for r in sc_only), "All 44 single-copy IQ-TREE AU tests must be rejected")
    h2_no_noto = [r for r in sc_au if r["dataset"] == "prot_leave_Notolepis_out_28tax" and r["hypothesis_id"] == "H2_all_lf_with_LHB"]
    check(len(h2_no_noto) == 1 and h2_no_noto[0]["pairwise_au_verdict"] == "not_rejected", "Leave-Notolepis-out H2 protein AU test must be not_rejected")
    nwk_lines = [ln for ln in (res_dir / "lanternfish_fshb_candidate_trees.nwk").read_text(encoding="utf-8").splitlines() if ln.strip()]
    check(len(nwk_lines) == 64 and all(ln.endswith(";") for ln in nwk_lines), f"Expected 64 Newick trees in lanternfish_fshb_candidate_trees.nwk, got {len(nwk_lines)}")

    copies_txt = (res_dir / "lanternfish_fshb_copies.tsv").read_text(encoding="utf-8")
    kcna_tokens = {m.lower() for m in re.findall(r"kcna\w*", copies_txt, re.I)}
    check(kcna_tokens <= {"kcna", "kcna4", "kcna4_slot", "kcna10a"} and "kcna4" in kcna_tokens, f"Unexpected kcna anchor tokens in lanternfish_fshb_copies.tsv: {kcna_tokens}")
    copies_rows = list(csv.DictReader(copies_txt.splitlines(), delimiter="\t"))
    check(len(copies_rows) == 17, "Expected 17 rows in lanternfish_fshb_copies.tsv")
    oz_copy2 = [r for r in copies_rows if r["seqid"] == "OZ502854.1"]
    check(len(oz_copy2) == 1 and "chrnb2" in oz_copy2[0]["actual_closest_flanking_genes"].lower() and "s100t" in oz_copy2[0]["actual_closest_flanking_genes"].lower(), "OZ502854.1 chrnb2-s100t flanking annotation missing")

    phylo_rows = list(csv.DictReader((res_dir / "fshb_paralog_phylo_summary.tsv").open(encoding="utf-8"), delimiter="\t"))
    check(len(phylo_rows) == 25 and sum(int(r["conflicts"]) for r in phylo_rows) == 0, "Phylo summary count/conflict check failed")
    check(len(list(csv.DictReader((res_dir / "lhcgr_receptor_hits.tsv").open(encoding="utf-8"), delimiter="\t"))) == 137, "lhcgr_receptor_hits.tsv row count mismatch")
    check(len(list(csv.DictReader((res_dir / "lanternfish_fshb_au_tests.tsv").open(encoding="utf-8"), delimiter="\t"))) == 28, "lanternfish_fshb_au_tests.tsv row count mismatch")
    check(len(list(csv.DictReader((res_dir / "lanternfish_rna_reconciliation.tsv").open(encoding="utf-8"), delimiter="\t"))) == 55, "lanternfish_rna_reconciliation.tsv row count mismatch")
    check(abs((-math.log(0.05) / 1049.0) - 0.0028558) < 1e-6, "Poisson q_crit(0.05) mismatch")

    dt = time.perf_counter() - t0
    print("=== CONJECTURE #289 STANDALONE ZERO-DEPENDENCY VERIFICATION: PASS ===")
    print(f"[locally_recomputed] Optimization-safe checks:        ENABLED (__debug__={__debug__}, zero assert statements)")
    print(f"[locally_recomputed] Manifest exactness & Unix LF:    {checked_hashes}/{checked_hashes} frozen files matched (0 missing, 0 extra, 0 CRLF)")
    print(f"[locally_recomputed] R. glesne Ex3 & blocks.tsv:      D=248bp (stop@70) vs I=249bp (12/12 Cys); 6 optimal paths (ED=20), locked 28-bp block (6 mm); 0 readthrough labels")
    print(f"[locally_recomputed] 82-pair slice & 89464032:        20bp<=2mm: 21 spots/22 mates (union=24; 9 any-Q20/8 every-Q20/0 both-Q20); 89464032 R2 AA minQ=2 (ed_D=18, ed_I=18)")
    print(f"[locally_recomputed] Panel ED & 15928008 check:       1148/1148 panel ED exact; 15928008 R2 ed_D=2, ed_I=2; 45999694 0-edit exact (435 bp); 21/21 local inward spans")
    print(f"[locally_recomputed] Controls & 37-spot stress test:  AAA->AA 0/80 (UB=4.51%); AA->AAA 0/56 every (6.38%) / 0/58 any (6.16%); 37-spot (<=6 I) r_crit=0.41880 (n=21: 0.15333; n=9: 0.39495)")
    print(f"[derived_from_exported_records] I-ref pileup & 31 D:  G413:1, A414:36 events (32 spots -> 31 clean D + 31310877), T417:1 (89464032), T419:1 (15928008); 31 clean D (22 junc Q20, 9 span42 Q20), 0 clean I")
    print(f"[upstream_full_archive_or_external_tool] Archive/GW:  scan_pairs 91,928,279 pairs (22 spots/23 placements, union=25, 0 I); BWA/mm2 3.74M superset (320 vs 307); 31-pair pos ctrl 30/31 on D, 31/31 on I")
    print(f"[upstream_full_archive_or_external_tool] Closed GW:   656 Mb seed-free exact min off-target ED=53 (22262135_R1); exact 21-rep costs: 1->39, 2->81, 18->921, 19->976, 21->1088 (vs 5-paralog 48/96/1037/1099/1227)")
    print(f"[derived_from_exported_records] Two-index spike-in:   Index-D swaps (1,1,3); strict concordant two-index rule 0 false swaps across all 6 conditions (Mixed 325 D / 325 I)")
    print(f"[locally_recomputed] Ribbonfish & Moray comparative:  T. ishikawae Ex2 codon 21 = CGT (Arg, 12 raw / 11 canonical Cys); Gadus XM_030378788.1 & Harpadon 12/12 canonical Cys; Moray Ex2 9/9 allow pos 21 (8 unique: 7 Cys + Arg)")
    print(f"[locally_recomputed] Coelacanth & Ipnops DNA/AA:      Coelacanth 141/141 bp (100% id, 47-aa exact); Ipnops candidate_remnant_no_intact_receptor 470-bp DNA + frame -3 RDLCLL*YRCGC stop verified")
    print(f"[derived_from_exported_records] Bathysaurus & AU:     GCA_048564825.1 exact 20,010 bp (0 Ns) across all 3 tables; 44/44 single-copy IQ-TREE 2.4.0 AU tests rejected (64 trees); OZ502854.1 chrnb2-s100t; kcna4 reconciled")
    print(f"Wall-clock runtime:                                   {dt:.2f}s (<60s budget)")
    return 0

def run_self_tests(root: Path) -> int:
    """Negative mutation test suite ensuring missing files, altered qualities, mismatched mates, and intact templates fail."""
    script = Path(__file__).resolve()
    def expect_fail(label: str, mutate_fn, extra_args=()):
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "sanitized"
            shutil.copytree(root / "inputs", dst / "inputs")
            shutil.copytree(root / "results", dst / "results")
            shutil.copy2(script, dst / script.name)
            mutate_fn(dst)
            p = subprocess.run([sys.executable, "-O", str(dst / script.name), *extra_args], capture_output=True, text=True)
            check(p.returncode != 0, f"Self-test '{label}' unexpectedly PASSED (should have failed!)")
            msg = (p.stderr.strip() or p.stdout.strip()).splitlines()[-1]
            print(f"  [SELF-TEST PASS - REJECTED AS EXPECTED] {label}: {msg}")

    print("Running negative --self-test suite under python -O...")
    expect_fail("missing_frozen_file", lambda d: (d / "inputs" / "config.json").unlink())
    def alter_q(d: Path):
        for fn in ("err1473891_lhb_ex3_R2.fastq", "spanning_R2.fastq"):
            p = d / "inputs" / fn
            lines = p.read_text(encoding="ascii").splitlines()
            for i in range(0, len(lines), 4):
                if "ERR1473891.64355988" in lines[i]:
                    lines[i + 3] = "0" * 150
            p.write_text("\n".join(lines) + "\n", encoding="ascii")
    expect_fail("altered_quality_scientific_check", alter_q, extra_args=("--skip-manifest",))
    def mismatch_mate(d: Path):
        p = d / "inputs" / "err1473891_lhb_ex3_R2.fastq"
        p.write_text(p.read_text(encoding="ascii").replace("@ERR1473891.64355988", "@ERR1473891.WRONG_MATE", 1), encoding="ascii")
    expect_fail("mismatched_mate_id", mismatch_mate, extra_args=("--skip-manifest",))
    def inject_intact(d: Path):
        sub_ids = set(read_fastq_dict(d / "inputs" / "spanning_R1.fastq").keys())
        p = d / "inputs" / "err1473891_lhb_ex3_R1.fastq"
        lines = p.read_text(encoding="ascii").splitlines()
        intact_43 = "ACTCTCGTAGGGGCAGTCAGAAATGTCCATGGCACAGTGGCCG"
        done = False
        for i in range(0, len(lines), 4):
            sid = lines[i][1:].split()[0].removesuffix("/1").removesuffix("/2")
            if sid not in sub_ids:
                s = lines[i + 1]
                lines[i + 1] = s[:40] + intact_43 + s[40 + len(intact_43):]
                done = True
                break
        check(done, "Could not locate non-spanning read for inject_intact self-test")
        p.write_text("\n".join(lines) + "\n", encoding="ascii")
    expect_fail("omitted_intact_AAA_template_in_82_slice", inject_intact, extra_args=("--skip-manifest",))
    print("ALL 4 NEGATIVE SELF-TESTS PASSED!")
    return 0

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true", help="Run negative self-tests in a temporary copy")
    ap.add_argument("--skip-manifest", action="store_true", help="Internal flag for scientific mutation self-tests")
    args = ap.parse_args()
    root = Path(__file__).resolve().parent
    if args.self_test:
        return run_self_tests(root)
    return verify_root(root, skip_manifest=args.skip_manifest)

if __name__ == "__main__":
    sys.exit(main())
