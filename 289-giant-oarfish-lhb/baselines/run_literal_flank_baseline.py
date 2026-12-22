#!/usr/bin/env python3
"""
Standard-library literal-flank baseline scanner for Conjecture #289 (Regalecus glesne LHB Exon 3).

Reads exact 15/20/25 bp flanks directly around OMLC01070958.1 [413, 415) (AA vs AAA) from
../inputs/locus.fa and scans paired FASTQ files (default: ../inputs/err1473891_lhb_ex3_R1.fastq
and R2.fastq, or full ERR1473891 paired FASTQ/FASTQ.GZ archives).
Requires Python 3.10+ standard library only.
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="ascii") if path.suffix == ".gz" else path.open("r", encoding="ascii")


def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def load_scaffold(fasta_path: Path, target_id: str) -> str:
    name, buf = None, []
    with fasta_path.open("r", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                if name == target_id:
                    return "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name == target_id and line.strip():
                buf.append(line.strip())
    if name == target_id:
        return "".join(buf).upper()
    raise KeyError(f"Missing scaffold {target_id} in {fasta_path}")


def iter_pairs(r1: Path, r2: Path):
    with open_text(r1) as f1, open_text(r2) as f2:
        while True:
            h1, h2 = f1.readline(), f2.readline()
            if not h1 and not h2:
                break
            s1, _, q1 = f1.readline().strip().upper(), f1.readline(), f1.readline().strip()
            s2, _, q2 = f2.readline().strip().upper(), f2.readline(), f2.readline().strip()
            spot1 = h1[1:].split()[0].removesuffix("/1").removesuffix("/2")
            spot2 = h2[1:].split()[0].removesuffix("/1").removesuffix("/2")
            if spot1 != spot2:
                raise ValueError(f"Mate mismatch: {spot1} vs {spot2}")
            yield spot1, s1, q1, s2, q2


def scan_flank(r1: Path, r2: Path, scaffold: str, flank_bp: int, min_phred: int = 20) -> dict:
    left = scaffold[413 - flank_bp : 413]
    right = scaffold[415 : 415 + flank_bp]
    total_pairs = 0
    counts = {
        "D_all": 0,
        "I_all": 0,
        "other": 0,
        "D_q20_any_spanning_mate": 0,
        "D_q20_every_spanning_mate": 0,
        "D_q20_both_mates_span_and_Q20": 0,
    }
    for _, s1, q1, s2, q2 in iter_pairs(r1, r2):
        total_pairs += 1
        hits = []
        for mate_idx, (s, q) in enumerate(((s1, q1), (s2, q2)), 1):
            for t, u in ((s, q), (rc(s), q[::-1])):
                idx_l = t.find(left)
                if idx_l < 0:
                    continue
                idx_r = t.find(right, idx_l + flank_bp)
                if idx_r < 0 or (idx_r - (idx_l + flank_bp)) > 10:
                    continue
                mid = t[idx_l + flank_bp : idx_r]
                mq = ord(min(u[idx_l : idx_r + flank_bp])) - 33
                hits.append((mate_idx, mid, mq))
                break
        if not hits:
            continue
        mids = {h[1] for h in hits}
        if len(mids) != 1:
            counts["other"] += 1
            continue
        mid = next(iter(mids))
        if mid == "AA":
            counts["D_all"] += 1
            if max(h[2] for h in hits) >= min_phred:
                counts["D_q20_any_spanning_mate"] += 1
            if min(h[2] for h in hits) >= min_phred:
                counts["D_q20_every_spanning_mate"] += 1
                if len({h[0] for h in hits}) == 2:
                    counts["D_q20_both_mates_span_and_Q20"] += 1
        elif mid == "AAA":
            counts["I_all"] += 1
        else:
            counts["other"] += 1
    return {"flank_bp": flank_bp, "pairs_scanned": total_pairs, **counts}


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description="Literal 15/20/25 bp flank baseline scanner for Conjecture #289.")
    ap.add_argument("--locus", type=Path, default=root / "inputs" / "locus.fa")
    ap.add_argument("--r1", type=Path, default=root / "inputs" / "err1473891_lhb_ex3_R1.fastq")
    ap.add_argument("--r2", type=Path, default=root / "inputs" / "err1473891_lhb_ex3_R2.fastq")
    args = ap.parse_args()
    scaffold = load_scaffold(args.locus, "OMLC01070958.1")
    summary = [scan_flank(args.r1, args.r2, scaffold, fl) for fl in (15, 20, 25)]
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
