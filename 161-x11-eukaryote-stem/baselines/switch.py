#!/usr/bin/env python3
"""Compare all possible paired reads from two linear template panels (Python 3.10+)."""
import argparse
from collections import Counter
import hashlib
import json
from math import lcm
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    records = {}
    name = None
    for raw in Path(path).read_text(encoding="ascii").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if not line[1:].strip():
                raise ValueError(f"{path}: empty identifier")
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f"{path}: duplicate identifier {name}")
            records[name] = ""
        elif name is None:
            raise ValueError(f"{path}: missing FASTA header")
        else:
            records[name] += line.upper()
    if not records or any(not s or set(s) - set("ACGT") for s in records.values()):
        raise ValueError(f"{path}: expected nonempty ungapped DNA records with A/C/G/T only")
    return records


def enumerate_pairs(panel, span, r1, r2, strand, scale):
    # Every occurrence counts, even when multiple templates have identical sequence.
    raw, weighted = Counter(), Counter()
    for seq in panel.values():
        if strand == "reverse":
            seq = revcomp(seq)
        starts = len(seq) - span + 1
        mass = scale // starts
        for i in range(starts):
            end = i + span
            pair = (seq[i:i+r1], revcomp(seq[end-r2:end]))
            raw[pair] += 1
            weighted[pair] += mass
    return raw, weighted


def difference(left, right):
    if left == right:
        return None
    pair = min(k for k in left.keys() | right.keys() if left[k] != right[k])
    return dict(R1=pair[0], R2=pair[1], left=left[pair], right=right[pair])


def compare(left, right, r1, r2, spans, strands="forward"):
    if not left or len(left) != len(right):
        raise ValueError("panels must have the same positive number of records")
    lengths = [len(s) for p in (left, right) for s in p.values()]
    if not spans or min(r1, r2) < 1 or min(spans) < max(r1, r2) or max(spans) > min(lengths):
        raise ValueError("need positive read lengths and max(r1,r2) <= span <= shortest template")
    if strands not in ("forward", "reverse", "both"):
        raise ValueError("invalid strand setting")
    rows = []
    for span in sorted(set(spans)):
        # Common integer scale makes equal-template probabilities exact.
        scale = lcm(*(n - span + 1 for n in lengths))
        for strand in (("forward", "reverse") if strands == "both" else (strands,)):
            a, x = enumerate_pairs(left, span, r1, r2, strand, scale)
            b, y = enumerate_pairs(right, span, r1, r2, strand, scale)
            rows.append(dict(span=span, strand=strand,
                             starts=[sum(a.values()), sum(b.values())],
                             distinct_pairs=[len(a), len(b)],
                             first_count_difference=difference(a, b),
                             probability_denominator=scale * len(left),
                             first_probability_numerator_difference=difference(x, y)))
    def describe(panel):
        return [dict(id=k, length=len(v), sha256=hashlib.sha256(v.encode("ascii")).hexdigest())
                for k, v in panel.items()]
    return dict(r1=r1, r2=r2, panels=[describe(left), describe(right)],
                all_count_multisets_equal=all(t["first_count_difference"] is None for t in rows),
                template_probabilities_equal=all(
                    t["first_probability_numerator_difference"] is None for t in rows),
                strata=rows)


def demo():
    repeat = "GATTACA"
    left = {"ARB": "GGG"+repeat+"TTT", "CRD": "CCC"+repeat+"AAA"}
    right = {"ARD": "GGG"+repeat+"AAA", "CRB": "CCC"+repeat+"TTT"}
    return dict(synthetic=True, sequences=[left, right],
                **compare(left, right, 4, 4, [8, 9], "both"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panels", nargs="*", metavar="FASTA")
    parser.add_argument("--demo", action="store_true")
    parser.add_argument("--r1", type=int)
    parser.add_argument("--r2", type=int)
    parser.add_argument("--spans", help="comma-separated outer fragment lengths in bases")
    parser.add_argument("--strands", choices=["forward", "reverse", "both"])
    args = parser.parse_args()
    if args.demo:
        if args.panels or any(v is not None for v in (args.r1, args.r2, args.spans, args.strands)):
            parser.error("--demo is standalone")
        result = demo()
    else:
        if len(args.panels) != 2 or None in (args.r1, args.r2, args.spans):
            parser.error("provide LEFT.fa RIGHT.fa --r1 N --r2 N --spans N[,N,...], or --demo")
        try:
            result = compare(*map(read_fasta, args.panels), args.r1, args.r2,
                             [int(s) for s in args.spans.split(",")], args.strands or "forward")
        except (ValueError, OSError) as exc:
            parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
