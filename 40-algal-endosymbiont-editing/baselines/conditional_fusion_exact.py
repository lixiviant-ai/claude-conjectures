#!/usr/bin/env python3
"""
Standalone stdlib module: exact conditional permutation distribution for
within-stratum variant agreement (matching Audit Kit conditional.py arithmetic)
plus empirical independent-arm parental-frequency baseline.

Zero third-party dependencies. Zero bare assert statements (python -I -O safe).
"""
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, factorial


def _poly_mul(a: list, b: list) -> list:
    z = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            z[i + j] += x * y
    return z


def exact_block_match_counts(rows: list) -> list:
    """Exact permutation count vector for k = 0..n matches inside one stratum block."""
    n = len(rows)
    left = Counter(x for x, _ in rows)
    right = Counter(y for _, y in rows)
    r = [1]
    for c, m in left.items():
        l = right[c]
        r = _poly_mul(r, [comb(m, i) * comb(l, i) * factorial(i) for i in range(min(m, l) + 1)])
    counts = [0] * len(r)
    for k in reversed(range(len(r))):
        counts[k] = r[k] * factorial(n - k) - sum(comb(j, k) * counts[j] for j in range(k + 1, len(r)))
    if min(counts) < 0 or sum(counts) != factorial(n):
        raise ArithmeticError("Exact block permutation count check failed")
    return counts


def summarise_conditional_groups(groups: dict) -> dict:
    """Convolve exact permutation counts across strata and return exact summary."""
    observed = sum(1 for rows in groups.values() for x, y in rows if x == y)
    counts = [1]
    for rows in groups.values():
        counts = _poly_mul(counts, exact_block_match_counts(rows))
    total = sum(counts)
    exp = Fraction(sum(i * c for i, c in enumerate(counts)), total)
    p_eq = Fraction(counts[observed], total)
    p_ge = Fraction(sum(counts[observed:]), total)
    return {
        "n": sum(len(rows) for rows in groups.values()),
        "blocks": len(groups),
        "observed": observed,
        "expected": float(exp),
        "expected_fraction": exp,
        "minimum": next(i for i, c in enumerate(counts) if c > 0),
        "maximum": len(counts) - 1,
        "p_equal": float(p_eq),
        "p_at_least": float(p_ge),
    }


def empirical_independent_arm_baseline(rows_parental: list, total_resolved: int) -> dict:
    """
    Compute empirical expected variant agreement under independent-arm fusion
    using non-switch parental REF/ALT counts covering the same markers in the same library.
    """
    exp_sum = 0.0
    n_scored = 0
    for r in rows_parental:
        lr = int(r["left_parent_ref_reads"])
        la = int(r["left_parent_alt_reads"])
        rr = int(r["right_parent_ref_reads"])
        ra = int(r["right_parent_alt_reads"])
        if (lr + la) > 0 and (rr + ra) > 0:
            p_l = lr / (lr + la)
            p_r = rr / (rr + ra)
            exp_sum += p_l * p_r + (1.0 - p_l) * (1.0 - p_r)
            n_scored += 1
    if n_scored == 0:
        raise ValueError("No scored rows for empirical independent-arm baseline")
    scaled = exp_sum * (total_resolved / n_scored)
    return {
        "n_scored": n_scored,
        "raw_expected": exp_sum,
        "scaled_expected": scaled,
    }
