#!/usr/bin/env python3
"""
Standalone stdlib module: oriented switch dynamic programming with Phred+33
quality masking, hidden S=A/M=C holdout, competing Q/sibling paralog collapse,
and exact two-sided Fisher / binomial tests for Claude Conjecture #40.

Zero third-party dependencies. Zero bare assert statements (python -I -O safe).
"""
import math

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def place_oriented_read(read_seq: str, read_qual: str, s_win: str, m_win: str):
    """Find best ungapped placement of read on oriented S/M window (both strands)."""
    s_u = s_win.upper()
    m_u = m_win.upper()
    r_u = read_seq.upper()
    best = None
    for strand, qseq, qqual in [("+", r_u, read_qual), ("-", revcomp(r_u), read_qual[::-1])]:
        lr = len(qseq)
        for off in range(-lr + 30, len(s_u) - 30 + 1):
            q0 = max(0, -off)
            t0 = max(0, off)
            ov = min(lr - q0, len(s_u) - t0)
            if ov < min(lr, len(s_u), 40):
                continue
            qs = qseq[q0:q0 + ov]
            qq = qqual[q0:q0 + ov]
            ss = s_u[t0:t0 + ov]
            ms = m_u[t0:t0 + ov]
            hits = sum(
                1 for a, b, c in zip(qs, ss, ms)
                if a == b or a == c or (b == "A" and c == "C" and a == "G")
            )
            cand = (hits, ov, strand, q0, q0 + ov, t0, t0 + ov, qs, qq, ss, ms)
            if best is None or cand[:2] > best[:2]:
                best = cand
    if best is None:
        raise ValueError("Unable to place read onto S/M window")
    _, ov, strand, q0, q1, t0, t1, qs, qq, ss, ms = best
    return {
        "strand": strand, "q0": q0, "q1": q1, "t0": t0, "t1": t1,
        "ov": ov, "qsub": qs, "qqual": qq, "s_crop": ss, "m_crop": ms,
    }


def score_oriented_switch(
    read_sub: str,
    qual_sub: str,
    s_crop: str,
    m_crop: str,
    competitors: dict = None,
    min_phred: int = 20,
    min_arm_votes: int = 3,
):
    """
    Exact O(L) prefix-sum oriented switch scorer holding out all S=A/M=C sites
    and Phred < min_phred bases from cut selection and whole-template scoring.
    Evaluates competing Q or sibling paralog templates on identical usable sites.
    """
    n = len(read_sub)
    if n < 2 or len(qual_sub) != n or len(s_crop) != n or len(m_crop) != n:
        raise ValueError("Mismatched crop lengths in switch scoring")
    sources = {"M": m_crop.upper(), "S": s_crop.upper()}
    if competitors:
        for k, seq in competitors.items():
            if len(seq) == n:
                sources[k] = seq.upper()

    q = read_sub.upper()
    s = sources["S"]
    m = sources["M"]
    ac_sites = [i for i in range(n) if s[i] == "A" and m[i] == "C"]
    ac_set = set(ac_sites)
    use = [
        i for i in range(n)
        if i not in ac_set
        and (ord(qual_sub[i]) - 33) >= min_phred
        and q[i] in "ACGT"
    ]
    use_set = set(use)
    if not use:
        raise ValueError("No usable bases after Phred and S=A/M=C masking")

    costs = {k: sum(1 for i in use if q[i] != seq[i]) for k, seq in sources.items()}
    best_pair_whole = min(costs["S"], costs["M"])
    best_all_whole = min(costs.values())

    w = [((q[i] == m[i]) - (q[i] == s[i])) if i in use_set else 0 for i in range(n)]
    total_votes = sum(abs(v) for v in w)
    prefix = 0
    left_votes = 0
    best_ms = None
    best_sm = None
    for k in range(1, n):
        prefix += w[k - 1]
        left_votes += abs(w[k - 1])
        if min(left_votes, total_votes - left_votes) < min_arm_votes:
            continue
        ms_cost = costs["S"] - prefix
        sm_cost = costs["M"] + prefix
        if best_ms is None or ms_cost < best_ms[0]:
            best_ms = (ms_cost, k)
        if best_sm is None or sm_cost < best_sm[0]:
            best_sm = (sm_cost, k)

    ac_counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
    ac_g_quals = []
    for i in ac_sites:
        b = q[i]
        ac_counts[b if b in ac_counts else "N"] += 1
        if b == "G":
            ac_g_quals.append(ord(qual_sub[i]) - 33)

    return {
        "length": n,
        "usable_bases": len(use),
        "costs_masked": costs,
        "best_pair_whole": best_pair_whole,
        "best_all_whole": best_all_whole,
        "ms_cost": best_ms[0] if best_ms else None,
        "ms_cut": best_ms[1] if best_ms else None,
        "ms_gain_pair": (best_pair_whole - best_ms[0]) if best_ms else None,
        "ms_gain_comp": (best_all_whole - best_ms[0]) if best_ms else None,
        "sm_cost": best_sm[0] if best_sm else None,
        "sm_cut": best_sm[1] if best_sm else None,
        "sm_gain_pair": (best_pair_whole - best_sm[0]) if best_sm else None,
        "sm_gain_comp": (best_all_whole - best_sm[0]) if best_sm else None,
        "ac_counts": ac_counts,
        "ac_g_max_phred": max(ac_g_quals) if ac_g_quals else None,
    }


def best_exact_crop_match(query_sub: str, full_ref: str):
    """Find minimum-mismatch ungapped crop of full_ref matching len(query_sub) (both strands)."""
    q = query_sub.upper()
    ref = full_ref.upper()
    L = len(q)
    if len(ref) < L:
        return None
    best = None
    for cand_ref in (ref, revcomp(ref)):
        for i in range(0, len(cand_ref) - L + 1):
            sub = cand_ref[i:i + L]
            mis = sum(1 for a, b in zip(q, sub) if a != b)
            if best is None or mis < best[0]:
                best = (mis, sub)
                if mis == 0:
                    return best
    return best


def exact_fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Exact two-sided Fisher test via integer hypergeometric combinations."""
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    denom = math.comb(n, c1)
    obs_num = math.comb(r1, a) * math.comb(r2, c)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    p_num = 0
    for x in range(lo, hi + 1):
        num = math.comb(r1, x) * math.comb(r2, c1 - x)
        if num <= obs_num:
            p_num += num
    return min(1.0, p_num / denom)


def exact_binomial_two_sided(k: int, n: int) -> float:
    """Exact two-sided binomial p-value at p = 0.5."""
    m = min(k, n - k)
    tail = sum(math.comb(n, i) for i in range(0, m + 1))
    p = 2.0 * tail / (1 << n)
    return min(1.0, p)
