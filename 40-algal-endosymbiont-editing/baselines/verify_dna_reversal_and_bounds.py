#!/usr/bin/env python3
"""
Standalone stdlib module: exact Fig. 3b Poisson / Negative-Binomial q_05 recovery
thresholds, one-sided 95% Clopper-Pearson zero-event upper bounds, direct DNA
search verification on 29 RNA queries, and exact dynamic-programming paralog
panel support enumeration.

Zero third-party dependencies. Zero bare assert statements (python -I -O safe).
"""
import math


def poisson_q_threshold(mu: float, alpha: float = 0.05) -> float:
    return -math.log(alpha) / mu


def nb_q_threshold(mu: float, k: float, alpha: float = 0.05) -> float:
    return k * (alpha ** (-1.0 / k) - 1.0) / mu


def zero_event_upper_bound(n: int, alpha: float = 0.05) -> float:
    if n <= 0:
        raise ValueError("n must be positive")
    return 1.0 - (alpha ** (1.0 / n))


def exact_paralog_support_dp(
    molecules: list,
    target_source: str,
    t_start: int,
    t_end: int,
    min_contig: int,
    budget: int,
) -> dict:
    """
    Exact dynamic-programming enumerator for bounded-budget paralog panel support.
    Each molecule chooses 1 atom with additive nonnegative cost; total cost <= budget.
    Returns exact [min_molecules, max_molecules] and exact flip boundaries.
    """
    def supports(atom: dict) -> bool:
        if atom["source"] != target_source:
            return False
        for b0, b1 in atom["blocks"]:
            if min(b1, t_end) - max(b0, t_start) >= min_contig:
                return True
        return False

    mol_opts = []
    for mol in molecules:
        sup = [int(a["cost"]) for a in mol["atoms"] if supports(a)]
        non = [int(a["cost"]) for a in mol["atoms"] if not supports(a)]
        c_sup = min(sup) if sup else None
        c_non = min(non) if non else None
        mol_opts.append((c_sup, c_non))

    INF = 10**12
    dp = [INF] * (len(mol_opts) + 1)
    dp[0] = 0
    for c_sup, c_non in mol_opts:
        ndp = [INF] * (len(mol_opts) + 1)
        for k, cur in enumerate(dp):
            if cur >= INF:
                continue
            if c_non is not None and cur + c_non < ndp[k]:
                ndp[k] = cur + c_non
            if c_sup is not None and cur + c_sup < ndp[k + 1]:
                ndp[k + 1] = cur + c_sup
        dp = ndp

    feasible = [k for k, cost in enumerate(dp) if cost <= budget]
    if not feasible:
        return {"feasible": False, "min_molecules": None, "max_molecules": None}
    min_cost_zero = dp[0] if dp[0] < INF else None
    min_cost_ge1 = min((dp[k] for k in range(1, len(dp)) if dp[k] < INF), default=None)
    return {
        "feasible": True,
        "min_molecules": min(feasible),
        "max_molecules": max(feasible),
        "flip_budget_to_zero": min_cost_zero,
        "flip_budget_to_ge1": min_cost_ge1,
    }


def verify_direct_h_hit(query_seq: str, hit_row: dict) -> dict:
    """Recompute exact mismatches and identity of a DNA hit against its RNA query."""
    q0 = int(hit_row["q_start"])
    q1 = int(hit_row["q_end"])
    dna_sub = hit_row["aligned_dna_seq"].upper()
    q_sub = query_seq[q0:q1].upper()
    if len(q_sub) != len(dna_sub):
        raise ValueError(f"Aligned length mismatch for {hit_row['query_name']}: {len(q_sub)} vs {len(dna_sub)}")
    ov = len(q_sub)
    mis = sum(1 for a, b in zip(q_sub, dna_sub) if a != b)
    ident = (ov - mis) / ov
    return {"ov_len": ov, "mis": mis, "identity": ident}
