"""Exact fraction arithmetic for polyamine-diacid repeat chains and YgiB masses.

Python >=3.10 standard library only. Zero external dependencies and zero bare asserts.
"""
from __future__ import annotations

import bisect
from fractions import Fraction
from itertools import product


class CheckError(ValueError):
    """Raised when an explicit verification guard fails."""


def require(condition: bool, message: str) -> None:
    """Explicit runtime guard immune to python -O optimization."""
    if not condition:
        raise CheckError(message)


# Exact monoisotopic neutral masses (Da) from frozen decimal literals.
mass_h = Fraction("1.00782503223")
mass_n = Fraction("14.00307400443")
mass_o = Fraction("15.99491461957")
proton_mass = Fraction("1.00727646662")
iso_step = Fraction("1.00335483507")

water_mass = 2 * mass_h + mass_o
nh3_mass = mass_n + 3 * mass_h
spermidine_mass = 84 + 19 * mass_h + 3 * mass_n
repeat_mass = 132 + 21 * mass_h + 3 * mass_n + 3 * mass_o
cap_mass = spermidine_mass - water_mass
shift_4rep = cap_mass + 4 * repeat_mass
shift_3rep = cap_mass + 3 * repeat_mass

aa_masses: dict[str, Fraction] = {
    "G": Fraction("57.021463735"),
    "A": Fraction("71.037113805"),
    "S": Fraction("87.032028435"),
    "P": Fraction("97.052763875"),
    "V": Fraction("99.068413945"),
    "T": Fraction("101.047678505"),
    "C": Fraction("103.009184505"),
    "I": Fraction("113.084064015"),
    "L": Fraction("113.084064015"),
    "N": Fraction("114.042927470"),
    "D": Fraction("115.026943065"),
    "Q": Fraction("128.058577540"),
    "K": Fraction("128.094963015"),
    "E": Fraction("129.042593135"),
    "M": Fraction("131.040484645"),
    "H": Fraction("137.058911875"),
    "F": Fraction("147.068413945"),
    "R": Fraction("156.101111050"),
    "Y": Fraction("163.063328575"),
    "W": Fraction("186.079312980"),
}

smgg_mass = aa_masses["S"] + aa_masses["M"] + 2 * aa_masses["G"] + water_mass
tail_38_seq = "PKPATTTTVTRGGFGESVAKQSTMQRSATGTSSRSMGG"
ext_pktama = "PKTAMA"
ext_lktama = "LKTAMA"


def neutral_peptide_mass(seq: str) -> Fraction:
    """Exact monoisotopic neutral mass of an unmodified peptide sequence."""
    require(len(seq) > 0, "empty peptide sequence")
    total = water_mass
    for ch in seq:
        require(ch in aa_masses, f"unsupported amino acid: {ch}")
        total += aa_masses[ch]
    return total


def b_ion_mh(seq: str, extra_mass: Fraction = Fraction(0)) -> Fraction:
    """Exact singly protonated b-ion m/z for prefix sequence."""
    return neutral_peptide_mass(seq) - water_mass + extra_mass + proton_mass


def hits_frac(mzs_frac: list[Fraction], target: Fraction, tol_ppm: int) -> list[int]:
    """Return all peak indices within +-tol_ppm of target m/z."""
    eps = Fraction(tol_ppm, 10**6)
    lo = bisect.bisect_left(mzs_frac, target * (1 - eps))
    hi = bisect.bisect_right(mzs_frac, target * (1 + eps))
    return list(range(lo, hi))


def reference_mask(n: int) -> tuple[int, ...]:
    """Uniform alternating repeat oxygen mask: 0 followed by n copies of (1, 0)."""
    require(n >= 2, f"repeat count n must be >= 2, got {n}")
    return (0,) + (1, 0) * n


def swap_repeat2_mask(n: int) -> tuple[int, ...]:
    """Repeat-2 oxygen-swapped mask: 0100110 (n=3) or 010011010 (n=4)."""
    require(n >= 2, f"repeat count n must be >= 2, got {n}")
    return (0, 1, 0, 0, 1) + (1, 0) * (n - 2)


def mask_digits(mask: tuple[int, ...]) -> str:
    return "".join(str(b) for b in mask)


def in_blocks(mask: tuple[int, ...]) -> bool:
    """True when A0 carries 0 extra O and each (linker_i, amine_i) block sums to 1."""
    return (mask[0] == 0) and all(a + b == 1 for a, b in zip(mask[1::2], mask[2::2]))


def cuts(n: int, mask: tuple[int, ...]):
    """Yield (cut_label, side, neutral_mass) for all single-cut A/B cleavages."""
    require(
        len(mask) == 2 * n + 1 and sum(mask) == n and set(mask) <= {0, 1},
        f"invalid oxygen mask for n={n}: {mask}",
    )
    total = smgg_mass + cap_mass + n * repeat_mass
    for k in range(1, 2 * n + 1):
        extra = sum(mask[:k]) - (k // 2)
        if k % 2 == 1:
            label = "A" + str(k // 2)
            left = smgg_mass + cap_mass + (k // 2) * repeat_mass
        else:
            label = "B" + str(k // 2)
            left = smgg_mass + cap_mass + (k // 2) * repeat_mass - spermidine_mass
        left += extra * mass_o
        yield label, "tail", left
        yield label, "chain", total - left


def two_cut_a3_minus_b1_neutral(n: int, mask: tuple[int, ...]) -> Fraction:
    """Exact neutral mass of two-cut internal ion A3 - B1 under an arbitrary oxygen mask."""
    require(n >= 4, f"A3 - B1 requires n >= 4, got {n}")
    tail_masses = {label: mass for label, side, mass in cuts(n, mask) if side == "tail"}
    return tail_masses["A3"] - tail_masses["B1"]


def evaluate_cuts(
    mzs_frac: list[Fraction],
    n: int,
    mask: tuple[int, ...],
    tol_ppm: int,
    charges: tuple[int, ...] = (1, 2),
    min_mz: int = 100,
    max_mz: int = 1800,
    loss_dm: Fraction = Fraction(0),
) -> list[tuple[str, str, int, Fraction, Fraction, int]]:
    """Match all single-cut ions against sorted Fraction m/z centroids."""
    out: list[tuple[str, str, int, Fraction, Fraction, int]] = []
    for label, side, mass_val in cuts(n, mask):
        adj_mass = mass_val + loss_dm
        for q in charges:
            theory = adj_mass / q + proton_mass
            if min_mz <= theory <= max_mz:
                for idx in hits_frac(mzs_frac, theory, tol_ppm):
                    out.append((label, side, q, theory, mzs_frac[idx], idx))
    return out


def score_cuts(ev: list[tuple[str, str, int, Fraction, Fraction, int]]) -> tuple[int, int]:
    """Return (distinct_matched_sides, complete_1plus_complementary_pairs)."""
    sides = {(label, side) for label, side, *_ in ev}
    tail_1 = {label for label, side, q, *_ in ev if side == "tail" and q == 1}
    chain_1 = {label for label, side, q, *_ in ev if side == "chain" and q == 1}
    return len(sides), len(tail_1 & chain_1)


def displacement_intervals(
    mzs_frac: list[Fraction],
    n: int,
    tol_ppm: int,
    charges: tuple[int, ...] = (1, 2),
) -> list[tuple[Fraction, Fraction, tuple[str, str]]]:
    """Exact closed displacement intervals d where a B-cut ion hits a peak within +-tol_ppm."""
    eps = Fraction(tol_ppm, 10**6)
    spans: list[tuple[Fraction, Fraction, tuple[str, str]]] = []
    for label, side, mass_val in cuts(n, reference_mask(n)):
        if not label.startswith("B"):
            continue
        sign = 1 if side == "chain" else -1
        for peak in mzs_frac:
            for q in charges:
                low = max(Fraction(100), peak / (1 + eps))
                high = peak / (1 - eps)
                if low > high:
                    continue
                end_a = sign * (q * (low - proton_mass) - mass_val)
                end_b = sign * (q * (high - proton_mass) - mass_val)
                spans.append((min(end_a, end_b), max(end_a, end_b), (label, side)))
    return spans


def interval_support(spans: list[tuple[Fraction, Fraction, tuple[str, str]]], d: Fraction) -> int:
    """Count distinct B-cut (label, side) pairs supported at displacement d."""
    return len({key for lo, hi, key in spans if lo <= d <= hi})


def max_off_center_support(spans: list[tuple[Fraction, Fraction, tuple[str, str]]]) -> int:
    """Exact maximum B-cut support across [-35, -0.05] U [0.05, 35] Da via endpoint sweep."""
    best = -1
    for dom_lo, dom_hi in [(-Fraction(35), -Fraction(1, 20)), (Fraction(1, 20), Fraction(35))]:
        pts = {dom_lo, dom_hi} | {
            v for lo, hi, _ in spans for v in (lo, hi) if dom_lo <= v <= dom_hi
        }
        for t in pts:
            val = interval_support(spans, t)
            if val > best:
                best = val
    return best


def enumerate_oxygen_masks(
    mzs_frac: list[Fraction],
    n: int,
    tol_ppm: int,
    unrestricted: bool,
) -> dict[str, object]:
    """Exhaustively evaluate all binary oxygen masks with sum == n."""
    ref_ev = evaluate_cuts(mzs_frac, n, reference_mask(n), tol_ppm, charges=(1, 2))
    ref_key = [(a, b, q, t, h) for a, b, q, t, h, _ in ref_ev]
    models = [
        mk
        for mk in product((0, 1), repeat=2 * n + 1)
        if sum(mk) == n and (unrestricted or in_blocks(mk))
    ]
    scored = {}
    for mk in models:
        ev = evaluate_cuts(mzs_frac, n, mk, tol_ppm, charges=(1, 2))
        scored[mk] = (score_cuts(ev)[0], [(a, b, q, t, h) for a, b, q, t, h, _ in ev])
    best_max = max(val[0] for val in scored.values())
    maximizers = sum(1 for val in scored.values() if val[0] == best_max)
    same_masks = sorted(mask_digits(mk) for mk, val in scored.items() if val[1] == ref_key)
    return {
        "count": len(models),
        "max": best_max,
        "maximizers": maximizers,
        "identical_count": len(same_masks),
        "identical_masks": ",".join(same_masks),
    }


def paired_shift_intersection(
    m_obs_38: Fraction,
    m_obs_44: Fraction,
    m_unmod_38: Fraction,
    m_unmod_44: Fraction,
    eps_lo_ppm: Fraction,
    eps_hi_ppm: Fraction,
) -> dict[str, object]:
    """Exact Section 4.2 paired 38-mer / 44-mer common-shift interval intersection."""
    eps_lo = eps_lo_ppm / Fraction(10**6)
    eps_hi = eps_hi_ppm / Fraction(10**6)
    m38_lo = m_obs_38 / (1 + eps_hi)
    m38_hi = m_obs_38 / (1 + eps_lo)
    m44_lo = m_obs_44 / (1 + eps_hi)
    m44_hi = m_obs_44 / (1 + eps_lo)

    s38_lo = m38_lo - m_unmod_38
    s38_hi = m38_hi - m_unmod_38
    s44_lo = m44_lo - m_unmod_44
    s44_hi = m44_hi - m_unmod_44

    inter_lo = max(s38_lo, s44_lo)
    inter_hi = min(s38_hi, s44_hi)
    nonempty = inter_lo <= inter_hi
    gap = Fraction(0) if nonempty else (inter_lo - inter_hi)
    obs_inc = m_obs_44 - m_obs_38
    exp_inc = m_unmod_44 - m_unmod_38
    inc_res = obs_inc - exp_inc
    contains_4rep = bool(nonempty and (inter_lo <= shift_4rep <= inter_hi))
    return {
        "s38_lo": s38_lo,
        "s38_hi": s38_hi,
        "s44_lo": s44_lo,
        "s44_hi": s44_hi,
        "nonempty": nonempty,
        "inter_lo": inter_lo if nonempty else None,
        "inter_hi": inter_hi if nonempty else None,
        "gap_da": gap,
        "obs_inc": obs_inc,
        "exp_inc": exp_inc,
        "inc_residual": inc_res,
        "contains_4rep": contains_4rep,
    }
