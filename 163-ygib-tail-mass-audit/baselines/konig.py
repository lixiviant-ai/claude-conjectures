"""Pure-stdlib bipartite fragment graph builder, Hopcroft-Karp solver, and Konig bound verifier.

Python >=3.10 standard library only. Zero external dependencies and zero bare asserts.
"""
from __future__ import annotations

import bisect
from collections import deque

from baselines.chain_math import CheckError, require

mass_h_f = 1.00782503223
mass_n_f = 14.00307400443
mass_o_f = 15.99491461957
proton_f = 1.00727646662
water_f = 2.0 * mass_h_f + mass_o_f
iso_f = 1.00335483507
spd_f = 84.0 + 19.0 * mass_h_f + 3.0 * mass_n_f
repeat_f = 132.0 + 21.0 * mass_h_f + 3.0 * mass_n_f + 3.0 * mass_o_f
cap_f = spd_f - water_f
shift_4rep_f = cap_f + 4.0 * repeat_f

aa_mass_f: dict[str, float] = {
    "G": 57.021463735,
    "A": 71.037113805,
    "S": 87.032028435,
    "P": 97.052763875,
    "V": 99.068413945,
    "T": 101.047678505,
    "C": 103.009184505,
    "I": 113.084064015,
    "L": 113.084064015,
    "N": 114.042927470,
    "D": 115.026943065,
    "Q": 128.058577540,
    "K": 128.094963015,
    "E": 129.042593135,
    "M": 131.040484645,
    "H": 137.058911875,
    "F": 147.068413945,
    "R": 156.101111050,
    "Y": 163.063328575,
    "W": 186.079312980,
}


def label_name(u: int, n_cleav: int) -> str:
    if u < n_cleav:
        return f"b{u + 1}"
    return f"y{u - n_cleav + 1}"


def build_bipartite_graph(
    seq: str,
    mzs: list[float],
    z_max: int,
    tol_ppm: float,
    mod_delta: float = 0.0,
    mod_pos_1based: int | None = None,
    nterm_delta: float = 0.0,
    mz_min: float = 400.0,
    mz_max: float = 2000.0,
) -> dict[str, object]:
    """Build exact 1-to-1 fragment-label-to-peak bipartite graph from sorted native m/z centroids."""
    seq_len = len(seq)
    require(seq_len >= 2, "sequence length must be >= 2")
    require(z_max >= 1, "z_max must be >= 1")
    prefix: list[float] = []
    acc = 0.0
    for ch in seq:
        require(ch in aa_mass_f, f"unknown residue: {ch}")
        acc += aa_mass_f[ch]
        prefix.append(acc)
    total_mass = water_f + prefix[-1] + nterm_delta + mod_delta
    if mod_delta != 0.0 and mod_pos_1based is None:
        mod_pos_1based = seq_len

    n_cleav = seq_len - 1
    b_masses = [prefix[i] + nterm_delta for i in range(n_cleav)]
    if mod_delta != 0.0 and mod_pos_1based is not None:
        for i in range(mod_pos_1based - 1, n_cleav):
            b_masses[i] += mod_delta
    y_masses = [total_mass - b_masses[n_cleav - 1 - i] for i in range(n_cleav)]
    all_masses = b_masses + y_masses

    n_left = 2 * n_cleav
    n_right = len(mzs)
    tol = tol_ppm * 1e-6

    adj_sets: list[set[int]] = [set() for _ in range(n_left)]
    adj_iso_sets: list[set[int]] = [set() for _ in range(n_left)]
    best_edge: dict[tuple[int, int], tuple[int, float, float, bool]] = {}

    for u, mass_val in enumerate(all_masses):
        for z in range(1, z_max + 1):
            t_mz = proton_f + mass_val / z
            if t_mz < mz_min or t_mz > mz_max:
                continue
            j0 = bisect.bisect_left(mzs, t_mz * (1.0 - tol))
            j1 = bisect.bisect_right(mzs, t_mz * (1.0 + tol))
            if j1 <= j0:
                continue
            tp = t_mz + iso_f / z
            jp0 = bisect.bisect_left(mzs, tp * (1.0 - tol))
            jp1 = bisect.bisect_right(mzs, tp * (1.0 + tol))
            has_p1 = jp1 > jp0
            for v in range(j0, j1):
                adj_sets[u].add(v)
                ppm_err = (mzs[v] / t_mz - 1.0) * 1e6
                prev = best_edge.get((u, v))
                if prev is None or abs(ppm_err) < abs(prev[2]):
                    best_edge[(u, v)] = (z, t_mz, ppm_err, has_p1)

    for (u, v), info in best_edge.items():
        if info[3]:
            adj_iso_sets[u].add(v)

    adj = [sorted(s) for s in adj_sets]
    adj_iso = [sorted(s) for s in adj_iso_sets]
    edges = [[u, v] for u in range(n_left) for v in adj[u]]
    return {
        "n_left": n_left,
        "n_right": n_right,
        "n_cleav": n_cleav,
        "adj": adj,
        "adj_iso": adj_iso,
        "edges": edges,
        "best_edge": best_edge,
    }


def hopcroft_karp_and_konig_cover(
    n_left: int,
    n_right: int,
    adj: list[list[int]],
) -> tuple[list[list[int]], list[int], list[int]]:
    """Compute exact maximum bipartite matching and Konig minimum vertex cover."""
    inf = 10**9
    match_l = [-1] * n_left
    match_r = [-1] * n_right
    dist = [0] * n_left

    def bfs() -> bool:
        q: deque[int] = deque()
        found = False
        for u in range(n_left):
            if match_l[u] == -1:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = inf
        while q:
            u = q.popleft()
            for v in adj[u]:
                u2 = match_r[v]
                if u2 == -1:
                    found = True
                elif dist[u2] == inf:
                    dist[u2] = dist[u] + 1
                    q.append(u2)
        return found

    def dfs(u: int) -> bool:
        for v in adj[u]:
            u2 = match_r[v]
            if u2 == -1 or (dist[u2] == dist[u] + 1 and dfs(u2)):
                match_l[u] = v
                match_r[v] = u
                return True
        dist[u] = inf
        return False

    while bfs():
        for u in range(n_left):
            if match_l[u] == -1:
                dfs(u)

    vis_l = [False] * n_left
    vis_r = [False] * n_right
    q_alt: deque[int] = deque()
    for u in range(n_left):
        if match_l[u] == -1:
            vis_l[u] = True
            q_alt.append(u)
    while q_alt:
        u = q_alt.popleft()
        for v in adj[u]:
            if match_l[u] != v and not vis_r[v]:
                vis_r[v] = True
                u2 = match_r[v]
                if u2 != -1 and not vis_l[u2]:
                    vis_l[u2] = True
                    q_alt.append(u2)

    cover_left = [u for u in range(n_left) if not vis_l[u]]
    cover_right = [v for v in range(n_right) if vis_r[v]]
    matching = [[u, match_l[u]] for u in range(n_left) if match_l[u] != -1]
    edges = [[u, v] for u in range(n_left) for v in adj[u]]
    verify_konig_bound(n_left, n_right, edges, matching, cover_left, cover_right)
    return matching, cover_left, cover_right


def verify_konig_bound(
    n_left: int,
    n_right: int,
    edges: list[list[int]],
    matching: list[list[int]],
    cover_left: list[int],
    cover_right: list[int],
) -> int:
    """Independently verify matching validity, vertex-cover validity, and Konig equality |M| == |C|."""
    edge_set: set[tuple[int, int]] = set()
    for pair in edges:
        require(len(pair) == 2, f"malformed edge: {pair}")
        u, v = int(pair[0]), int(pair[1])
        require(0 <= u < n_left and 0 <= v < n_right, f"edge out of bounds: ({u}, {v})")
        edge_set.add((u, v))

    used_l: set[int] = set()
    used_r: set[int] = set()
    for pair in matching:
        require(len(pair) == 2, f"malformed matching edge: {pair}")
        u, v = int(pair[0]), int(pair[1])
        require((u, v) in edge_set, f"matching edge ({u}, {v}) not in bipartite graph")
        require(u not in used_l, f"duplicate left vertex {u} in matching")
        require(v not in used_r, f"duplicate right vertex {v} in matching")
        used_l.add(u)
        used_r.add(v)

    cl_set: set[int] = set()
    for u in cover_left:
        ui = int(u)
        require(0 <= ui < n_left, f"cover_left vertex out of bounds: {ui}")
        require(ui not in cl_set, f"duplicate cover_left vertex: {ui}")
        cl_set.add(ui)

    cr_set: set[int] = set()
    for v in cover_right:
        vi = int(v)
        require(0 <= vi < n_right, f"cover_right vertex out of bounds: {vi}")
        require(vi not in cr_set, f"duplicate cover_right vertex: {vi}")
        cr_set.add(vi)

    for u, v in edge_set:
        if (u not in cl_set) and (v not in cr_set):
            raise CheckError(f"bipartite edge ({u}, {v}) uncovered by vertex cover")

    cover_size = len(cl_set) + len(cr_set)
    match_size = len(matching)
    require(
        cover_size == match_size,
        f"Konig duality violated: cover_size={cover_size} != matching_size={match_size}",
    )
    return match_size


def find_mz_range(mzs: list[float], target: float, tol_ppm: float) -> range:
    """Return sorted centroid index range within +-tol_ppm of target m/z."""
    eps = tol_ppm * 1e-6
    return range(
        bisect.bisect_left(mzs, target * (1.0 - eps)),
        bisect.bisect_right(mzs, target * (1.0 + eps)),
    )


def build_filtered_graph(
    seq: str,
    mzs: list[float],
    z_max: int,
    tol_ppm: float,
    mod_delta: float = 0.0,
    mod_pos_1based: int | None = None,
    veto_predecessor: bool = False,
    veto_interleaving: bool = False,
    mz_min: float = 400.0,
    mz_max: float = 2000.0,
) -> tuple[dict[str, set[int]], dict[str, set[int]]]:
    """Build ordinary and isotope-filtered label->peak maps with optional charge/predecessor vetoes."""
    seq_len = len(seq)
    if mod_pos_1based is None:
        mod_pos_1based = seq_len
    prefix: list[float] = []
    acc = 0.0
    for ch in seq:
        require(ch in aa_mass_f, f"unknown residue: {ch}")
        acc += aa_mass_f[ch]
        prefix.append(acc)
    total_mass = water_f + prefix[-1] + mod_delta

    edges: dict[str, set[int]] = {}
    paired: dict[str, set[int]] = {}
    for cut in range(1, seq_len):
        b_mass = prefix[cut - 1] + (mod_delta if cut >= mod_pos_1based else 0.0)
        y_mass = total_mass - b_mass
        for label, m_val in ((f"b{cut}", b_mass), (f"y{seq_len - cut}", y_mass)):
            for z in range(1, z_max + 1):
                u = proton_f + m_val / z
                if u < mz_min or u > mz_max:
                    continue
                hits = find_mz_range(mzs, u, tol_ppm)
                if not hits:
                    continue
                has_p1 = bool(find_mz_range(mzs, u + iso_f / z, tol_ppm))
                has_m1 = veto_predecessor and bool(find_mz_range(mzs, u - iso_f / z, tol_ppm))
                has_alias = False
                if veto_interleaving and has_p1 and not has_m1:
                    for h in range(2, z_max // z + 1):
                        if all(find_mz_range(mzs, u + iso_f * r / (z * h), tol_ppm) for r in range(1, h)):
                            has_alias = True
                            break
                for j in hits:
                    edges.setdefault(label, set()).add(j)
                    if has_p1 and not has_m1 and not has_alias:
                        paired.setdefault(label, set()).add(j)
    return edges, paired


def aug_matching(graph: dict[str, set[int]], exclude_peaks: tuple[int, ...] | set[int] = ()) -> dict[int, str]:
    """Deterministic maximum one-to-one matching (peak_idx -> label) skipping exclude_peaks."""
    exc = set(exclude_peaks)
    taken: dict[int, str] = {}

    def augment(lbl: str, visited: set[int]) -> bool:
        for pk in sorted(graph[lbl]):
            if pk in visited or pk in exc:
                continue
            visited.add(pk)
            if pk not in taken or augment(taken[pk], visited):
                taken[pk] = lbl
                return True
        return False

    for lbl in graph:
        augment(lbl, set())
    return taken


def aug_score(graph: dict[str, set[int]], exclude_peaks: tuple[int, ...] | set[int] = ()) -> int:
    """Cardinality of maximum one-to-one matching skipping exclude_peaks."""
    return len(aug_matching(graph, exclude_peaks))


def open_site_scores_fast(
    seq: str,
    mzs: list[float],
    z_max: int,
    tol_ppm: float,
    mod_delta: float,
    veto_predecessor: bool = False,
) -> tuple[list[int], list[int], int]:
    """Compute exact mono and paired max-matching scores across all sites pos=1..L in O(L) ion builds."""
    seq_len = len(seq)
    prefix: list[float] = []
    acc = 0.0
    for ch in seq:
        acc += aa_mass_f[ch]
        prefix.append(acc)
    total_mass = water_f + prefix[-1] + mod_delta

    def ion_hits(m_val: float) -> tuple[set[int], set[int]]:
        e_set: set[int] = set()
        p_set: set[int] = set()
        for z in range(1, z_max + 1):
            u = proton_f + m_val / z
            if u < 400.0 or u > 2000.0:
                continue
            hits = find_mz_range(mzs, u, tol_ppm)
            if not hits:
                continue
            has_p1 = bool(find_mz_range(mzs, u + iso_f / z, tol_ppm))
            has_m1 = veto_predecessor and bool(find_mz_range(mzs, u - iso_f / z, tol_ppm))
            for j in hits:
                e_set.add(j)
                if has_p1 and not has_m1:
                    p_set.add(j)
        return e_set, p_set

    b_unmod = {}
    b_shift = {}
    y_unmod = {}
    y_shift = {}
    for cut in range(1, seq_len):
        bm0 = prefix[cut - 1]
        bm1 = bm0 + mod_delta
        ym1 = total_mass - bm0
        ym0 = total_mass - bm1
        b_unmod[cut] = ion_hits(bm0)
        b_shift[cut] = ion_hits(bm1)
        y_shift[seq_len - cut] = ion_hits(ym1)
        y_unmod[seq_len - cut] = ion_hits(ym0)

    mono_scores: list[int] = []
    pair_scores: list[int] = []
    term_pair_labels: list[str] = []
    for pos in range(1, seq_len + 1):
        gm: dict[str, set[int]] = {}
        gp: dict[str, set[int]] = {}
        for cut in range(1, seq_len):
            be, bp = b_shift[cut] if cut >= pos else b_unmod[cut]
            yk = seq_len - cut
            ye, yp = y_unmod[yk] if cut >= pos else y_shift[yk]
            if be:
                gm[f"b{cut}"] = be
            if bp:
                gp[f"b{cut}"] = bp
            if ye:
                gm[f"y{yk}"] = ye
            if yp:
                gp[f"y{yk}"] = yp
        mono_scores.append(aug_score(gm))
        pair_scores.append(aug_score(gp))
        if pos == seq_len:
            term_pair_labels = list(gp.keys())

    lo = max([int(lbl[1:]) + 1 if lbl[0] == "b" else seq_len - int(lbl[1:]) + 1 for lbl in term_pair_labels] + [1])
    return mono_scores, pair_scores, lo
