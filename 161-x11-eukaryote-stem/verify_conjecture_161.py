#!/usr/bin/env python3
"""Standalone zero-dependency verifier for Claude Conjecture #161 (161-x11-eukaryote-stem).

Runs under `python -B -I -O verify_conjecture_161.py` (Python 3.9+ stdlib only,
zero bare `assert` statements). Enforces exact frozen manifest membership, SHA-256,
pure Unix LF, compact FASTA slice cap (<64 KiB in inputs/), proxy provenance labeling,
and local-path hygiene, then verifies sequence-level reconstructions, full-backbone and
shortlist placement scores, pooling disagreement, ecological LOCO/null-reselection/Shenzhen
sensitivity from the purged replay matrix, and stored archive/Tier-2 summaries using four
explicit provenance labels:
  - computed_from_sequences
  - recomputed_from_supplied_scores
  - checked_against_stored_summary
  - upstream_analysis_required
Includes `--self-test` with 39 negative mutations covering every verification block.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import itertools
import json
import math
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any


FASTA_EXTS = (".fa", ".fna", ".fasta", ".fq", ".fastq")
MAX_INPUT_FASTA_BYTES = 64 * 1024
LOCAL_PATH_RE = re.compile(r"(?:[A-Za-z]:\\|/Users/|/home/)")
_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

_BASES = "TCAG"
_AA64 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON_TABLE = {_BASES[i >> 4] + _BASES[(i >> 2) & 3] + _BASES[i & 3]: _AA64[i] for i in range(64)}

PROV_SEQ = "computed_from_sequences"
PROV_SCORES = "recomputed_from_supplied_scores"
PROV_SUMMARY = "checked_against_stored_summary"
PROV_UPSTREAM = "upstream_analysis_required"


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"VERIFICATION_FAILED: {msg}")


def close(obs: float, exp: float, tol: float, label: str) -> None:
    if math.isnan(obs) or abs(obs - exp) > tol:
        raise SystemExit(
            f"VERIFICATION_FAILED: {label} mismatch: observed={obs} expected={exp} tol={tol}"
        )


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    check(len(fields) > 0 and len(rows) > 0, f"empty or missing header in {path.name}")
    return fields, rows


def read_fasta(path: Path) -> dict[str, str]:
    recs: dict[str, str] = {}
    name = None
    buf: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                recs[name] = "".join(buf).upper()
            name = line[1:].split()[0]
            check(name not in recs, f"duplicate FASTA record {name} in {path.name}")
            buf = []
        else:
            check(name is not None, f"sequence before header in {path.name}")
            buf.append(line)
    if name is not None:
        recs[name] = "".join(buf).upper()
    check(len(recs) > 0, f"empty FASTA {path.name}")
    return recs


def translate_frame(dna: str, frame: int) -> str:
    seq = dna[frame:]
    n = (len(seq) // 3) * 3
    return "".join(_CODON_TABLE.get(seq[i : i + 3], "X") for i in range(0, n, 3))


def sw_affine_local(q: str, r: str, match: int = 2, mis: int = -3, gopen: int = -5, gext: int = -2) -> tuple[int, int, int, int]:
    """Exact Gotoh affine-gap local alignment (gap length k penalty: gopen + (k - 1) * gext)."""
    m, n = len(q), len(r)
    neg = -10**9
    h_mat = [[0] * (n + 1) for _ in range(m + 1)]
    e_mat = [[neg] * (n + 1) for _ in range(m + 1)]
    f_mat = [[neg] * (n + 1) for _ in range(m + 1)]
    best_sc, best_i, best_j = 0, 0, 0
    for i in range(1, m + 1):
        qi = q[i - 1]
        hi, him1 = h_mat[i], h_mat[i - 1]
        ei = e_mat[i]
        fi, fim1 = f_mat[i], f_mat[i - 1]
        for j in range(1, n + 1):
            fval = fim1[j] + gext
            alt_f = him1[j] + gopen
            if alt_f > fval:
                fval = alt_f
            eval_ = ei[j - 1] + gext
            alt_e = hi[j - 1] + gopen
            if alt_e > eval_:
                eval_ = alt_e
            fi[j] = fval
            ei[j] = eval_
            sub = him1[j - 1] + (match if qi == r[j - 1] else mis)
            v = sub if sub > 0 else 0
            if fval > v:
                v = fval
            if eval_ > v:
                v = eval_
            hi[j] = v
            if v > best_sc:
                best_sc, best_i, best_j = v, i, j
    i, j = best_i, best_j
    matches = subs = gaps = 0
    state = "H"
    while i > 0 and j > 0:
        if state == "H":
            if h_mat[i][j] == 0:
                break
            sub = h_mat[i - 1][j - 1] + (match if q[i - 1] == r[j - 1] else mis)
            if h_mat[i][j] == sub:
                if q[i - 1] == r[j - 1]:
                    matches += 1
                else:
                    subs += 1
                i -= 1
                j -= 1
            elif h_mat[i][j] == f_mat[i][j]:
                state = "F"
            else:
                state = "E"
        elif state == "F":
            gaps += 1
            if f_mat[i][j] == h_mat[i - 1][j] + gopen:
                state = "H"
            i -= 1
        else:
            gaps += 1
            if e_mat[i][j] == h_mat[i][j - 1] + gopen:
                state = "H"
            j -= 1
    return best_sc, matches, subs, gaps


def best_ungapped_slide(query: str, ref: str) -> tuple[int, str, int]:
    """Best fixed-length ungapped match count, strand, and 1-based start on ref."""
    qlen = len(query)
    best = (-1, "+", 1)
    for strand, seq in (("+", ref), ("-", revcomp(ref))):
        for pos in range(len(seq) - qlen + 1):
            m = sum(1 for a, b in zip(query, seq[pos : pos + qlen]) if a == b)
            cand = (m, strand, pos + 1)
            if cand[0] > best[0]:
                best = cand
    return best


def prune_newick_leaf(edges_mod: Any, nwk_text: str, drop_taxon: str) -> str:
    graph, names = edges_mod.parse_newick(nwk_text)
    inv = {v: k for k, v in names.items()}
    check(drop_taxon in inv, f"cannot prune missing taxon {drop_taxon}")
    leaf = inv[drop_taxon]
    parent = next(iter(graph[leaf]))
    others = [node for node in graph[parent] if node != leaf]
    check(len(others) == 2, f"expected binary internal node while pruning {drop_taxon}")
    a, b = others
    del graph[leaf]
    del names[leaf]
    del graph[parent]
    graph[a].remove(parent)
    graph[b].remove(parent)
    graph[a].add(b)
    graph[b].add(a)
    root = next(node for node in graph if node not in names)

    def render(u: int, p: int) -> str:
        if u in names:
            return names[u]
        return "(" + ",".join(render(v, u) for v in sorted(graph[u] - {p})) + ")"

    return "(" + ",".join(render(v, root) for v in sorted(graph[root])) + ");"


def compute_scores_from_maps(
    edge_classes: dict[str, str],
    lnl_map: dict[str, Decimal],
) -> dict[str, Any]:
    check(set(edge_classes) == set(lnl_map), "edge set mismatch in score evaluation")
    groups = {g: sorted(e for e, c in edge_classes.items() if c == g) for g in ("stem", "archaeal", "crown")}
    check(len(groups["stem"]) == 1 and len(groups["archaeal"]) > 0 and len(groups["crown"]) > 0, "invalid edge classes")
    s = groups["stem"][0]
    with localcontext() as ctx:
        ctx.prec = 80
        best_a_lnl = max(lnl_map[e] for e in groups["archaeal"])
        best_c_lnl = max(lnl_map[e] for e in groups["crown"])
        best_all_lnl = max(lnl_map.values())
        top_edges = [e for e, v in sorted(lnl_map.items()) if v == best_all_lnl]
        return {
            "stem": s,
            "stem_lnL": lnl_map[s],
            "top_edges": top_edges,
            "top_class": edge_classes[top_edges[0]],
            "D_A": lnl_map[s] - best_a_lnl,
            "best_archaeal": [e for e in groups["archaeal"] if lnl_map[e] == best_a_lnl],
            "D_C": lnl_map[s] - best_c_lnl,
            "best_crown": [e for e in groups["crown"] if lnl_map[e] == best_c_lnl],
        }


def compute_pooling_from_maps(
    edge_classes: dict[str, str],
    locus_tables: dict[str, dict[str, Decimal]],
) -> dict[str, Any]:
    s = next(e for e, c in edge_classes.items() if c == "stem")
    check(len(locus_tables) >= 2, "pooling requires >= 2 loci")
    for loc, d in locus_tables.items():
        check(set(d) == set(edge_classes), f"missing edges in pooling locus {loc}")
    out: dict[str, Any] = {}
    with localcontext() as ctx:
        ctx.prec = 80
        for g in ("archaeal", "either"):
            rivals = sorted(e for e, c in edge_classes.items() if c == g or (g == "either" and e != s))
            top = {loc: max(d[e] for e in rivals) for loc, d in locus_tables.items()}
            common = {e: sum((d[e] for d in locus_tables.values()), Decimal(0)) for e in rivals}
            best_common = max(common.values())
            stem_sum = sum((d[s] for d in locus_tables.values()), Decimal(0))
            sep_sum = sum(top.values(), Decimal(0))
            out[g] = {
                "D_shared": stem_sum - best_common,
                "D_separate": stem_sum - sep_sum,
                "B": sep_sum - best_common,
                "best_shared": [e for e in rivals if common[e] == best_common],
            }
    return out


def midranks(xs: list[float]) -> list[float]:
    counts = Counter(xs)
    d: dict[float, float] = {}
    j = 1
    for x in sorted(counts):
        d[x] = j + (counts[x] - 1) / 2.0
        j += counts[x]
    return [d[x] for x in xs]


def residual(v: list[float], groups: list[Any]) -> list[float]:
    buckets: dict[Any, list[float]] = defaultdict(list)
    for g, x in zip(groups, v):
        buckets[g].append(x)
    avg = {g: statistics.mean(b) for g, b in buckets.items()}
    return [x - avg[g] for x, g in zip(v, groups)]


def dot(u: list[float], v: list[float]) -> float:
    return math.fsum(x * y for x, y in zip(u, v))


def corr(u: list[float], v: list[float]) -> float:
    du, dv = dot(u, u), dot(v, v)
    check(du > 0.0 and dv > 0.0, "zero variance in rank correlation")
    return dot(u, v) / math.sqrt(du * dv)


def spearman(x: list[float], y: list[float]) -> float:
    z = [0] * len(x)
    return corr(residual(midranks(x), z), residual(midranks(y), z))


def adj_spearman(x: list[float], y: list[float], groups: list[Any]) -> tuple[float, float, float]:
    z = [0] * len(x)
    rx = midranks(x)
    ry = midranks(y)
    cx = residual(rx, z)
    cy = residual(ry, z)
    ex = residual(rx, groups)
    ey = residual(ry, groups)
    return corr(ex, ey), 1.0 - dot(ex, ex) / dot(cx, cx), 1.0 - dot(ey, ey) / dot(cy, cy)


def core_permutations(habitats: list[str], cores: list[str], depths: list[str]) -> list[tuple[str, list[int]]]:
    lookup: dict[tuple[str, str, str], int] = {}
    for i, (h, c, d) in enumerate(zip(habitats, cores, depths)):
        key = (h, c, d)
        check(key not in lookup, f"duplicate (habitat, core, depth) key {key}")
        lookup[key] = i
    blocks: dict[tuple[str, tuple[str, ...]], list[tuple[str, str]]] = defaultdict(list)
    for h, c in sorted({(h, c) for h, c, _ in lookup}):
        dset = tuple(sorted(d for a, b, d in lookup if (a, b) == (h, c)))
        blocks[(h, dset)].append((h, c))
    out: list[tuple[str, list[int]]] = []
    block_vals = list(blocks.values())
    flat_src = list(itertools.chain(*block_vals))
    for choice in itertools.product(*(itertools.permutations(v) for v in block_vals)):
        rename = dict(zip(flat_src, itertools.chain(*choice)))
        perm = [lookup[rename[(h, c)] + (d,)] for h, c, d in zip(habitats, cores, depths)]
        v_cores = sorted({c for h, c in flat_src if h == "V"})
        b_cores = sorted({c for h, c in flat_src if h == "B"})
        v_map = "".join(rename[("V", c)][1] for c in v_cores)
        b_map = "".join(rename[("B", c)][1] for c in b_cores)
        cmap = f"V:{''.join(v_cores)}->{v_map};B:{''.join(b_cores)}->{b_map}"
        out.append((cmap, perm))
    return out


def run_cores_in_memory(cores_mod: Any, rows: list[dict[str, str]], core_col: str, x_col: str, y_col: str) -> dict[str, Any]:
    seen: dict[tuple[str, str], dict[str, int]] = {}
    x_vals: list[Fraction] = []
    y_vals: list[Fraction] = []
    for i, r in enumerate(rows):
        c = (r["habitat"], r[core_col])
        m = seen.setdefault(c, {})
        check(r["depth"] not in m, f"duplicate depth in core {c}")
        m[r["depth"]] = i
        x_vals.append(Fraction(r[x_col]))
        y_vals.append(Fraction(r[y_col]))
    groups: dict[tuple[str, tuple[str, ...]], list[tuple[str, str]]] = defaultdict(list)
    jack_rhos: list[float] = []
    for c, m in sorted(seen.items()):
        groups[(c[0], tuple(sorted(m)))].append(c)
        keep = [i for i in range(len(x_vals)) if i not in m.values()]
        jr = cores_mod.rho([x_vals[i] for i in keep], [y_vals[i] for i in keep])
        check(jr is not None, "undefined jackknife rho")
        jack_rhos.append(float(jr))
    n_perm = math.prod(math.factorial(len(g)) for g in groups.values())
    a, b = cores_mod.ranks2(x_vals), cores_mod.ranks2(y_vals)
    obs = sum(u * v for u, v in zip(a, b))
    ge_count = 0
    for order in itertools.product(*(itertools.permutations(g) for g in groups.values())):
        sc = sum(
            a[i] * b[seen[d][dep]]
            for g, og in zip(groups.values(), order)
            for c, d in zip(g, og)
            for dep, i in seen[c].items()
        )
        if sc >= obs:
            ge_count += 1
    stat = cores_mod.rho(x_vals, y_vals)
    check(stat is not None, "undefined rho")
    return {
        "rho": float(stat),
        "n_perm": n_perm,
        "ge_count": ge_count,
        "tail": str(Fraction(ge_count, n_perm)),
        "jack_min": min(jack_rhos),
        "jack_max": max(jack_rhos),
    }


def compatible_quartet_edges(
    splits: dict[str, tuple[set[str], set[str]]],
    pair: set[str],
    other: str,
) -> list[str]:
    """Single-edge compatibility test on an unrooted backbone for quartet (X, other | pair)."""
    keep: list[str] = []
    for e in sorted(splits):
        u, v = splits[e]
        ok = False
        for parts in splits.values():
            for a, b in (parts, (parts[1], parts[0])):
                if pair <= a and other in b and (u <= b or v <= b):
                    ok = True
                    break
            if ok:
                break
        if ok:
            keep.append(e)
    return keep


def verify_all(san_dir: Path) -> dict[str, Any]:
    t_start = time.perf_counter()
    manifest_path = san_dir / "sha256_manifest.json"
    check(manifest_path.is_file(), f"missing {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest_files: dict[str, dict[str, Any]] = manifest.get("files", {})
    check(len(manifest_files) > 0, "empty sha256_manifest.json")

    # ==================================================================
    # BLOCK 1: Package integrity, LF, AST zero-assert, proxy tags, local-path hygiene
    # ==================================================================
    b1_sub: dict[str, dict[str, Any]] = {}
    actual_rel: set[str] = set()
    for p in sorted(san_dir.rglob("*")):
        if not p.is_file():
            continue
        if "__pycache__" in p.parts:
            raise SystemExit(f"VERIFICATION_FAILED: forbidden __pycache__ inside {san_dir}")
        rel = p.relative_to(san_dir).as_posix()
        if rel in ("sha256_manifest.json", "verify_conjecture_161.py", "README.md", "DATA_PROVENANCE.md"):
            continue
        if rel.startswith("figures/") and p.suffix.lower() in (".png", ".json", ".svg"):
            continue
        actual_rel.add(rel)

    expected_rel = set(manifest_files.keys())
    missing = sorted(expected_rel - actual_rel)
    extra = sorted(actual_rel - expected_rel)
    check(not missing, f"missing manifest files: {missing[:5]}")
    check(not extra, f"unexpected extra files outside manifest: {extra[:5]}")

    total_manifest_bytes = 0
    for rel, meta in sorted(manifest_files.items()):
        fp = san_dir / rel
        raw = fp.read_bytes()
        check(len(raw) == int(meta["bytes"]), f"byte-size mismatch on {rel}: {len(raw)} vs {meta['bytes']}")
        check(sha256_bytes(raw) == meta["sha256"], f"SHA-256 mismatch on {rel}")
        check(b"\r" not in raw, f"CRLF detected in {rel}")
        if any(rel.lower().endswith(ext) for ext in FASTA_EXTS):
            check(rel.startswith("inputs/"), f"FASTA outside inputs/: {rel}")
            check(len(raw) < MAX_INPUT_FASTA_BYTES, f"FASTA >= 64 KiB: {rel} ({len(raw)} B)")
        total_manifest_bytes += len(raw)

    check(int(manifest.get("file_count", -1)) == len(manifest_files), "manifest file_count mismatch")
    check(int(manifest.get("total_bytes", -1)) == total_manifest_bytes, "manifest total_bytes mismatch")

    for root_file in ("sha256_manifest.json", "verify_conjecture_161.py"):
        rp = san_dir / root_file
        if rp.is_file():
            check(b"\r" not in rp.read_bytes(), f"CRLF detected in {root_file}")

    b1_sub["manifest_sha256_and_lf"] = {
        "provenance_label": PROV_SUMMARY,
        "files_checked": len(manifest_files),
        "total_bytes": total_manifest_bytes,
    }

    py_targets = [san_dir / "verify_conjecture_161.py"] + sorted((san_dir / "baselines").glob("*.py"))
    assert_hits: list[str] = []
    for pyp in py_targets:
        if not pyp.is_file():
            continue
        tree = ast.parse(pyp.read_text(encoding="utf-8"), filename=pyp.name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                assert_hits.append(f"{pyp.name}:L{node.lineno}")
    check(len(assert_hits) == 0, f"bare assert nodes found: {assert_hits}")
    b1_sub["ast_zero_assert"] = {"provenance_label": PROV_SUMMARY, "scripts_checked": len(py_targets)}

    proxy_tables = [
        "inputs/targets.tsv",
        "inputs/switch_3002330_read_pairs.tsv",
        "inputs/circle_audit_SRR35786807_read_pairs.tsv",
        "inputs/circle_audit_SRR35786808_read_pairs.tsv",
        "inputs/hk23_cores_input.tsv",
        "inputs/hk23_sz24_clean_selection_matrix.tsv",
        "inputs/site_block_screens.tsv",
        "results/candidate_junction_hypotheses.tsv",
        "results/circ80_three_bioproject_contigs.tsv",
        "results/j1a_j1b_overlap_audit.tsv",
        "results/switch_3002330_competition_ledger.tsv",
        "results/pilot_junctions_reconciled.tsv",
        "results/pond_262796_comparison_reconciled.tsv",
        "results/low_x11_paired_read_evidence.tsv",
        "results/rpl5_1467063_audit.tsv",
        "results/mag_12hits_provenance.tsv",
        "results/protein_placements.tsv",
        "results/r5_shortlist_scores.tsv",
        "results/cat_vs_pool_336745_diagnosis.tsv",
        "results/hk23_ecological_confounding_partial_corrs.tsv",
        "results/hk23_loco_adjusted_sensitivity.tsv",
        "results/hk23_null_reselection_dual_rules.tsv",
        "results/orthology_purge_breakdown.tsv",
        "results/shenzhen24_clean_protein_and_rrna_sensitivity.tsv",
        "results/hk_dna_rna_common_support_conflicts.tsv",
        "results/hk_dna_rna_common_support_summary.tsv",
        "results/hk23_paired_rna_dna_matrix.tsv",
        "results/hk23_rna_dna_enrichment_summary.tsv",
        "results/dna_provenance_competing_donors.tsv",
        "results/shenzhen_metadata_audit.tsv",
        "results/sites.tsv",
    ]
    for rel in proxy_tables:
        fields, rows = read_tsv(san_dir / rel)
        check("provenance_track" in fields, f"missing provenance_track column in {rel}")
        check(all(r["provenance_track"] == "proxy" for r in rows), f"non-proxy provenance_track in {rel}")
    b1_sub["proxy_provenance_tags"] = {"provenance_label": PROV_SUMMARY, "tables_checked": len(proxy_tables)}

    for rel in sorted(expected_rel):
        fp = san_dir / rel
        txt = fp.read_text(encoding="utf-8", errors="replace")
        check(LOCAL_PATH_RE.search(txt) is None, f"local machine path leaked in {rel}")
    b1_sub["local_path_hygiene_scan"] = {"provenance_label": PROV_SUMMARY, "files_scanned": len(expected_rel)}

    base_dir_str = str((san_dir / "baselines").resolve())
    if base_dir_str not in sys.path:
        sys.path.insert(0, base_dir_str)
    import cores as cores_mod
    import edges as edges_mod
    import pairs as pairs_mod
    import switch as switch_mod

    # ==================================================================
    # BLOCK 2: Sequence-level and topology computations (computed_from_sequences)
    # ==================================================================
    b2_sub: dict[str, dict[str, Any]] = {}
    cand_fa = read_fasta(san_dir / "inputs/candidate_rrnas.fa")
    _, target_rows = read_tsv(san_dir / "inputs/targets.tsv")
    check(len(cand_fa) == 15 and len(target_rows) == 15, "expected 15 candidate rRNA sequences")
    for tr in target_rows:
        rec = tr["record"]
        check(rec in cand_fa, f"missing FASTA record {rec}")
        seq = cand_fa[rec]
        check(len(seq) == int(tr["length"]), f"length mismatch on {rec}")
        check(sha256_bytes(seq.encode("ascii")) == tr["sha256_sequence"], f"seq sha256 mismatch on {rec}")

    # SRR35786808_378345 (2198 bp) vs SRR35786807_a402641 (3127 bp):
    # exact matching prefix = 2196 bp (0-based 0..2195), single diff at 1-based 2197 (T vs G), total matches = 2197/2198
    s08 = cand_fa["X11_23S_297515_08_378345_rawcirc"]
    s07 = cand_fa["X11_23S_297515_07_a402641_rawcirc"]
    s07_lin = cand_fa["X11_23S_297515_07_a402641_linear"]
    pos07 = s07.find(s08[:2196])
    check(pos07 == 56, f"unexpected 08_378345 offset in 07_a402641: {pos07 + 1}")
    diffs08 = [(i + 1, s08[i], s07[pos07 + i]) for i in range(len(s08)) if s08[i] != s07[pos07 + i]]
    exact_prefix = next(i for i in range(len(s08)) if s08[i] != s07[pos07 + i])
    check(exact_prefix == 2196 and diffs08 == [(2197, "T", "G")], f"08_378345 prefix/diff mismatch: prefix={exact_prefix} diffs={diffs08}")
    check(len(s07) == 3127 and len(s07_lin) == 2824 and s07[303:] == s07_lin, "rawcirc vs linear mature coordinate mismatch")
    b2_sub["candidate_rrnas_and_08_378345_prefix"] = {
        "provenance_label": PROV_SEQ,
        "records": 15,
        "exact_match_prefix_bp": exact_prefix,
        "mismatch_pos_1b": 2197,
        "total_matches_bp": 2197,
        "total_bp": 2198,
    }

    # Exact circ80 verification against rawcirc, mature dimer, and circ80_three_bioproject_contigs.tsv
    pe_targets = read_fasta(san_dir / "inputs/low_x11_pe_targets.fa")
    circ80 = pe_targets["X11_23S_378345_circ_junc_80bp"]
    check(len(circ80) == 80 and circ80 == s07[263:343] and circ80 == s08[207:287], "circ80 coordinate mismatch")
    mature_wrap80 = s07_lin[-40:] + s07_lin[:40]
    circ80_vs_mature_wrap = sum(1 for a, b in zip(circ80, mature_wrap80) if a == b)
    check(circ80_vs_mature_wrap == 47 and circ80 not in (s07_lin + s07_lin), "circ80 vs doubled mature mismatch")
    _, c80_rows = read_tsv(san_dir / "results/circ80_three_bioproject_contigs.tsv")
    check(len(c80_rows) == 7, f"expected 7 rows in circ80_three_bioproject_contigs.tsv, got {len(c80_rows)}")
    c80_bioprojs = {r["bioproject"] for r in c80_rows}
    check(c80_bioprojs == {"PRJNA1344283", "PRJNA1176214", "PRJNA1281289"}, f"unexpected bioprojects in circ80 table: {c80_bioprojs}")
    left50_ref = s07[213:263]
    right50_ref = s07[343:393]
    for r in c80_rows:
        check(r["circ80_seq"] == circ80 and int(r["circ80_exact_matches"]) == 80, f"circ80 mismatch on {r['contig_id']}")
        l_avail = int(r["left_flank_avail_bp"])
        r_avail = int(r["right_flank_avail_bp"])
        check(int(r["left_flank_exact_matches"]) == l_avail and r["left_flank_50bp_seq"] == left50_ref[-l_avail:], f"left flank mismatch on {r['contig_id']}")
        check(int(r["right_flank_exact_matches"]) == r_avail and r["right_flank_50bp_seq"] == right50_ref[:r_avail], f"right flank mismatch on {r['contig_id']}")
    b2_sub["circ80_three_bioproject_sequences"] = {
        "provenance_label": PROV_SEQ,
        "contigs_checked": len(c80_rows),
        "bioprojects": sorted(c80_bioprojs),
        "circ80_vs_doubled_mature_matches": circ80_vs_mature_wrap,
    }

    # All 5 competing hypotheses + auxiliary 08_2198 recomputed from candidate_rrnas.fa + circle_audit_panel.fa + 80 read pairs
    circ_panel = switch_mod.read_fasta(san_dir / "inputs/circle_audit_panel.fa")
    hyp_refs = {
        "linear_cut_161": ("X11_23S_origin_junc161", circ_panel["X11_23S_origin_junc161"]),
        "linear_cut_304": ("X11_23S_origin_mature5p304", circ_panel["X11_23S_origin_mature5p304"]),
        "linear_cut_1800": ("X11_23S_origin_arbitrary1800", circ_panel["X11_23S_origin_arbitrary1800"]),
        "linear_raw_walk_3127": ("X11_23S_297515_07_a402641_rawcirc", s07),
        "doubled_mature_2824_wrap": ("X11_23S_297515_07_a402641_linear", s07_lin),
        "linear_raw_contig_08_2198": ("X11_23S_297515_08_378345_rawcirc", s08),
    }
    circle_by_run: dict[str, list[dict[str, str]]] = {}
    for run in ("SRR35786807", "SRR35786808"):
        _, crows = read_tsv(san_dir / f"inputs/circle_audit_{run}_read_pairs.tsv")
        check(len(crows) == 40, f"expected 40 circle spots for {run}")
        circle_by_run[run] = crows
    all_crows = circle_by_run["SRR35786807"] + circle_by_run["SRR35786808"]
    distinct_ordered_80 = len({(r["r1"], r["r2"]) for r in all_crows})
    check(distinct_ordered_80 == 71, f"expected 71 distinct ordered pairs in 80-spot panel, got {distinct_ordered_80}")

    # Direct verification of SRR35786807.2858 on rawcirc
    spot2858 = next(r for r in all_crows if r["spot"] == "SRR35786807.2858")
    check(spot2858["r2"] == s07[91:242] and revcomp(spot2858["r1"]) == s07[161:312], "SRR35786807.2858 rawcirc coords mismatch")

    _, hyp_rows = read_tsv(san_dir / "results/candidate_junction_hypotheses.tsv")
    check(len(hyp_rows) == 18, f"expected 18 rows in candidate_junction_hypotheses.tsv, got {len(hyp_rows)}")
    hyp_map = {(r["hypothesis_id"], r["run_scope"]): r for r in hyp_rows}

    class_col_map = {
        "processed_junction_SR": "sr",
        "3prime_to_5prime_MP": "mp",
        "arbitrary_internal_1800": "ctrl1800",
    }
    for hid, (ref_id, ref_seq) in hyp_refs.items():
        c80_in_lin = int(circ80 in ref_seq)
        c80_in_dbl = int(circ80 in (ref_seq + ref_seq))
        c80_cut_match = sum(1 for a, b in zip(circ80, ref_seq[-40:] + ref_seq[:40]) if a == b)
        # Check spot 2858 linear placement on this ref
        pl2858_lin = list(pairs_mod.placements(ref_seq, spot2858["r1"], spot2858["r2"], max(150, len(spot2858["r1"]), len(spot2858["r2"])), 600, False))
        for scope, srows in (("SRR35786807", circle_by_run["SRR35786807"]), ("SRR35786808", circle_by_run["SRR35786808"]), ("combined_80", all_crows)):
            hr = hyp_map[(hid, scope)]
            check(hr["reference_id"] == ref_id and int(hr["ref_len_bp"]) == len(ref_seq), f"hyp ref mismatch {hid}")
            check(int(hr["circ80_exact_in_linear"]) == c80_in_lin, f"circ80_exact_in_linear mismatch {hid}")
            check(int(hr["circ80_exact_in_doubled"]) == c80_in_dbl, f"circ80_exact_in_doubled mismatch {hid}")
            check(int(hr["circ80_matches_cut_wrap_80bp"]) == c80_cut_match, f"circ80_matches_cut_wrap_80bp mismatch {hid}")
            check(int(hr["distinct_ordered_seq_pairs"]) == len({(r["r1"], r["r2"]) for r in srows}), f"distinct pairs mismatch {hid} {scope}")
            check(int(hr["spot_07_2858_linear_placed"]) == int(bool(pl2858_lin)), f"2858 linear flag mismatch {hid}")
            counts: dict[str, dict[str, int]] = {
                short: {"lin": 0, "cyc": 0, "wrap": 0, "rwrap": 0}
                for short in class_col_map.values()
            }
            for row in srows:
                short = class_col_map[row["spot_class"]]
                lo = max(150, len(row["r1"]), len(row["r2"]))
                pl_l = list(pairs_mod.placements(ref_seq, row["r1"], row["r2"], lo, 600, False))
                pl_c = list(pairs_mod.placements(ref_seq, row["r1"], row["r2"], lo, 600, True))
                if pl_l:
                    counts[short]["lin"] += 1
                if pl_c:
                    counts[short]["cyc"] += 1
                    if any(p[4] == 1 for p in pl_c):
                        counts[short]["wrap"] += 1
                    if any(p[5] == 1 for p in pl_c):
                        counts[short]["rwrap"] += 1
            for short, cnt in counts.items():
                check(int(hr[f"{short}_linear_placed"]) == cnt["lin"], f"{hid} {scope} {short}_linear_placed mismatch")
                check(int(hr[f"{short}_circular_placed"]) == cnt["cyc"], f"{hid} {scope} {short}_circular_placed mismatch")
                check(int(hr[f"{short}_fragment_wrap"]) == cnt["wrap"], f"{hid} {scope} {short}_fragment_wrap mismatch")
                check(int(hr[f"{short}_read_wrap"]) == cnt["rwrap"], f"{hid} {scope} {short}_read_wrap mismatch")
            if hid == "linear_raw_walk_3127":
                check(int(hr["tests_raw_3127_to_1_boundary"]) == 0, "tests_raw_3127_to_1_boundary must be 0")
                check(counts["sr"]["wrap"] == 0 and counts["mp"]["wrap"] == 0 and counts["ctrl1800"]["wrap"] == 0, "raw_walk wrap should be 0")
    # Explicit combined_80 invariants
    check(int(hyp_map[("linear_raw_walk_3127", "combined_80")]["sr_linear_placed"]) == 30, "linear_raw_walk_3127 SR linear must be 30")
    check(int(hyp_map[("linear_cut_304", "combined_80")]["sr_linear_placed"]) == 5, "linear_cut_304 SR linear must be 5")
    check(int(hyp_map[("doubled_mature_2824_wrap", "combined_80")]["sr_circular_placed"]) == 0, "doubled_mature SR circular must be 0")
    b2_sub["candidate_junction_hypotheses_80spots"] = {
        "provenance_label": PROV_SEQ,
        "hypotheses_verified": len(hyp_refs),
        "distinct_ordered_pairs": distinct_ordered_80,
        "linear_raw_walk_3127_placed": "30/30/20",
        "linear_cut_304_placed": "5/0/20",
        "doubled_mature_wrap_placed": "0/0/20",
        "pairs_testing_3127_to_1_boundary": 0,
    }

    # Switch 43-bp equivalence boundary + 12 exact local positive spots
    p_intact = switch_mod.read_fasta(san_dir / "inputs/switch_3002330_panel_intact.fa")
    p_chim = switch_mod.read_fasta(san_dir / "inputs/switch_3002330_panel_chimera.fa")
    sw_eq = switch_mod.compare(p_intact, p_chim, 40, 40, [43, 44], "both")
    check(sw_eq["all_count_multisets_equal"] is True and sw_eq["template_probabilities_equal"] is True, "switch <=44 bp equivalence failed")
    sw_brk = switch_mod.compare(p_intact, p_chim, 40, 40, [45, 60], "both")
    check(sw_brk["all_count_multisets_equal"] is False and sw_brk["template_probabilities_equal"] is False, "switch >=45 bp divergence failed")
    sw_ill = switch_mod.compare(p_intact, p_chim, 150, 150, [150, 200, 250], "both")
    check(sw_ill["all_count_multisets_equal"] is False and sw_ill["template_probabilities_equal"] is False, "Illumina 2x150 identifiability failed")

    ext_panel = switch_mod.read_fasta(san_dir / "inputs/switch_3002330_4way_ext.fa")
    _, sw_spots = read_tsv(san_dir / "inputs/switch_3002330_read_pairs.tsv")
    check(len(sw_spots) == 12, "expected 12 observed switch spots")
    sw_counts = {"ARB": 0, "CRD": 0, "ARD": 0, "CRB": 0}
    sw12_spot_ids: set[str] = set()
    for row in sw_spots:
        sw12_spot_ids.add(row["spot"])
        matched_refs = []
        for rname, rseq in ext_panel.items():
            hits = list(pairs_mod.placements(rseq, row["r1"], row["r2"], 151, 550, False))
            if hits:
                matched_refs.append(rname)
        check(len(matched_refs) == 1 and matched_refs[0] == row["expected_path"], f"switch spot {row['spot']} mismatch: {matched_refs}")
        for tag in sw_counts:
            if f"_{tag}_" in matched_refs[0]:
                sw_counts[tag] += 1
    check(sw_counts == {"ARB": 7, "CRD": 5, "ARD": 0, "CRB": 0}, f"unexpected switch spot distribution: {sw_counts}")
    b2_sub["switch_3002330_boundary_and_12_positives"] = {
        "provenance_label": PROV_SEQ,
        "equivalent_spans": [43, 44],
        "divergent_spans": [45, 60, 150, 200, 250],
        "local_positive_counts": sw_counts,
    }

    # Pond 23S-262796: 116/117 discrete arithmetic + Gotoh DP + 117-bp sliding ungapped
    close(100.0 * 116 / 117, 99.145299, 1e-4, "116/117 pct")
    impossible_999 = any(99.85 <= 100.0 * k / n < 99.95 for n in range(1, 118) for k in range(0, n + 1))
    check(not impossible_999, "found unexpected fraction near 99.9% for n <= 117")
    q117 = cand_fa["X11_23S_262796_07_via75490"][1434:1551]
    check(len(q117) == 117, "expected 117-bp Domain IV query window")
    win_fa = read_fasta(san_dir / "inputs/pond_amoeba_window_seqs.fa")
    sw_ac = sw_affine_local(q117, win_fa["Acanthamoeba_castellanii_URS000000517A_5755_2800_3150"])
    sw_dd = sw_affine_local(q117, win_fa["Dictyostelium_discoideum_URS000028F744_44689_2325_2675"])
    sw_hc = sw_affine_local(q117, win_fa["Asgard_Hodarchaeales_HC1_AP029002_23S_1820_2170"])
    check(sw_ac == (62, 73, 16, 9), f"Acanthamoeba SW mismatch: {sw_ac}")
    check(sw_dd == (65, 73, 16, 9), f"Dictyostelium SW mismatch: {sw_dd}")
    check(sw_hc == (102, 81, 20, 0), f"Hod_HC1 SW mismatch: {sw_hc}")

    ug_ac = best_ungapped_slide(q117, win_fa["Acanthamoeba_castellanii_URS000000517A_5755_2800_3150"])
    ug_dd = best_ungapped_slide(q117, win_fa["Dictyostelium_discoideum_URS000028F744_44689_2325_2675"])
    ug_hc = best_ungapped_slide(q117, win_fa["Asgard_Hodarchaeales_HC1_AP029002_23S_1820_2170"])
    check(ug_ac == (60, "+", 109) and ug_dd == (63, "+", 109) and ug_hc == (88, "+", 115),
          f"117-bp sliding ungapped mismatch: ac={ug_ac}, dd={ug_dd}, hc={ug_hc}")

    _, pond_rows = read_tsv(san_dir / "results/pond_262796_comparison_reconciled.tsv")
    check(len(pond_rows) == 132, f"expected 132 pond_262796 rows, got {len(pond_rows)}")
    pk_map = {(r["interval"], r["alignment_criterion"], r["comparator"]): r for r in pond_rows}
    for comp, exp_sw, exp_ug in (
        ("Euk_Acanthamoeba_castellanii_28S", sw_ac, ug_ac),
        ("Euk_Dictyostelium_discoideum_26S", sw_dd, ug_dd),
        ("Asgard_Hodarchaeales_HC1_23S", sw_hc, ug_hc),
    ):
        pr_dp = pk_map[("23S-262796_DomainIV_peak117_q1435-1551", "gotoh_local_dp_match2_mm-3_go-5_ge-2", comp)]
        sc, m, s, g = exp_sw
        check(
            int(float(pr_dp["score"])) == sc
            and int(pr_dp["matches"]) == m
            and int(pr_dp["substitutions"]) == s
            and int(pr_dp["gaps"]) == g,
            f"pond Gotoh DP mismatch for {comp}",
        )
        close(float(pr_dp["pid_nongap_pct"]), 100.0 * m / (m + s), 1e-3, f"pid_nongap {comp}")
        close(float(pr_dp["pid_cols_pct"]), 100.0 * m / (m + s + g), 1e-3, f"pid_cols {comp}")

        pr_ug = pk_map[("23S-262796_DomainIV_peak117_q1435-1551", "fixed_117bp_ungapped_slide_on_window_slice", comp)]
        um, ustr, ustart = exp_ug
        check(
            int(pr_ug["matches"]) == um
            and int(pr_ug["substitutions"]) == 117 - um
            and int(pr_ug["gaps"]) == 0
            and pr_ug["strand"] == ustr
            and pr_ug["r_span_1b"] == f"{ustart}-{ustart + 116}",
            f"pond 117-bp sliding ungapped mismatch for {comp}",
        )
        close(float(pr_ug["pid_fixed_pct"]), 100.0 * um / 117.0, 1e-3, f"pid_fixed {comp}")
    b2_sub["pond_262796_dp_and_117bp_ungapped"] = {
        "provenance_label": PROV_SEQ,
        "116_of_117_pct": round(100.0 * 116 / 117, 4),
        "gotoh_dp_scores": {"acanthamoeba": sw_ac[0], "dictyostelium": sw_dd[0], "hod_hc1": sw_hc[0]},
        "sliding_117bp_ungapped": {"acanthamoeba": ug_ac[0], "dictyostelium": ug_dd[0], "hod_hc1": ug_hc[0]},
    }

    # Literal low-X11 paired-end sequence + Phred+33 audit across ALL 48 rows (47 unique spots) + bin.161 240/240
    _, pe_rows = read_tsv(san_dir / "results/low_x11_paired_read_evidence.tsv")
    check(len(pe_rows) == 48, f"expected 48 rows in low_x11_paired_read_evidence.tsv, got {len(pe_rows)}")
    check(all("STT3" not in r["target"] for r in pe_rows), "misannotated STT3 target found in low-X11 PE table")
    unique_spots_pe = {r["read_id"] for r in pe_rows}
    check(len(unique_spots_pe) == 47, f"expected 47 unique spots in low-X11 PE table, got {len(unique_spots_pe)}")

    prot_ov88_dist: Counter[int] = Counter()
    prot_full88_dist: Counter[int] = Counter()
    all_q40_spots: set[str] = set()
    key_spots: dict[str, dict[str, str]] = {}
    spot_rows_by_id: dict[str, list[dict[str, str]]] = defaultdict(list)

    for pr in pe_rows:
        rid = pr["read_id"]
        spot_rows_by_id[rid].append(pr)
        tseq = pe_targets[pr["target"]]
        mate_pass_ov = 0
        mate_pass_full = 0
        mate_quals: dict[str, list[int]] = {}
        for mate in ("r1", "r2"):
            rseq_raw = pr[f"{mate}_seq"].upper()
            rqual_raw = pr[f"{mate}_qual"]
            check(len(rseq_raw) == int(pr[f"{mate}_len"]), f"read len mismatch on {rid} {mate}")
            check(len(rqual_raw) == len(rseq_raw), f"Phred string length mismatch on {rid} {mate}")
            qvals = [ord(ch) - 33 for ch in rqual_raw]
            check(all(0 <= q <= 42 for q in qvals), f"invalid Phred+33 ASCII range on {rid} {mate}")
            mate_quals[mate] = qvals
            check(min(qvals) == int(pr[f"min_q_{mate}"]), f"min_q_{mate} mismatch on {rid}")
            close(float(statistics.median(qvals)), float(pr[f"median_q_{mate}"]), 1e-4, f"median_q_{mate} {rid}")

            ovl_exp = int(pr[f"{mate}_ovl"])
            if ovl_exp == 0:
                check(int(pr[f"{mate}_matches"]) == 0, f"nonzero matches on 0 overlap {rid}")
                p88_ov = 0
                p88_full = 0
            else:
                rseq = revcomp(rseq_raw) if pr[f"{mate}_rc"] == "-" else rseq_raw
                sh = int(pr[f"{mate}_shift"])
                q0 = max(0, -sh)
                t0 = max(0, sh)
                ovl = min(len(rseq) - q0, len(tseq) - t0)
                mat = sum(1 for a, b in zip(rseq[q0 : q0 + ovl], tseq[t0 : t0 + ovl]) if a == b)
                check(ovl == ovl_exp and mat == int(pr[f"{mate}_matches"]), f"literal alignment mismatch on {rid} {mate}")
                p88_ov = 1 if 100 * mat >= 88 * ovl else 0
                p88_full = 1 if 100 * mat >= 88 * len(rseq_raw) else 0
            check(p88_ov == int(pr[f"{mate}_pass88_ov"]), f"pass88_ov mismatch on {rid} {mate}")
            check(p88_full == int(pr[f"{mate}_pass88_full"]), f"pass88_full mismatch on {rid} {mate}")
            mate_pass_ov += p88_ov
            mate_pass_full += p88_full

        check(mate_pass_ov == int(pr["ov88_passing_mates"]), f"ov88_passing_mates mismatch on {rid}")
        check(mate_pass_full == int(pr["full88_passing_mates"]), f"full88_passing_mates mismatch on {rid}")
        check(int(mate_pass_ov == 2) == int(pr["both_pass88_ov"]), f"both_pass88_ov mismatch on {rid}")
        check(int(mate_pass_full == 2) == int(pr["both_pass88_full"]), f"both_pass88_full mismatch on {rid}")

        pair_q = mate_quals["r1"] + mate_quals["r2"]
        check(min(pair_q) == int(pr["min_q_pair"]), f"min_q_pair mismatch on {rid}")
        close(float(statistics.median(pair_q)), float(pr["median_q_pair"]), 1e-4, f"median_q_pair {rid}")
        close(float(statistics.mean(pair_q)), float(pr["mean_q_pair"]), 1e-3, f"mean_q_pair {rid}")
        q40_cnt = sum(1 for q in pair_q if q >= 40)
        check(q40_cnt == int(pr["q40_bases_pair"]) and len(pair_q) == int(pr["total_bases_pair"]), f"q40_bases mismatch on {rid}")
        all_ge40 = int(min(pair_q) >= 40)
        check(all_ge40 == int(pr["all_bases_ge_q40"]), f"all_bases_ge_q40 mismatch on {rid}")
        if all_ge40 == 1:
            all_q40_spots.add(rid)

        if pr["target_class"] == "protein_candidate":
            prot_ov88_dist[mate_pass_ov] += 1
            prot_full88_dist[mate_pass_full] += 1
        if rid in ("SRR35786817.545417", "SRR35786814.1467063", "SRR35786814.5403416", "SRR35786814.2973752", "SRR35786814.255161", "SRR35786817.401046"):
            key_spots[rid] = pr

    check(prot_ov88_dist == Counter({2: 26, 1: 15}), f"protein ov88 passing mates mismatch: {dict(prot_ov88_dist)}")
    check(prot_full88_dist == Counter({2: 17, 1: 11, 0: 13}), f"protein full88 passing mates mismatch: {dict(prot_full88_dist)}")
    check(len(all_q40_spots) == 5, f"expected 5 unique all-Q40 spots, got {len(all_q40_spots)}")
    check(len(spot_rows_by_id["SRR35786814.3948509"]) == 2, "expected repeated rRNA spot SRR35786814.3948509 on 2 rows")

    # Explicit invariants on key low-X11 spots (Phred quality and locus coordinates)
    sec61_spot = key_spots["SRR35786817.545417"]
    check("2534730" in sec61_spot["target"] and int(sec61_spot["r2_matches"]) == 150 and int(sec61_spot["r2_len"]) == 151, "545417 Sec61 match check failed")
    check(int(sec61_spot["min_q_r2"]) >= 20 and float(sec61_spot["median_q_r2"]) >= 39.0, "545417 R2 Phred quality degraded")
    r2_frames = [translate_frame(sec61_spot["r2_seq"].upper(), f) for f in (0, 1, 2)]
    check(any("*" not in pep and len(pep) >= 49 for pep in r2_frames), "545417 R2 lacks open CDS frame")

    rpl5_spot = key_spots["SRR35786814.1467063"]
    check("1188159" in rpl5_spot["target"] and int(rpl5_spot["both_pass88_full"]) == 1, "1467063 both_pass88_full must be 1")
    # Verify 1467063 inward FR insert coordinates on SRR35786807_1188159__RPL5_Archaea: 897..1118 (0 bp overlap with 466..888 RPL5 core)
    rpl_r1_start_1b = int(rpl5_spot["r1_shift"]) + 1
    rpl_r2_end_1b = int(rpl5_spot["r2_shift"]) + int(rpl5_spot["r2_len"])
    check(rpl_r1_start_1b == 897 and rpl_r2_end_1b == 1118 and rpl_r1_start_1b > 888,
          f"1467063 coords mismatch: {rpl_r1_start_1b}..{rpl_r2_end_1b}")

    lowq_spot = key_spots["SRR35786814.5403416"]
    close(float(lowq_spot["median_q_pair"]), 24.0, 1e-4, "5403416 median_q_pair")

    b161 = read_fasta(san_dir / "inputs/bin161_sec61_locus_slice.fa")
    scaf_slice = b161["bin.161__k147_18547985_pos32146_33385_len83347"]
    q749 = b161["SRR35786808_749255__Sec61_Asgard_len240"]
    check(len(scaf_slice) == 1240 and len(q749) == 240 and scaf_slice[500:740] == revcomp(q749), "bin.161 240/240 exact match failed")

    b2_sub["low_x11_pe_phred_and_bin161"] = {
        "provenance_label": PROV_SEQ,
        "rows_verified": len(pe_rows),
        "unique_spots": len(unique_spots_pe),
        "protein_ov88_2_1_0": [26, 15, 0],
        "protein_full88_2_1_0": [17, 11, 13],
        "all_q40_unique_spots": len(all_q40_spots),
        "rpl5_1467063_insert_1b": f"{rpl_r1_start_1b}..{rpl_r2_end_1b}",
        "bin161_exact_match": "240/240",
    }

    # Exact edges.py enumeration (4 primary + 5 pruned backbones) + exact 34-row quartet_edge_compatibility.tsv enumeration
    euk17 = [s.strip() for s in (san_dir / "inputs/eukaryotes_17.txt").read_text(encoding="utf-8").splitlines() if s.strip()]
    euk5 = [s.strip() for s in (san_dir / "inputs/prot_eukaryotes_5.txt").read_text(encoding="utf-8").splitlines() if s.strip()]
    check(len(euk17) == 17 and len(euk5) == 5, "unexpected eukaryote list counts")

    bb_texts = {
        "rRNA_53tax_hod_sister": ((san_dir / "inputs/backbone_hod_sister.nwk").read_text(encoding="utf-8"), euk17, 103, "edge_0071", "X11"),
        "rRNA_53tax_heimdall_sister": ((san_dir / "inputs/backbone_heimdall_sister.nwk").read_text(encoding="utf-8"), euk17, 103, "edge_0071", "X11"),
        "prot_21tax_hod_sister": ((san_dir / "inputs/prot_backbone_hod_sister.nwk").read_text(encoding="utf-8"), euk5, 39, "edge_0035", "X_PROT"),
        "prot_21tax_heimdall_sister": ((san_dir / "inputs/prot_backbone_heimdall_sister.nwk").read_text(encoding="utf-8"), euk5, 39, "edge_0036", "X_PROT"),
    }
    _, exported_edges = read_tsv(san_dir / "results/edges.tsv")
    check(len(exported_edges) == 284, f"expected 284 rows in results/edges.tsv, got {len(exported_edges)}")
    exp_by_bb: dict[str, list[dict[str, str]]] = defaultdict(list)
    for er in exported_edges:
        exp_by_bb[er["backbone_id"]].append(er)

    bb_edge_classes: dict[str, dict[str, str]] = {}
    bb_splits: dict[str, dict[str, tuple[set[str], set[str]]]] = {}
    for bb_id, (nwk, euk_list, exp_n, exp_stem, q_lbl) in bb_texts.items():
        _, erows, _ = edges_mod.enumerate_edges(nwk, euk_list, query=q_lbl)
        check(len(erows) == exp_n, f"{bb_id}: expected {exp_n} edges, got {len(erows)}")
        stem_rows = [r for r in erows if r[2] == "stem"]
        check(len(stem_rows) == 1 and stem_rows[0][1] == exp_stem, f"{bb_id}: unexpected stem {stem_rows}")
        exp_rows = exp_by_bb.get(bb_id, [])
        check(len(exp_rows) == exp_n, f"results/edges.tsv count mismatch on {bb_id}")
        splits_map: dict[str, tuple[set[str], set[str]]] = {}
        for comp_r, exp_r in zip(erows, exp_rows):
            check(
                str(comp_r[0]) == exp_r["line"]
                and comp_r[1] == exp_r["edge_id"]
                and comp_r[2] == exp_r["class"]
                and comp_r[3] == exp_r["side_a"]
                and comp_r[4] == exp_r["side_b"]
                and comp_r[5] == exp_r["q1"]
                and comp_r[6] == exp_r["q2"],
                f"results/edges.tsv mismatch on {bb_id} {comp_r[1]}",
            )
            splits_map[comp_r[1]] = (set(comp_r[3].split(",")), set(comp_r[4].split(",")))
        bb_edge_classes[bb_id] = {r[1]: r[2] for r in erows}
        bb_splits[bb_id] = splits_map

    prune_specs = {
        "rRNA_52tax_prune_Hod_HC1_hod_sister": ("rRNA_53tax_hod_sister", "Hod_HC1", euk17, 101),
        "rRNA_52tax_prune_Loki_B35_hod_sister": ("rRNA_53tax_hod_sister", "Loki_B35", euk17, 101),
        "rRNA_52tax_prune_TACK_Sulfolobus_hod_sister": ("rRNA_53tax_hod_sister", "TACK_Sulfolobus", euk17, 101),
        "rRNA_52tax_prune_DPANN_Nanobdella_hod_sister": ("rRNA_53tax_hod_sister", "DPANN_Nanobdella", euk17, 101),
        "prot_20tax_prune_Hod_HC1_hod_sister": ("prot_21tax_hod_sister", "Hod_HC1", euk5, 37),
    }
    for pbb_id, (src_bb, drop_tx, euk_list, exp_n) in prune_specs.items():
        pnwk = prune_newick_leaf(edges_mod, bb_texts[src_bb][0], drop_tx)
        _, prows_e, _ = edges_mod.enumerate_edges(pnwk, euk_list)
        check(len(prows_e) == exp_n, f"pruned {pbb_id} edge count mismatch")
        bb_edge_classes[pbb_id] = {r[1]: r[2] for r in prows_e}

    # Exact recomputation of ALL 34 rows of results/quartet_edge_compatibility.tsv
    _, qec_rows = read_tsv(san_dir / "results/quartet_edge_compatibility.tsv")
    check(len(qec_rows) == 34, f"expected 34 rows in quartet_edge_compatibility.tsv, got {len(qec_rows)}")
    for qr in qec_rows:
        bb_id = qr["backbone_id"]
        splits_map = bb_splits[bb_id]
        cls_map = bb_edge_classes[bb_id]
        tsplit = qr["target_split"]
        if qr["quartet_group"] == "two_quartet_intersection":
            # Format: Q1(X11,Euk_Homo|Ref1,Ref2) AND Q2(Euk_Homo,Euk_Arabidopsis|X11,Hod_HC1)
            parts = re.findall(r"\(([^)]+)\)", tsplit)
            check(len(parts) == 2, f"cannot parse intersection split {tsplit}")
            keep_sets: list[set[str]] = []
            for sp in parts:
                s1, s2 = [set(x.split(",")) for x in sp.split("|")]
                pair, other_side = (s2, s1) if "X11" in s1 else (s1, s2)
                other = next(t for t in other_side if t != "X11")
                keep_sets.append(set(compatible_quartet_edges(splits_map, pair, other)))
            keep = sorted(keep_sets[0] & keep_sets[1])
        else:
            s1, s2 = [set(x.split(",")) for x in tsplit.split("|")]
            pair, other_side = (s2, s1) if "X11" in s1 else (s1, s2)
            other = next(t for t in other_side if t != "X11")
            keep = compatible_quartet_edges(splits_map, pair, other)
        cnt = Counter(cls_map[e] for e in keep)
        check(int(qr["compatible_total"]) == len(keep), f"quartet total mismatch {bb_id} {qr['test_id']}")
        check(int(qr["compatible_archaeal"]) == cnt["archaeal"], f"quartet archaeal mismatch {bb_id} {qr['test_id']}")
        check(int(qr["compatible_stem"]) == cnt["stem"], f"quartet stem mismatch {bb_id} {qr['test_id']}")
        check(int(qr["compatible_crown"]) == cnt["crown"], f"quartet crown mismatch {bb_id} {qr['test_id']}")
        arch_edges_str = ",".join(e for e in keep if cls_map[e] == "archaeal") or "none"
        all_edges_str = ",".join(keep) or "none"
        check(qr["compatible_archaeal_edges"] == arch_edges_str, f"quartet arch edges mismatch {bb_id} {qr['test_id']}")
        check(qr["compatible_edges"] == all_edges_str, f"quartet all edges mismatch {bb_id} {qr['test_id']}")
        uniq_stem = "true" if (cnt["stem"] == 1 and cnt["archaeal"] == 0 and cnt["crown"] == 0) else "false"
        check(qr["identifies_unique_stem_edge"] == uniq_stem, f"quartet unique stem mismatch {bb_id} {qr['test_id']}")

    b2_sub["backbone_edges_and_34_quartets"] = {
        "provenance_label": PROV_SEQ,
        "primary_backbones": 4,
        "pruned_control_backbones": len(prune_specs),
        "quartet_rows_verified": len(qec_rows),
        "hod_Q1_Heim_intersect_Q2_arch_edges": 8,
    }

    # ==================================================================
    # BLOCK 3: Placement scores, pooling, site screens, switch & junction ledgers (recomputed_from_supplied_scores)
    # ==================================================================
    b3_sub: dict[str, dict[str, Any]] = {}

    # 3.1 Recompute 643-spot switch ledger -> pilot_junctions_reconciled.tsv + J1a subset of J1b union checks
    junc_fields, junc_rows = read_tsv(san_dir / "results/pilot_junctions_reconciled.tsv")
    check(len(junc_rows) == 35, f"expected 35 rows in pilot_junctions_reconciled.tsv, got {len(junc_rows)}")
    for forbidden_col in ("07_elig", "07_ctrl_p", "07_P0", "08_elig", "08_ctrl_p", "08_P0"):
        check(forbidden_col not in junc_fields, f"unsupported binomial/eligibility column {forbidden_col} present in pilot_junctions_reconciled.tsv")
    # Strict monotonicity across ALL 35 rows and both runs
    for jr in junc_rows:
        for runp in ("07", "08"):
            for mode in ("sr", "mp"):
                ub = int(jr[f"{runp}_{mode}_ub_mm2"])
                check(int(jr[f"{runp}_{mode}_precomp_mm2"]) >= ub, f"precomp < ub on {jr['label']} {runp}_{mode}")
                check(int(jr[f"{runp}_{mode}_ub_mm0"]) <= ub, f"mm0 > ub on {jr['label']} {runp}_{mode}")
                check(int(jr[f"{runp}_{mode}_ub_q30"]) <= ub, f"q30 > ub on {jr['label']} {runp}_{mode}")
                check(int(jr[f"{runp}_{mode}_ub_dedup"]) <= ub, f"dedup > ub on {jr['label']} {runp}_{mode}")
                check(int(jr[f"{runp}_{mode}_ub_anc20"]) <= ub, f"anc20 > ub on {jr['label']} {runp}_{mode}")

    jmap = {r["label"]: r for r in junc_rows}
    _, sw_led = read_tsv(san_dir / "results/switch_3002330_competition_ledger.tsv")
    check(len(sw_led) == 643, f"expected 643 spots in switch_3002330_competition_ledger.tsv, got {len(sw_led)}")
    led_post: Counter[tuple[str, str, str]] = Counter()
    led_pre_ard: Counter[str] = Counter()
    led_pre_ard_q30: Counter[str] = Counter()
    led_pre_crb: Counter[str] = Counter()
    led_pre_crb_q30: Counter[str] = Counter()
    led_12_ids: set[str] = set()
    chim_beaten = 0
    chim_total = 0
    for r in sw_led:
        led_post[(r["run"], r["postcomp_winner"], r["bridge_type"])] += 1
        check(r["postcomp_winner"] in ("ARB", "CRD"), f"unexpected chimera postcomp_winner on {r['spot']}: {r['postcomp_winner']}")
        if r["in_12_exact_local_positives"] == "1":
            led_12_ids.add(r["spot"])
        hit_ard = int(r["precomp_hits_ard"])
        hit_crb = int(r["precomp_hits_crb"])
        if hit_ard:
            led_pre_ard[r["run"]] += 1
            if int(r["precomp_q30_ard"]):
                led_pre_ard_q30[r["run"]] += 1
        if hit_crb:
            led_pre_crb[r["run"]] += 1
            if int(r["precomp_q30_crb"]):
                led_pre_crb_q30[r["run"]] += 1
        if hit_ard or hit_crb:
            chim_total += 1
            win_mm = int(r["chim_mate_mm_arb"]) if r["postcomp_winner"] == "ARB" else int(r["chim_mate_mm_crd"])
            chim_mm = int(r["chim_mate_mm_ard"]) if hit_ard else int(r["chim_mate_mm_crb"])
            if win_mm < chim_mm:
                chim_beaten += 1
    check(chim_total == 40 and chim_beaten == 40, f"expected 40/40 precomp chimera hits strictly beaten, got {chim_beaten}/{chim_total}")
    check(led_12_ids == sw12_spot_ids, "switch ledger 12 exact local positives mismatch")
    check(led_post[("SRR35786807", "ARB", "single_read")] == 15 and led_post[("SRR35786807", "CRD", "single_read")] == 44, "07 switch ledger counts mismatch")
    check(led_post[("SRR35786808", "ARB", "single_read")] == 17 and led_post[("SRR35786808", "ARB", "mate_pair")] == 1 and led_post[("SRR35786808", "CRD", "single_read")] == 566, "08 switch ledger counts mismatch")

    # Cross-check pre- and post-competition ledger totals against pilot_junctions_reconciled.tsv
    for lbl, path_code in (
        ("J3_SW3002330_ARB_X11_intact", "ARB"),
        ("J3_SW3002330_CRD_Euk_intact", "CRD"),
        ("J3_SW3002330_ARD_PondChimera", "ARD"),
        ("J3_SW3002330_CRB_RevChimera", "CRB"),
    ):
        jr = jmap[lbl]
        for runp, run_id in (("07", "SRR35786807"), ("08", "SRR35786808")):
            check(int(jr[f"{runp}_sr_ub_mm2"]) == led_post[(run_id, path_code, "single_read")], f"{lbl} {runp}_sr_ub_mm2 mismatch vs ledger")
            check(int(jr[f"{runp}_mp_ub_mm2"]) == led_post[(run_id, path_code, "mate_pair")], f"{lbl} {runp}_mp_ub_mm2 mismatch vs ledger")
    for lbl, pre_mm2, pre_q30 in (
        ("J3_SW3002330_ARD_PondChimera", led_pre_ard, led_pre_ard_q30),
        ("J3_SW3002330_CRB_RevChimera", led_pre_crb, led_pre_crb_q30),
    ):
        jr = jmap[lbl]
        for runp, run_id in (("07", "SRR35786807"), ("08", "SRR35786808")):
            check(int(jr[f"{runp}_sr_precomp_mm2"]) == pre_mm2[run_id], f"{lbl} {runp}_sr_precomp_mm2 mismatch vs ledger")
            check(int(jr[f"{runp}_sr_precomp_q30"]) == pre_q30[run_id], f"{lbl} {runp}_sr_precomp_q30 mismatch vs ledger")
            check(int(jr[f"{runp}_mp_precomp_mm2"]) == 0, f"{lbl} {runp}_mp_precomp_mm2 not 0")
    check(int(jmap["J3_SW3002330_ARD_PondChimera"]["07_mp_ub_mm2"]) == 0 and int(jmap["J3_SW3002330_ARD_PondChimera"]["08_mp_ub_mm2"]) == 0, "J3 ARD mp_ub not 0")
    check(int(jmap["J3_SW3002330_CRB_RevChimera"]["07_mp_ub_mm2"]) == 0 and int(jmap["J3_SW3002330_CRB_RevChimera"]["08_mp_ub_mm2"]) == 0, "J3 CRB mp_ub not 0")
    check(int(jmap["J6b_16S_154735_to_423872_intact"]["07_sr_ub_mm2"]) == 1561 and int(jmap["J6b_16S_154735_to_423872_intact"]["08_sr_ub_mm2"]) == 919, "J6b intact mismatch")
    check(int(jmap["J6c_16S_altEuk262960_to_423872"]["07_sr_ub_mm2"]) == 0 and int(jmap["J6c_16S_altEuk262960_to_423872"]["08_sr_ub_mm2"]) == 0, "J6c alt Euk not 0")

    # Exact J1a subset of J1b union/intersection audit
    _, j1_ov = read_tsv(san_dir / "results/j1a_j1b_overlap_audit.tsv")
    check(len(j1_ov) == 32, f"expected 32 rows in j1a_j1b_overlap_audit.tsv, got {len(j1_ov)}")
    j1_idx = {(r["run"], r["comparison_pair"], r["metric_slice"]): r for r in j1_ov}
    for r in j1_ov:
        ca, cb = int(r["count_a"]), int(r["count_b"])
        inter, ao, bo, uni, nsum = int(r["intersection_a_and_b"]), int(r["a_only"]), int(r["b_only"]), int(r["union_a_or_b"]), int(r["naive_sum_a_plus_b"])
        check(ao == ca - inter and bo == cb - inter and uni == ca + cb - inter and nsum == ca + cb, f"set arithmetic failed on {r['run']} {r['metric_slice']}")
        check(int(r["double_counted_if_summed"]) == inter, f"double_counted mismatch on {r['run']} {r['metric_slice']}")
        check(r["overhang_screen_scope"] == "recruited_subgraph_only_not_global_screen", "overhang_screen_scope mismatch")
    for runp, run_id in (("07", "SRR35786807"), ("08", "SRR35786808")):
        r_mm2 = j1_idx[(run_id, "J1a_vs_J1b_rawcirc07", "all_bridging_mm2")]
        check(int(r_mm2["a_only"]) == 0 and int(r_mm2["intersection_a_and_b"]) == int(r_mm2["count_a"]) and int(r_mm2["union_a_or_b"]) == int(r_mm2["count_b"]), f"J1a not subset of J1b on {run_id}")
        j1a_mp = int(jmap["J1a_23S_297515_circ_2456968_to_522162_3to5_full"][f"{runp}_mp_ub_mm2"])
        j1b_sr = int(jmap["J1b_23S_297515_circ_2456968_to_522162_join"][f"{runp}_sr_ub_mm2"])
        j1b_mp = int(jmap["J1b_23S_297515_circ_2456968_to_522162_join"][f"{runp}_mp_ub_mm2"])
        check(int(r_mm2["count_a"]) == j1a_mp and int(r_mm2["count_b"]) == j1b_sr + j1b_mp, f"J1a/J1b parity vs pilot_junctions failed on {run_id}")
    b3_sub["pilot_junctions_switch_ledger_and_j1_overlap"] = {
        "provenance_label": PROV_SCORES,
        "junctions_checked": len(junc_rows),
        "switch_ledger_spots": len(sw_led),
        "precomp_chimera_hits_strictly_beaten": f"{chim_beaten}/{chim_total}",
        "j1a_subset_j1b_verified": True,
    }

    # 3.2 ALL 141 full-backbone fits in scores.tsv + 5 R5 shortlists + 197 fits.tsv + 27/27 protein_placements.tsv + 336745 diagnosis
    _, score_rows = read_tsv(san_dir / "results/scores.tsv")
    scores_by_fit: dict[str, tuple[str, dict[str, Decimal]]] = {}
    for sr in score_rows:
        fid = sr["fit_id"]
        if fid not in scores_by_fit:
            scores_by_fit[fid] = (sr["backbone_id"], {})
        scores_by_fit[fid][1][sr["edge_id"]] = Decimal(sr["lnL"])
    check(len(scores_by_fit) == 141, f"expected 141 fits in results/scores.tsv, got {len(scores_by_fit)}")

    computed_scores: dict[str, dict[str, Any]] = {}
    for fid, (bb_id, lnl_map) in scores_by_fit.items():
        check(bb_id in bb_edge_classes, f"unknown backbone {bb_id} for {fid}")
        computed_scores[fid] = compute_scores_from_maps(bb_edge_classes[bb_id], lnl_map)

    expected_fits = [
        ("SSU_16S_mature__hod__G4", "edge_0071", "stem", 5.7864, 218.8404),
        ("SSU_16S_mature__heim__G4", "edge_0071", "stem", 4.8190, 218.0650),
        ("SSU_16S_mature__hod__R5", "edge_0071", "stem", 6.3106, 216.9248),
        ("EUKRFAM_SSU_16S_mature__hod__G4", "edge_0071", "stem", 38.1180, 116.1560),
        ("LSU_297515_a402641__hod__G4", "edge_0071", "stem", 36.1266, 326.5889),
        ("LSU_297515_a402641__heim__G4", "edge_0071", "stem", 38.0122, 327.5920),
        ("LSU_297515_a402641__hod__R5", "edge_0071", "stem", 35.7012, 322.2110),
        ("EUKRFAM_LSU_297515_a402641__hod__G4", "edge_0071", "stem", 70.7136, 226.5900),
        ("LSU_297515_08_378345__hod__G4", "edge_0071", "stem", 24.5523, 188.7110),
        ("LSU_297515_eukchim__hod__G4", "edge_0071", "stem", 45.4123, 254.0350),
        ("LSU_262796_via75490__hod__G4", "edge_0087", "archaeal", -18.2804, 354.9800),
        ("EUKRFAM_LSU_262796_via75490__hod__G4", "edge_0071", "stem", 9.0383, 175.8550),
        ("LSU_336745_via1212877__hod__G4", "edge_0095", "archaeal", -27.7470, 289.5030),
        ("LSU_336745_via2027792__hod__G4", "edge_0095", "archaeal", -22.9181, 304.9600),
        ("CAT_16S_297515_a402641__hod__G4", "edge_0071", "stem", 46.1961, 552.0940),
        ("CAT_16S_297515_a402641__heim__G4", "edge_0071", "stem", 50.2893, 553.0000),
        # Full 103/103 CAT_16S_297515_a402641__hod__R5 verifying both D_A and D_C
        ("CAT_16S_297515_a402641__hod__R5", "edge_0071", "stem", 45.5233, 545.7791),
        ("EUKRFAM_CAT_16S_297515_a402641__hod__G4", "edge_0071", "stem", 118.0961, 344.6780),
        ("CAT_16S_336745_via2027792__hod__G4", "edge_0071", "stem", 2.4566, 525.7620),
        ("CAT_16S_336745_via1212877__hod__G4", "edge_0071", "stem", 0.3107, 486.6604),
        ("RY_SSU_16S_mature__hod__G4", "edge_0093", "archaeal", -2.1200, 124.1750),
        ("RY_SSU_16S_mature__heim__G4", "edge_0094", "archaeal", -2.3270, 123.8490),
        ("RY_SSU_16S_mature__hod__R5", "edge_0093", "archaeal", -2.0290, 119.0310),
        ("RY_LSU_297515_a402641__hod__G4", "edge_0071", "stem", 13.4280, 157.7860),
        ("RY_LSU_297515_a402641__hod__R5", "edge_0071", "stem", 5.0080, 155.6440),
        ("RY_LSU_262796_via75490__hod__G4", "edge_0087", "archaeal", -33.2220, 137.9520),
        ("RY_LSU_336745_via2027792__hod__G4", "edge_0096", "archaeal", -20.2360, 143.9700),
        ("RY_CAT_16S_297515_a402641__hod__G4", "edge_0071", "stem", 9.6610, 283.7880),
        ("RY_CAT_16S_297515_a402641__hod__R5", "edge_0100", "archaeal", -3.2778, 278.9890),
        ("REFIT_297515_a402641_MASK_Pond450_750", "edge_0071", "stem", 35.3900, 295.7700),
        ("REFIT_297515_a402641_MASK_post3002330", "edge_0071", "stem", 26.6800, 290.1500),
        ("REFIT_LSU_297515_a402641_STEMS_ONLY", "edge_0071", "stem", 22.9144, 154.9072),
        ("REFIT_LSU_297515_a402641_LOOPS_ONLY", "edge_0071", "stem", 10.0636, 143.3664),
        ("REFIT_262796_MASK_Pond1108_1224", "edge_0087", "archaeal", -20.3600, 334.5100),
        ("CTRL_REAL_Hod_HC1_hod_sister_SSU", "edge_0021", "archaeal", -105.2800, 300.0),
        ("CTRL_REAL_Hod_HC1_hod_sister_LSU", "edge_0021", "archaeal", -317.5100, 300.0),
        ("RY_CTRL_Hod_HC1_SSU", "edge_0021", "archaeal", -26.3500, 100.0),
        ("RY_CTRL_Hod_HC1_LSU", "edge_0021", "archaeal", -157.1600, 100.0),
        ("CTRL_REAL_Loki_B35_hod_sister_CONCAT", "edge_0018", "archaeal", -1536.4900, 300.0),
        ("CTRL_REAL_TACK_Sulfolobus_hod_sister_CONCAT", "edge_0013", "archaeal", -326.9500, 300.0),
        ("CTRL_REAL_DPANN_Nanobdella_hod_sister_CONCAT", "edge_0075", "archaeal", -413.7400, 300.0),
        ("CTRL_SYN_CHIM3P_HC1_Acanth_hod_sister_LSU", "edge_0069", "stem", 7.4300, 100.0),
        ("PROT_Sec61_SRR35786807_2534730", "edge_0017", "archaeal", -11.0821, 72.8039),
        ("PROT_Sec61_SRR35786807_2534730__R4", "edge_0017", "archaeal", -11.1809, 50.0),
        ("PROT_Sec61_SRR35786807_2534730__heim", "edge_0017", "archaeal", -14.3721, 50.0),
        ("PROT_Sec61_SRR35786808_749255", "edge_0010", "archaeal", -14.0729, 25.2465),
        ("PROT_Sec61_SRR35786808_749255__R4", "edge_0010", "archaeal", -13.9979, 20.0),
        ("PROT_Sec61_SRR35786808_749255__heim", "edge_0010", "archaeal", -11.2880, 20.0),
        ("PROT_RPL4_SRR35786808_1369123", "edge_0036", "archaeal", -0.3010, 20.0),
        ("PROT_RPL4_SRR35786808_1369123__R4", "edge_0036", "archaeal", -0.7731, 20.0),
        ("PROT_RPL4_SRR35786808_1369123__heim", "edge_0020", "archaeal", -1.4930, 20.0),
        ("CTRL_PROT_HC1_Sec61", "edge_0015", "archaeal", -61.7700, 10.0),
    ]
    for fid, exp_top, exp_cls, exp_da, exp_dc in expected_fits:
        cs = computed_scores[fid]
        check(exp_top in cs["top_edges"] and cs["top_class"] == exp_cls, f"{fid}: top={cs['top_edges']} ({cs['top_class']}) expected {exp_top} ({exp_cls})")
        close(float(cs["D_A"]), exp_da, 0.02, f"{fid} D_A")
        if fid in ("CAT_16S_297515_a402641__hod__R5", "CAT_16S_336745_via1212877__hod__G4"):
            close(float(cs["D_C"]), exp_dc, 0.005, f"{fid} D_C")
        else:
            check(float(cs["D_C"]) > exp_dc - 20.0, f"{fid} D_C unexpectedly low: {cs['D_C']}")

    # Recompute all 5 stratified 24-edge R5 shortlist fits directly from results/r5_shortlist_scores.tsv
    _, r5s_rows = read_tsv(san_dir / "results/r5_shortlist_scores.tsv")
    check(len(r5s_rows) == 120, f"expected 120 rows in r5_shortlist_scores.tsv, got {len(r5s_rows)}")
    r5s_by_fit: dict[str, tuple[str, dict[str, str], dict[str, Decimal]]] = {}
    for r in r5s_rows:
        fid = r["fit_id"]
        if fid not in r5s_by_fit:
            r5s_by_fit[fid] = (r["backbone_id"], {}, {})
        r5s_by_fit[fid][1][r["edge_id"]] = r["edge_class"]
        r5s_by_fit[fid][2][r["edge_id"]] = Decimal(r["lnL"])
    check(len(r5s_by_fit) == 5, f"expected 5 shortlist fits, got {len(r5s_by_fit)}")
    shortlist_computed: dict[str, dict[str, Any]] = {}
    for fid, (bb_id, ecls_sub, lnl_sub) in r5s_by_fit.items():
        check(len(lnl_sub) == 24, f"shortlist {fid} edge count != 24")
        c_cnt = Counter(ecls_sub.values())
        check(c_cnt == Counter({"stem": 1, "archaeal": 19, "crown": 4}), f"shortlist {fid} stratification mismatch: {dict(c_cnt)}")
        for eid, ec in ecls_sub.items():
            check(bb_edge_classes[bb_id][eid] == ec, f"shortlist {fid} {eid} class mismatch vs backbone")
        shortlist_computed[fid] = compute_scores_from_maps(ecls_sub, lnl_sub)

    # Cross-check ALL 197 rows of results/fits.tsv against full-backbone scores AND 5 R5 shortlist scores
    _, fit_rows = read_tsv(san_dir / "results/fits.tsv")
    check(len(fit_rows) == 197, f"expected 197 rows in fits.tsv, got {len(fit_rows)}")
    fits_by_id = {r["fit_id"]: r for r in fit_rows}
    full_joined = 0
    shortlist_joined = 0
    for fr in fit_rows:
        fid = fr["fit_id"]
        if fid in computed_scores:
            full_joined += 1
            cs = computed_scores[fid]
            check(fr["top_edge"] in cs["top_edges"] and fr["top_class"] == cs["top_class"], f"fits.tsv mismatch on {fid}")
            if fr["best_archaeal_edge"] != "":
                check(fr["best_archaeal_edge"] in cs["best_archaeal"], f"fits.tsv best_archaeal mismatch on {fid}")
            if fr["best_crown_edge"] != "":
                check(fr["best_crown_edge"] in cs["best_crown"], f"fits.tsv best_crown mismatch on {fid}")
            close(float(fr["D_A"]), float(cs["D_A"]), 0.005, f"fits.tsv D_A {fid}")
            if fr["category"] in ("MAIN_G4", "MAIN_R5", "EUKRFAM_SENS", "PROT_G4", "PROT_R4", "PROT_HEIM"):
                check(fr["D_C"] != "", f"fits.tsv blank D_C on primary fit {fid}")
            if fr["D_C"] != "":
                close(float(fr["D_C"]), float(cs["D_C"]), 0.005, f"fits.tsv D_C {fid}")
            check(fr["margin_scope"] == "exhaustive_all_backbone_edges", f"unexpected margin_scope on {fid}")
        elif fid in shortlist_computed:
            shortlist_joined += 1
            cs = shortlist_computed[fid]
            check(fr["top_edge"] in cs["top_edges"] and fr["top_class"] == cs["top_class"], f"fits.tsv shortlist mismatch on {fid}")
            close(float(fr["D_A"]), float(cs["D_A"]), 0.005, f"fits.tsv shortlist D_A {fid}")
            close(float(fr["D_C"]), float(cs["D_C"]), 0.005, f"fits.tsv shortlist D_C {fid}")
            check(int(fr["edges_evaluated"]) == 24 and fr["margin_scope"] == "upper_bound_stratified_shortlist_24_1stem_19arch_4crown",
                  f"shortlist scope mismatch on {fid}")
    summary_only_fits = len(fit_rows) - full_joined - shortlist_joined
    check(
        full_joined == 127 and shortlist_joined == 5 and summary_only_fits == 65,
        f"fits join counts mismatch: full={full_joined} shortlist={shortlist_joined} summary_only={summary_only_fits}",
    )

    # Cross-check ALL 27/27 protein_placements.tsv across ALL 3 regimes (81/81 fits directly in scores.tsv!)
    _, prot_rows = read_tsv(san_dir / "results/protein_placements.tsv")
    check(len(prot_rows) == 27, f"expected 27 protein rows, got {len(prot_rows)}")
    prot_counts: dict[str, Counter[str]] = {"G4": Counter(), "R4": Counter(), "Heim": Counter()}
    for pr in prot_rows:
        check(pr["candidate_status"] == "candidate_fragment", f"missing candidate_fragment on {pr['fit_id']}")
        for tag, suf, pref in (("G4", "", ""), ("R4", "__R4", "R4_"), ("Heim", "__heim", "heim_")):
            fid = pr["fit_id"] + suf
            check(fid in computed_scores, f"missing protein score vector {fid} in scores.tsv")
            cs = computed_scores[fid]
            check(pr[f"{pref}top_edge"] in cs["top_edges"] and pr[f"{pref}top_class"] == cs["top_class"], f"protein_placements {fid} top mismatch")
            close(float(pr[f"{pref}D_A"]), float(cs["D_A"]), 0.005, f"protein_placements {fid} D_A")
            close(float(pr[f"{pref}D_C"]), float(cs["D_C"]), 0.005, f"protein_placements {fid} D_C")
            prot_counts[tag][pr[f"{pref}top_class"]] += 1
    for tag in ("G4", "R4", "Heim"):
        check(prot_counts[tag] == Counter({"archaeal": 26, "crown": 1}), f"protein {tag} counts mismatch: {dict(prot_counts[tag])}")

    b3_sub["scores_141_fits_197_shortlist_5_and_proteins_27x3"] = {
        "provenance_label": PROV_SCORES,
        "full_backbone_score_vectors": len(computed_scores),
        "fits_total": len(fit_rows),
        "fits_joined_full_score_vectors": full_joined,
        "fits_joined_r5_shortlists": shortlist_joined,
        "fits_upstream_summary_only_no_score_join": summary_only_fits,
        "r5_shortlist_fits_verified": shortlist_joined,
        "cat_r5_full103_D_A_and_D_C": [round(float(computed_scores["CAT_16S_297515_a402641__hod__R5"]["D_A"]), 4),
                                       round(float(computed_scores["CAT_16S_297515_a402641__hod__R5"]["D_C"]), 4)],
        "cat_336745_via1212877_D_A": round(float(computed_scores["CAT_16S_336745_via1212877__hod__G4"]["D_A"]), 4),
        "ry_r5_concat_D_A": round(float(computed_scores["RY_CAT_16S_297515_a402641__hod__R5"]["D_A"]), 4),
        "protein_fits_verified": 81,
    }

    # 3.3 Exact site-block screens (6 recomputed + 41 rows in sites.tsv) + ALL 31/31 pooling runs
    _, sb_rows = read_tsv(san_dir / "inputs/site_block_screens.tsv")
    _, sites_summary = read_tsv(san_dir / "results/sites.tsv")
    check(len(sites_summary) == 41, f"expected 41 rows in results/sites.tsv, got {len(sites_summary)}")
    by_sfit: dict[str, list[dict[str, str]]] = defaultdict(list)
    for sr in sb_rows:
        by_sfit[sr["fit_id"]].append(sr)

    screen_results: dict[str, tuple[Decimal, int, dict[str, Decimal]]] = {}
    for sfid, srows_f in by_sfit.items():
        base_id = sfid.replace("_sitesum", "")
        comp = srows_f[0]["competitor"]
        ln_map = scores_by_fit[sfid][1]
        with localcontext() as ctx:
            ctx.prec = 80
            tot_s = sum((Decimal(r["stem"]) for r in srows_f), Decimal(0))
            tot_o = sum((Decimal(r["other"]) for r in srows_f), Decimal(0))
            check(tot_s == ln_map["edge_0071"] and tot_o == ln_map[comp], f"site sum mismatch for {sfid}")
            delta = tot_s - tot_o
            for scr_name, col_key in ((base_id, "block"), (f"SS_{base_id}", "ss_class")):
                if col_key == "ss_class" and not srows_f[0]["ss_class"]:
                    continue
                bmap: dict[str, Decimal] = {}
                for r in srows_f:
                    k = r[col_key]
                    bmap[k] = bmap.get(k, Decimal(0)) + Decimal(r["stem"]) - Decimal(r["other"])
                left = delta
                removed = 0
                for k in sorted(bmap, key=lambda t: (-bmap[t], t)):
                    if left <= 0:
                        break
                    removed += 1
                    left -= bmap[k]
                screen_results[scr_name] = (delta, removed, bmap)

    sites_by_scr: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in sites_summary:
        sites_by_scr[r["screen_id"]].append(r)
    for scr_id, srs in sites_by_scr.items():
        lead = Decimal(srs[0]["total_lead"])
        bsum = sum((Decimal(r["block_contribution"]) for r in srs), Decimal(0))
        check(abs(bsum - lead) <= Decimal("0.0001"), f"sites.tsv block sum mismatch on {scr_id}: {bsum} vs {lead}")
        if scr_id in screen_results:
            c_lead, c_few, c_bmap = screen_results[scr_id]
            check(abs(c_lead - lead) <= Decimal("0.00005"), f"site screen lead mismatch on {scr_id}")
            check(c_few == int(srs[0]["fewest_blocks_to_nonpositive"]), f"fewest_blocks mismatch on {scr_id}")
            for r in srs:
                check(abs(c_bmap[r["block_id"]] - Decimal(r["block_contribution"])) <= Decimal("0.00005"),
                      f"block contrib mismatch on {scr_id}:{r['block_id']}")

    _, pool_in_rows = read_tsv(san_dir / "inputs/pooling_loci_scores.tsv")
    _, loci_summary = read_tsv(san_dir / "results/loci.tsv")
    check(len(loci_summary) == 31, f"expected 31 pooling runs in results/loci.tsv, got {len(loci_summary)}")
    pool_tables: dict[str, dict[str, dict[str, Decimal]]] = {}
    for pr in pool_in_rows:
        pool_tables.setdefault(pr["fit_id"], {}).setdefault(pr["locus"], {})[pr["edge_id"]] = Decimal(pr["lnL"])
    check(len(pool_tables) == 31, f"expected 31 pools in pooling_loci_scores.tsv, got {len(pool_tables)}")

    loci_by_id = {r["pool_id"]: r for r in loci_summary}
    pool_recomp: dict[str, dict[str, Any]] = {}
    for pid, lr in loci_by_id.items():
        bb_id = lr["backbone_id"]
        res = compute_pooling_from_maps(bb_edge_classes[bb_id], pool_tables[pid])
        pool_recomp[pid] = res
        for grp, pref in (("archaeal", "arch_"), ("either", "either_")):
            g = res[grp]
            check(g["D_shared"] == g["D_separate"] + g["B"], f"identity D_sh = D_sep + B failed on {pid}")
            check(g["B"] >= 0, f"negative B on {pid}")
            close(float(g["D_shared"]), float(lr[f"{pref}D_shared"]), 0.0005, f"{pid} {pref}D_shared")
            close(float(g["D_separate"]), float(lr[f"{pref}D_separate"]), 0.0005, f"{pid} {pref}D_separate")
            close(float(g["B"]), float(lr[f"{pref}B"]), 0.0005, f"{pid} {pref}B")
        check(lr["arch_shared_best"] in res["archaeal"]["best_shared"], f"{pid} arch_shared_best mismatch")

    # Verify exact vector parity between key pools and single-fit scores.tsv
    for pid, ssu_id, lsu_id in (
        ("POOL_16S_vs_336745_via2027792__hod__G4", "SSU_16S_mature__hod__G4", "LSU_336745_via2027792__hod__G4"),
        ("POOL_16S_vs_336745_via1212877__hod__G4", "SSU_16S_mature__hod__G4", "LSU_336745_via1212877__hod__G4"),
        ("RY_POOL_16S_vs_297515_a402641__hod__R5", "RY_SSU_16S_mature__hod__R5", "RY_LSU_297515_a402641__hod__R5"),
    ):
        check(pool_tables[pid]["16S"] == scores_by_fit[ssu_id][1], f"pool {pid} 16S vector mismatch vs {ssu_id}")
        check(pool_tables[pid]["23S"] == scores_by_fit[lsu_id][1], f"pool {pid} 23S vector mismatch vs {lsu_id}")

    close(float(pool_recomp["POOL_16S_vs_336745_via1212877__hod__G4"]["archaeal"]["D_shared"]), -13.8347, 0.001, "via1212877 D_shared")
    close(float(pool_recomp["POOL_16S_vs_336745_via1212877__hod__G4"]["archaeal"]["B"]), 8.1259, 0.001, "via1212877 B")
    check(float(pool_recomp["SEG_SSU_16S_mature"]["archaeal"]["D_separate"]) < -5.40, "SEG_SSU_16S flip check")
    check(float(pool_recomp["CTRL_PROT_HC1_8FAM"]["archaeal"]["B"]) == 0.0, "HC1 protein control B != 0")
    check(float(pool_recomp["PROT_POOL_ALL_TOP1_8FAM_G4"]["archaeal"]["B"]) > 40.48, "PROT ALL G4 B check")
    check(float(pool_recomp["PROT_POOL_CLEAN_NO_DNA_MAG_8FAM_G4"]["archaeal"]["B"]) > 35.93, "PROT CLEAN G4 B check")

    # Cross-check cat_vs_pool_336745_diagnosis.tsv against BOTH computed_scores AND pool_recomp,
    # plus complete Decimal arithmetic & internal-consistency checks across all four reported contrasts.
    _, diag_rows = read_tsv(san_dir / "results/cat_vs_pool_336745_diagnosis.tsv")
    check(len(diag_rows) == 4, f"expected 4 rows in cat_vs_pool_336745_diagnosis.tsv, got {len(diag_rows)}")
    diag_seen: set[str] = set()
    diag_required = {
        "336745_via1212877_G4",
        "336745_via2027792_G4",
        "297515_a402641_G4",
        "297515_a402641_RY_R5",
    }

    def _diag_dec(row: dict[str, str], field: str, cid: str) -> Decimal:
        try:
            d = Decimal(row[field])
        except (InvalidOperation, ValueError, KeyError) as exc:
            raise SystemExit(f"VERIFICATION_FAILED: diag {cid} malformed {field}: {exc}")
        check(d.is_finite(), f"diag {cid} nonfinite {field}")
        return d

    def _diag_cmp(cid: str, field: str, row: dict[str, str], derived: Decimal, tol: str = "0.00016") -> None:
        stored = _diag_dec(row, field, cid)
        check(
            abs(derived - stored) <= Decimal(tol),
            f"diag {cid} {field} mismatch: stored={row[field]} derived={derived} tol={tol}",
        )

    for dr in diag_rows:
        cid = dr["contrast_id"]
        check(cid not in diag_seen, f"duplicate contrast_id in cat_vs_pool_336745_diagnosis.tsv: {cid}")
        diag_seen.add(cid)

        shared = _diag_dec(dr, "pool_D_shared_separate_fits", cid)
        prop = _diag_dec(dr, "iqtree_p_prop_BL_sep_model_D", cid)
        cat = _diag_dec(dr, "cat_unpartitioned_D", cid)
        pool_sep = _diag_dec(dr, "pool_D_separate", cid)
        pool_b = _diag_dec(dr, "pool_B_disagreement", cid)

        cs_cat = computed_scores[dr["cat_fit_id"]]
        pr_arch = pool_recomp[dr["pool_id"]]["archaeal"]
        close(float(cat), float(cs_cat["D_A"]), 0.001, f"diag CAT D_A {cid}")
        close(float(pool_sep), float(pr_arch["D_separate"]), 0.001, f"diag pool_D_separate {cid}")
        close(float(pool_b), float(pr_arch["B"]), 0.001, f"diag pool_B {cid}")
        close(float(shared), float(pr_arch["D_shared"]), 0.001, f"diag pool_D_shared {cid}")

        _diag_cmp(cid, "pool_D_shared_separate_fits", dr, pool_sep + pool_b, "0.00016")
        _diag_cmp(cid, "total_gap_CAT_minus_D_shared", dr, cat - shared, "0.00016")
        if cid == "297515_a402641_RY_R5":
            check(
                dr["iqtree_sp_unlinked_BL_D"] == "not_supported_for_FreeRate"
                and dr["iqtree_q_equal_BL_sep_model_D"] == "not_supported_for_FreeRate",
                f"diag {cid} unexpected FreeRate partition endpoints",
            )
            # Archived bookkeeping arithmetic only; does not imply an isolated parameter effect.
            start, eq = shared, prop
        else:
            start = _diag_dec(dr, "iqtree_sp_unlinked_BL_D", cid)
            eq = _diag_dec(dr, "iqtree_q_equal_BL_sep_model_D", cid)
        _diag_cmp(cid, "delta_branch_length_linkage", dr, prop - start, "0.00016")
        _diag_cmp(cid, "delta_equal_vs_prop_rate", dr, eq - prop, "0.00016")
        _diag_cmp(cid, "delta_shared_substitution_rate_model", dr, cat - eq, "0.00016")

        for arm in ("stem", "comp"):
            pref = f"x11_bl_{arm}_"
            ssu_bl = _diag_dec(dr, pref + "SSU", cid)
            lsu_bl = _diag_dec(dr, pref + "LSU", cid)
            check(ssu_bl > 0 and lsu_bl > 0, f"diag {cid} invalid branch length on {arm}")
            _diag_cmp(cid, pref + "SSU_to_LSU_ratio", dr, ssu_bl / lsu_bl, "0.000501")

        for locus in ("ssu", "lsu"):
            m_cat = _diag_dec(dr, f"{locus}_margin_in_CAT", cid)
            m_sep = _diag_dec(dr, f"{locus}_margin_separate", cid)
            _diag_cmp(cid, f"{locus}_shift_CAT_minus_sep", dr, m_cat - m_sep, "0.00016")

        _diag_cmp(
            cid,
            "pool_D_shared_separate_fits",
            dr,
            _diag_dec(dr, "ssu_margin_separate", cid) + _diag_dec(dr, "lsu_margin_separate", cid),
            "0.00016",
        )
        _diag_cmp(
            cid,
            "cat_unpartitioned_D",
            dr,
            _diag_dec(dr, "ssu_margin_in_CAT", cid) + _diag_dec(dr, "lsu_margin_in_CAT", cid),
            "0.003",
        )
    check(
        diag_seen == diag_required,
        f"unexpected contrast_id set in cat_vs_pool_336745_diagnosis.tsv: {sorted(diag_seen ^ diag_required)}",
    )

    b3_sub["site_screens_and_pooling_31_runs"] = {
        "provenance_label": PROV_SCORES,
        "site_screens_recomputed": len(screen_results),
        "pools_recomputed": len(pool_recomp),
        "via1212877_D_shared_and_B": [-13.8347, 8.1259],
    }
    b3_sub["partition_diagnosis_internal_consistency"] = {
        "provenance_label": PROV_SUMMARY,
        "scope_note": "internal arithmetic consistency of reported upstream summaries; does not refit IQ-TREE",
        "contrasts_checked": len(diag_seen),
    }

    # ==================================================================
    # BLOCK 4: Ecological LOCO, dual null reselection, Shenzhen 455-subsets & common-support conflicts (recomputed_from_supplied_scores)
    # ==================================================================
    b4_sub: dict[str, dict[str, Any]] = {}

    # 4.1 cores.py 12-perm + partial rank HxD + matched-scale R2(HxD)
    _, cores_rows = read_tsv(san_dir / "inputs/hk23_cores_input.tsv")
    check(len(cores_rows) == 23, f"expected 23 HK slices in hk23_cores_input.tsv, got {len(cores_rows)}")
    r815 = [r for r in cores_rows if r["run"] == "SRR35786815"]
    check(len(r815) == 1 and r815[0]["core"] == "2" and r815[0]["core_biosample"] == "3", "SRR35786815 core discrepancy check failed")

    core_expectations = [
        ("y_23S_297515_rp", 0.97626, "1/12", "1/12", 0.9578, 0.9947),
        ("y_Sec61_2534730_rp", 0.50155, "5/12", "5/12", None, None),
        ("y_UNSEL_all_arch_rp", 0.49852, "1/6", "1/4", 0.3638, 0.5827),
        ("y_UNSEL_4mem_arch_rp", 0.41840, "1/4", "1/4", 0.3199, 0.5125),
        ("y_UNSEL_ribo_arch_rp", 0.46686, "1/6", "1/6", 0.2953, 0.5766),
        ("y_UNSEL_EF1A_arch_rp", 0.43620, "1/4", "1/4", 0.3023, 0.5694),
        ("y_SEL_rho70_arch_rp", 0.78911, "1/12", "1/12", 0.7236, 0.8354),
        ("y_UNSEL_ctrl_bact_rp", 0.47972, "1/6", "1/6", 0.3163, 0.6231),
        ("y_UNSEL_ctrl_euk_rp", 0.32740, "5/12", "1/6", 0.1213, 0.3914),
    ]
    for ycol, exp_rho, exp_fq_tail, exp_bs_tail, exp_jmin, exp_jmax in core_expectations:
        res_fq = run_cores_in_memory(cores_mod, cores_rows, "core", "x", ycol)
        res_bs = run_cores_in_memory(cores_mod, cores_rows, "core_biosample", "x", ycol)
        check(res_fq["n_perm"] == 12 and res_bs["n_perm"] == 12, f"expected 12 permutations on {ycol}")
        close(res_fq["rho"], exp_rho, 1e-4, f"cores rho {ycol}")
        check(res_fq["tail"] == exp_fq_tail and res_bs["tail"] == exp_bs_tail, f"cores tail mismatch on {ycol}")
        if exp_jmin is not None and exp_jmax is not None:
            close(res_fq["jack_min"], exp_jmin, 5e-4, f"jack_min {ycol}")
            close(res_fq["jack_max"], exp_jmax, 5e-4, f"jack_max {ycol}")

    _, conf_rows = read_tsv(san_dir / "results/hk23_ecological_confounding_partial_corrs.tsv")
    conf_map = {r["target_or_pool"]: r for r in conf_rows}
    hk_hxd = [(r["habitat"], r["depth"]) for r in cores_rows]
    x_cores = [float(r["x"]) for r in cores_rows]
    for label, ycol in (
        ("23S_297515_core", "y_23S_297515_rp"),
        ("Sec61_2534730", "y_Sec61_2534730_rp"),
        ("UNSEL_all_arch_mrna", "y_UNSEL_all_arch_rp"),
        ("UNSEL_4mem_arch_mrna", "y_UNSEL_4mem_arch_rp"),
        ("UNSEL_ribo_arch_mrna", "y_UNSEL_ribo_arch_rp"),
        ("UNSEL_EF1A_arch_mrna", "y_UNSEL_EF1A_arch_rp"),
        ("SEL_rho70_arch(15)", "y_SEL_rho70_arch_rp"),
        ("UNSEL_ctrl_bact(75)", "y_UNSEL_ctrl_bact_rp"),
        ("UNSEL_ctrl_euk(93)", "y_UNSEL_ctrl_euk_rp"),
    ):
        yv = [float(r[ycol]) for r in cores_rows]
        rp_hxd, _, r2y = adj_spearman(x_cores, yv, hk_hxd)
        cr = conf_map[label]
        close(rp_hxd, float(cr["partial_rank_H_by_D"]), 1e-4, f"partial_rank_H_by_D {label}")
        close(r2y, float(cr["r2_y_rank_H_by_D"]), 2e-4, f"r2_y_rank_H_by_D {label}")

    b4_sub["cores_12perm_and_partial_hxd"] = {
        "provenance_label": PROV_SCORES,
        "permutations": 12,
        "targets_verified": len(core_expectations),
    }

    # 4.2 Load compact clean selection matrix (1,988 targets x 47 runs)
    with (san_dir / "inputs/hk23_sz24_clean_selection_matrix.tsv").open(encoding="utf-8", newline="") as fh:
        rdr = csv.reader(fh, delimiter="\t")
        mat_hdr = next(rdr)
        check(mat_hdr[:6] == ["row_type", "target_id", "target_class", "family", "best_domain", "provenance_track"], "unexpected matrix header")
        run_ids_47 = mat_hdr[6:]
        check(len(run_ids_47) == 47, f"expected 47 run columns in clean matrix, got {len(run_ids_47)}")
        mat_meta: dict[str, list[str]] = {}
        mat_targets: list[tuple[str, str, str, str, list[float]]] = []
        for row in rdr:
            check(row[5] == "proxy", "non-proxy row in clean selection matrix")
            if row[0] == "sample_meta":
                mat_meta[row[1]] = row[6:]
            elif row[0] == "target":
                vals = [float(x) for x in row[6:]]
                check(all(v >= 0.0 and math.isfinite(v) for v in vals), f"invalid abundance value in matrix {row[1]}")
                mat_targets.append((row[1], row[2], row[3], row[4], vals))

    cls_cnt = Counter(x[1] for x in mat_targets)
    check(cls_cnt == Counter({"arch_clean": 1811, "ctrl_euk": 93, "ctrl_bact": 75, "x11_rrna": 7, "ctrl_local_rrna": 2}),
          f"clean matrix target class counts mismatch: {dict(cls_cnt)}")
    stt3_kept = [x[0] for x in mat_targets if x[1] == "arch_clean" and x[2] == "STT3"]
    check(stt3_kept == ["SRR35786808_2690793__STT3_TACK", "SRR35786808_849864__STT3_TACK"], f"unexpected STT3 in clean matrix: {stt3_kept}")

    hk_idx = [i for i, c in enumerate(mat_meta["cohort"]) if c == "HK23_RNA"]
    sz_f9 = [i for i, c in enumerate(mat_meta["cohort"]) if c == "SZ_field9"]
    sz_m15 = [i for i, c in enumerate(mat_meta["cohort"]) if c == "SZ_micro15"]
    check(len(hk_idx) == 23 and len(sz_f9) == 9 and len(sz_m15) == 15, "clean matrix cohort counts mismatch")

    t_map = {x[0]: x[4] for x in mat_targets}
    rp_47 = [float(x) for x in mat_meta["read_pairs"]]
    hk_rp = [rp_47[i] for i in hk_idx]
    hk_hab = [mat_meta["habitat_or_treatment"][i] for i in hk_idx]
    hk_dep = [mat_meta["depth_or_rep"][i] for i in hk_idx]
    hk_cfq = [mat_meta["core_fastq"][i] for i in hk_idx]
    hk_cbs = [mat_meta["core_biosample"][i] for i in hk_idx]
    hk_groups = list(zip(hk_hab, hk_dep))

    arch_clean_ids = [x[0] for x in mat_targets if x[1] == "arch_clean"]
    arch_4mem_ids = [x[0] for x in mat_targets if x[1] == "arch_clean" and x[2] in ("Sec61", "STT3", "VATPase_B", "VATPase_c")]
    ctrl_bact_ids = [x[0] for x in mat_targets if x[1] == "ctrl_bact"]
    ctrl_euk_ids = [x[0] for x in mat_targets if x[1] == "ctrl_euk"]
    check(len(arch_4mem_ids) == 188, f"expected 188 clean 4-membrane targets, got {len(arch_4mem_ids)}")

    x16_id = "X11_16S_07_mature_154735_423872"
    x_hk = [t_map[x16_id][i] / hk_rp[k] for k, i in enumerate(hk_idx)]
    xc_hk = residual(midranks(x_hk), [0] * 23)
    xc_norm = math.sqrt(dot(xc_hk, xc_hk))

    # 4.3 Live recomputation of BOTH Rule A (fixed_top_15) and Rule B (threshold_ge_0p70) from clean matrix
    arch_hk_vecs: dict[str, list[float]] = {}
    arch_rk_u: dict[str, list[float]] = {}
    for tid in arch_clean_ids:
        v = [t_map[tid][i] / hk_rp[k] for k, i in enumerate(hk_idx)]
        rc = residual(midranks(v), [0] * 23)
        nrm = math.sqrt(dot(rc, rc))
        check(nrm > 0.0, f"zero-variance clean target {tid}")
        arch_hk_vecs[tid] = v
        arch_rk_u[tid] = [z / nrm for z in rc]

    _, dual_rows = read_tsv(san_dir / "results/hk23_null_reselection_dual_rules.tsv")
    dual_perm_map = {
        (r["core_label"], r["selection_rule"], r["core_map"]): r
        for r in dual_rows
        if r["row_type"] == "perm_row"
    }
    dual_sum_map = {
        (r["core_label"], r["selection_rule"]): r
        for r in dual_rows
        if r["row_type"] == "rule_summary"
    }
    check(len(dual_perm_map) == 48 and len(dual_sum_map) == 4, "expected 48 perm_rows + 4 rule_summaries in dual rules table")

    obs_top15: list[str] = []
    obs_ge70: list[str] = []
    dual_tail_summary: dict[str, Any] = {}

    for c_label, c_list in (("fastq_scs_9_2", hk_cfq), ("biosample_scs_9_3", hk_cbs)):
        perms = core_permutations(hk_hab, c_list, hk_dep)
        check(len(perms) == 12, f"expected 12 core permutations for {c_label}")
        rule_a_stats: list[tuple[bool, float, float]] = []
        rule_b_stats: list[tuple[bool, bool, float, float]] = []
        for cmap, p in perms:
            is_id = p == list(range(23))
            xp_raw = [x_hk[j] for j in p]
            xp_u = [xc_hk[j] / xc_norm for j in p]
            scored = [(dot(xp_u, arch_rk_u[tid]), tid) for tid in arch_clean_ids]
            scored.sort(key=lambda z: (-round(z[0], 12), z[1]))

            # Rule A: fixed_top_15
            rho_15 = round(scored[14][0], 12)
            above = [tid for rv, tid in scored if round(rv, 12) > rho_15]
            tied = [tid for rv, tid in scored if round(rv, 12) == rho_15]
            need = 15 - len(above)
            top15 = above + tied[:need]
            if is_id and c_label == "fastq_scs_9_2":
                obs_top15 = list(top15)
            pool_a = [math.fsum(arch_hk_vecs[tid][k] for tid in top15) for k in range(23)]
            a_raw = spearman(xp_raw, pool_a)
            a_adj, _, _ = adj_spearman(xp_raw, pool_a, hk_groups)
            ra = dual_perm_map[(c_label, "rule_a_fixed_top_15", cmap)]
            check(ra["selected_target_ids"].split(";") == top15, f"Rule A selected targets mismatch {c_label} {cmap}")
            close(a_raw, float(ra["pooled_raw_rho"]), 1e-5, f"Rule A raw {c_label} {cmap}")
            close(a_adj, float(ra["pooled_adj_rho"]), 1e-5, f"Rule A adj {c_label} {cmap}")
            rule_a_stats.append((is_id, a_raw, a_adj))

            # Rule B: threshold_ge_0p70
            ge70 = [tid for rv, tid in scored if rv >= 0.70 - 1e-12]
            if is_id and c_label == "fastq_scs_9_2":
                obs_ge70 = list(ge70)
            rb = dual_perm_map[(c_label, "rule_b_threshold_ge_0p70", cmap)]
            if not ge70:
                check(rb["empty_set_flag"] == "1" and rb["n_selected"] == "0" and rb["pooled_raw_rho"] == "NA" and rb["pooled_adj_rho"] == "NA",
                      f"Rule B empty-set NA check failed {c_label} {cmap}")
                rule_b_stats.append((is_id, True, float("nan"), float("nan")))
            else:
                check(rb["empty_set_flag"] == "0" and rb["selected_target_ids"].split(";") == ge70, f"Rule B selected targets mismatch {c_label} {cmap}")
                pool_b = [math.fsum(arch_hk_vecs[tid][k] for tid in ge70) for k in range(23)]
                b_raw = spearman(xp_raw, pool_b)
                b_adj, _, _ = adj_spearman(xp_raw, pool_b, hk_groups)
                close(b_raw, float(rb["pooled_raw_rho"]), 1e-5, f"Rule B raw {c_label} {cmap}")
                close(b_adj, float(rb["pooled_adj_rho"]), 1e-5, f"Rule B adj {c_label} {cmap}")
                rule_b_stats.append((is_id, False, b_raw, b_adj))

        obs_a = next((r, a) for i, r, a in rule_a_stats if i)
        tail_a_raw = sum(1 for _, r, _ in rule_a_stats if r >= obs_a[0] - 1e-10)
        tail_a_adj = sum(1 for _, _, a in rule_a_stats if a >= obs_a[1] - 1e-10)
        sa = dual_sum_map[(c_label, "rule_a_fixed_top_15")]
        check(sa["exceeds_obs_raw"] == f"{tail_a_raw}/12" and sa["exceeds_obs_adj"] == f"{tail_a_adj}/12", f"Rule A summary tail mismatch {c_label}")

        obs_b = next((r, a) for i, em, r, a in rule_b_stats if i)
        non_empty_b = [(r, a) for _, em, r, a in rule_b_stats if not em]
        tail_b_raw = sum(1 for r, _ in non_empty_b if r >= obs_b[0] - 1e-10)
        tail_b_adj = sum(1 for _, a in non_empty_b if a >= obs_b[1] - 1e-10)
        sb = dual_sum_map[(c_label, "rule_b_threshold_ge_0p70")]
        check(sb["exceeds_obs_raw"] == f"{tail_b_raw}/{len(non_empty_b)}" and sb["exceeds_obs_adj"] == f"{tail_b_adj}/{len(non_empty_b)}",
              f"Rule B summary tail mismatch {c_label}")
        dual_tail_summary[c_label] = {
            "rule_a_raw_adj": f"{tail_a_raw}/12 | {tail_a_adj}/12",
            "rule_b_raw_adj": f"{tail_b_raw}/{len(non_empty_b)} | {tail_b_adj}/{len(non_empty_b)}",
            "rule_b_empty": 12 - len(non_empty_b),
        }

    check(dual_tail_summary["fastq_scs_9_2"] == {"rule_a_raw_adj": "9/12 | 5/12", "rule_b_raw_adj": "6/10 | 7/10", "rule_b_empty": 2},
          f"unexpected fastq dual-rule summary: {dual_tail_summary['fastq_scs_9_2']}")
    b4_sub["hk23_dual_null_reselection_from_matrix"] = {
        "provenance_label": PROV_SCORES,
        "clean_candidates": len(arch_clean_ids),
        "perm_rows_recomputed": 48,
        "tails": dual_tail_summary,
    }

    # 4.4 Live recomputation of hk23_loco_adjusted_sensitivity.tsv (all 322 rows!)
    _, loco_rows = read_tsv(san_dir / "results/hk23_loco_adjusted_sensitivity.tsv")
    check(len(loco_rows) == 322, f"expected 322 rows in hk23_loco_adjusted_sensitivity.tsv, got {len(loco_rows)}")
    loco_vecs: dict[str, list[float]] = {
        col: [float(r[col]) for r in cores_rows]
        for col in cores_rows[0]
        if col.startswith("y_")
    }
    loco_vecs["y_CLEAN_all_arch_rp"] = [math.fsum(t_map[t][i] for t in arch_clean_ids) / hk_rp[k] for k, i in enumerate(hk_idx)]
    loco_vecs["y_CLEAN_4mem_arch_rp"] = [math.fsum(t_map[t][i] for t in arch_4mem_ids) / hk_rp[k] for k, i in enumerate(hk_idx)]
    loco_vecs["y_CLEAN_SEL_top15_arch_rp"] = [math.fsum(t_map[t][i] for t in obs_top15) / hk_rp[k] for k, i in enumerate(hk_idx)]
    loco_vecs["y_CLEAN_SEL_ge70_arch_rp"] = [math.fsum(t_map[t][i] for t in obs_ge70) / hk_rp[k] for k, i in enumerate(hk_idx)]
    # Verify exact parity of matrix-derived 16S, 23S-297515, Sec61, and ctrl_bact against hk23_cores_input.tsv
    check([run_ids_47[i] for i in hk_idx] == [r["run"] for r in cores_rows], "HK23 run order mismatch between clean matrix and cores input")
    y_23s_hk = [t_map["X11_23S_297515_core788"][i] / hk_rp[k] for k, i in enumerate(hk_idx)]
    check(midranks(x_hk) == midranks(x_cores), "matrix vs cores 16S midrank parity failed")
    check(midranks(y_23s_hk) == midranks(loco_vecs["y_23S_297515_rp"]), "matrix vs cores 23S-297515 midrank parity failed")
    for lbl_p, mvec, cvec in (("16S", x_hk, x_cores), ("23S_297515", y_23s_hk, loco_vecs["y_23S_297515_rp"])):
        ratios = [cv / mv for mv, cv in zip(mvec, cvec) if mv > 0.0 and cv > 0.0]
        check(len(ratios) >= 15 and all((mv == 0.0) == (cv == 0.0) for mv, cv in zip(mvec, cvec)), f"matrix vs cores zero pattern mismatch on {lbl_p}")
        med_r = statistics.median(ratios)
        check(all(abs(rv - med_r) / med_r < 0.002 for rv in ratios), f"matrix vs cores per-run scaling mismatch on {lbl_p}")
    close(spearman(x_hk, y_23s_hk), spearman(x_cores, loco_vecs["y_23S_297515_rp"]), 1e-6, "matrix vs cores 23S-297515 parity")
    close(spearman(x_hk, [t_map["SRR35786807_2534730__Sec61_Asgard"][i] / hk_rp[k] for k, i in enumerate(hk_idx)]),
          spearman(x_cores, loco_vecs["y_Sec61_2534730_rp"]), 1e-6, "matrix vs cores Sec61 parity")
    close(spearman(x_hk, [math.fsum(t_map[t][i] for t in ctrl_bact_ids) / hk_rp[k] for k, i in enumerate(hk_idx)]),
          spearman(x_cores, loco_vecs["y_UNSEL_ctrl_bact_rp"]), 1e-6, "matrix vs cores ctrl_bact parity")

    # Precompute permutation schedules per (core_label, drop_core)
    loco_idx_map = {(r["target"], r["core_label"], r["drop_core"]): r for r in loco_rows}
    sched_cache: dict[tuple[str, str], tuple[list[int], list[tuple[str, list[int]]]]] = {}
    for clbl, clist in (("core", hk_cfq), ("core_biosample", hk_cbs)):
        for drop in ("none", "B1", "B2", "B3", "V1", "V2", "V3"):
            keep = [i for i in range(23) if f"{hk_hab[i]}{clist[i]}" != drop]
            perms_sub = core_permutations([hk_hab[i] for i in keep], [clist[i] for i in keep], [hk_dep[i] for i in keep])
            sched_cache[(clbl, drop)] = (keep, perms_sub)

    pair_diff_specs = {
        "diff_23S_297515_minus_ctrl_bact": "y_23S_297515_rp",
        "diff_CLEAN_4mem_arch_minus_ctrl_bact": "y_CLEAN_4mem_arch_rp",
        "diff_CLEAN_all_arch_minus_ctrl_bact": "y_CLEAN_all_arch_rp",
        "diff_Sec61_2534730_minus_ctrl_bact": "y_Sec61_2534730_rp",
        "diff_UNSEL_all_arch_minus_ctrl_bact": "y_UNSEL_all_arch_rp",
        "diff_UNSEL_ribo_arch_minus_ctrl_bact": "y_UNSEL_ribo_arch_rp",
    }

    loco_verified = 0
    for r in loco_rows:
        tgt, clbl, drop = r["target"], r["core_label"], r["drop_core"]
        keep, perms_sub = sched_cache[(clbl, drop)]
        check(int(r["n_runs"]) == len(keep) and int(r["n_perms"]) == len(perms_sub), f"LOCO n_runs/n_perms mismatch {tgt} {clbl} {drop}")
        if tgt == "y_CLEAN_stt3_purged_arch_rp":
            ref_r = loco_idx_map[("y_CLEAN_all_arch_rp", clbl, drop)]
            check(r["raw_rho_or_diff"] == ref_r["raw_rho_or_diff"] and r["adj_rho_or_diff"] == ref_r["adj_rho_or_diff"], "stt3_purged parity failed")
            loco_verified += 1
            continue
        if tgt == "diff_CLEAN_stt3_purged_minus_ctrl_bact":
            ref_r = loco_idx_map[("diff_CLEAN_all_arch_minus_ctrl_bact", clbl, drop)]
            check(r["raw_rho_or_diff"] == ref_r["raw_rho_or_diff"] and r["adj_rho_or_diff"] == ref_r["adj_rho_or_diff"], "diff stt3_purged parity failed")
            loco_verified += 1
            continue
        xs = [x_cores[i] for i in keep]
        gs = [hk_groups[i] for i in keep]
        if r["row_kind"].startswith("single_target"):
            ys = [loco_vecs[tgt][i] for i in keep]
            raw_obs = spearman(xs, ys)
            adj_obs, xr2, yr2 = adj_spearman(xs, ys, gs)
            close(raw_obs, float(r["raw_rho_or_diff"]), 1e-5, f"LOCO raw {tgt} {clbl} {drop}")
            close(adj_obs, float(r["adj_rho_or_diff"]), 1e-5, f"LOCO adj {tgt} {clbl} {drop}")
            close(xr2, float(r["x_r2_hxd"]), 1e-5, f"LOCO x_r2 {tgt} {clbl} {drop}")
            close(yr2, float(r["y_r2_hxd"]), 1e-5, f"LOCO y_r2 {tgt} {clbl} {drop}")
            # Verify exact permutation tail
            rx_c = residual(midranks(xs), [0] * len(xs))
            ry_c = residual(midranks(ys), [0] * len(ys))
            rx_e = residual(midranks(xs), gs)
            ry_e = residual(midranks(ys), gs)
            raw_ge = sum(1 for _, p in perms_sub if corr([rx_c[j] for j in p], ry_c) >= raw_obs - 1e-10)
            adj_ge = sum(1 for _, p in perms_sub if corr([rx_e[j] for j in p], ry_e) >= adj_obs - 1e-10)
            check(raw_ge == int(r["raw_tail_ge"]) and adj_ge == int(r["adj_tail_ge"]), f"LOCO tail mismatch {tgt} {clbl} {drop}")
        else:
            src_tgt = pair_diff_specs[tgt]
            ys = [loco_vecs[src_tgt][i] for i in keep]
            yb = [loco_vecs["y_UNSEL_ctrl_bact_rp"][i] for i in keep]
            raw_d = spearman(xs, ys) - spearman(xs, yb)
            adj_a, _, _ = adj_spearman(xs, ys, gs)
            adj_b, _, _ = adj_spearman(xs, yb, gs)
            adj_d = adj_a - adj_b
            close(raw_d, float(r["raw_rho_or_diff"]), 1e-5, f"LOCO diff raw {tgt} {clbl} {drop}")
            close(adj_d, float(r["adj_rho_or_diff"]), 1e-5, f"LOCO diff adj {tgt} {clbl} {drop}")
        loco_verified += 1

    sec61_loco_fq = [float(loco_idx_map[("y_Sec61_2534730_rp", "core", d)]["adj_rho_or_diff"]) for d in ("B1", "B2", "B3", "V1", "V2", "V3")]
    r297_loco_fq = [float(loco_idx_map[("y_23S_297515_rp", "core", d)]["adj_rho_or_diff"]) for d in ("B1", "B2", "B3", "V1", "V2", "V3")]
    close(min(sec61_loco_fq), -0.210296, 1e-4, "Sec61 LOCO min")
    close(max(sec61_loco_fq), 0.364758, 1e-4, "Sec61 LOCO max")
    close(min(r297_loco_fq), 0.940724, 1e-4, "23S-297515 LOCO min")
    close(max(r297_loco_fq), 0.986395, 1e-4, "23S-297515 LOCO max")
    b4_sub["hk23_loco_adjusted_sensitivity"] = {
        "provenance_label": PROV_SCORES,
        "rows_recomputed": loco_verified,
        "sec61_loco_adj_range": [round(min(sec61_loco_fq), 4), round(max(sec61_loco_fq), 4)],
        "rrna_297515_loco_adj_range": [round(min(r297_loco_fq), 4), round(max(r297_loco_fq), 4)],
    }

    # 4.5 Live recomputation of ALL 466 rows of shenzhen24_clean_protein_and_rrna_sensitivity.tsv from clean matrix
    _, sz_sens = read_tsv(san_dir / "results/shenzhen24_clean_protein_and_rrna_sensitivity.tsv")
    check(len(sz_sens) == 466, f"expected 466 rows in shenzhen24_clean_protein_and_rrna_sensitivity.tsv, got {len(sz_sens)}")
    run_to_i = {rid: i for i, rid in enumerate(run_ids_47)}
    x_all47 = [t_map[x16_id][i] / rp_47[i] for i in range(47)]
    sz_panel_vecs = {
        "rho_23S_297515": [t_map["X11_23S_297515_core788"][i] / rp_47[i] for i in range(47)],
        "rho_clean_hk_top15": [math.fsum(t_map[t][i] for t in obs_top15) / rp_47[i] for i in range(47)],
        "rho_clean_hk_ge70_13": [math.fsum(t_map[t][i] for t in obs_ge70) / rp_47[i] for i in range(47)],
        "rho_clean_unsel_arch_1811": [math.fsum(t_map[t][i] for t in arch_clean_ids) / rp_47[i] for i in range(47)],
        "rho_ctrl_bact_75": [math.fsum(t_map[t][i] for t in ctrl_bact_ids) / rp_47[i] for i in range(47)],
        "rho_ctrl_euk_93": [math.fsum(t_map[t][i] for t in ctrl_euk_ids) / rp_47[i] for i in range(47)],
    }
    subset_455_vals: dict[str, list[float]] = defaultdict(list)
    sz_top15_vs_bact_455: Counter[str] = Counter()
    sz_top15_vs_bact_triplets: Counter[str] = Counter()
    intact_triplet_count = 0
    for r in sz_sens:
        rk = r["row_kind"]
        if rk == "envelope_455":
            continue
        if r["cohort_or_subset"] == "SZ_field9":
            idxs = sz_f9
        elif r["cohort_or_subset"] == "SZ_micro15":
            idxs = sz_m15
        elif r["cohort_or_subset"] == "SZ_all24":
            idxs = sz_f9 + sz_m15
        else:
            idxs = sz_f9 + [run_to_i[m] for m in r["microcosm_runs"].split("+")]
        xv = [x_all47[i] for i in idxs]
        row_vals: dict[str, float] = {}
        for col, vec in sz_panel_vecs.items():
            val = spearman(xv, [vec[i] for i in idxs])
            row_vals[col] = val
            close(val, float(r[col]), 1e-5, f"SZ {r['cohort_or_subset']} {col}")
            if rk == "subset_9plus3":
                subset_455_vals[col].append(val)
        if rk in ("subset_9plus3", "intact_treatment_triplet"):
            diff_tb = row_vals["rho_clean_hk_top15"] - row_vals["rho_ctrl_bact_75"]
            cmp_tag = "higher" if diff_tb > 1e-9 else ("lower" if diff_tb < -1e-9 else "equal")
            if rk == "subset_9plus3":
                sz_top15_vs_bact_455[cmp_tag] += 1
            else:
                sz_top15_vs_bact_triplets[cmp_tag] += 1
        if rk == "intact_treatment_triplet":
            intact_triplet_count += 1
    check(intact_triplet_count == 5 and len(subset_455_vals["rho_23S_297515"]) == 455, "SZ 455 subsets / 5 triplets count mismatch")
    check(
        sz_top15_vs_bact_455["higher"] == 206
        and sz_top15_vs_bact_455["equal"] == 21
        and sz_top15_vs_bact_455["lower"] == 228,
        f"SZ 455 top15 vs bact head-to-head mismatch: {dict(sz_top15_vs_bact_455)}",
    )
    check(
        sz_top15_vs_bact_triplets["higher"] == 4
        and sz_top15_vs_bact_triplets["equal"] == 0
        and sz_top15_vs_bact_triplets["lower"] == 1,
        f"SZ 5-triplet top15 vs bact head-to-head mismatch: {dict(sz_top15_vs_bact_triplets)}",
    )
    env_map = {r["cohort_or_subset"]: r for r in sz_sens if r["row_kind"] == "envelope_455"}
    for col, vals in subset_455_vals.items():
        close(min(vals), float(env_map["SZ_455_min"][col]), 1e-5, f"SZ_455_min {col}")
        close(statistics.median(vals), float(env_map["SZ_455_median"][col]), 1e-5, f"SZ_455_median {col}")
        close(max(vals), float(env_map["SZ_455_max"][col]), 1e-5, f"SZ_455_max {col}")
    check(max(subset_455_vals["rho_clean_hk_top15"]) < max(subset_455_vals["rho_ctrl_bact_75"]), "SZ top15 max should trail bact max")
    b4_sub["shenzhen24_455_subsets_and_triplets"] = {
        "provenance_label": PROV_SCORES,
        "rows_recomputed": len(sz_sens),
        "subsets_455_top15_max_vs_bact_max": [round(max(subset_455_vals["rho_clean_hk_top15"]), 4),
                                              round(max(subset_455_vals["rho_ctrl_bact_75"]), 4)],
        "subsets_455_297515_range": [round(min(subset_455_vals["rho_23S_297515"]), 4),
                                     round(max(subset_455_vals["rho_23S_297515"]), 4)],
        "top15_vs_bact_455_higher_equal_lower": [
            sz_top15_vs_bact_455["higher"],
            sz_top15_vs_bact_455["equal"],
            sz_top15_vs_bact_455["lower"],
        ],
        "top15_vs_bact_5triplets_higher_equal_lower": [
            sz_top15_vs_bact_triplets["higher"],
            sz_top15_vs_bact_triplets["equal"],
            sz_top15_vs_bact_triplets["lower"],
        ],
    }

    # 4.6 Live recomputation of common-support HK DNA/RNA archive label conflicts + HK RNA/DNA enrichment
    _, conf_slices = read_tsv(san_dir / "results/hk_dna_rna_common_support_conflicts.tsv")
    _, conf_sum = read_tsv(san_dir / "results/hk_dna_rna_common_support_summary.tsv")
    check(len(conf_slices) == 24 and len(conf_sum) == 22, "common support conflict table counts mismatch")
    c18 = [r for r in conf_slices if r["in_common18_strict_unique"] == "1"]
    c20 = [r for r in conf_slices if r["in_common20_shared"] == "1"]
    fq22 = [r for r in conf_slices if r["in_fq22"] == "1"]
    check(len(c18) == 18 and len(c20) == 20 and len(fq22) == 22, "common18/common20/fq22 slice counts mismatch")
    for sr in conf_sum:
        if sr["support_set"] == "all23_dna_runs_unmatched_group_sizes":
            continue
        sub = c18 if sr["support_set"] == "common18_strict_unique" else (fq22 if sr["support_set"] == "fq22_all_fastq_matched" else c20)
        mk = sr["marker_class"]
        sc = "mka" if sr["abundance_scale"] == "sum_mean_ka" else "rp"
        if sr["metric_kind"] == "rna_dna_pooled_correlation":
            rx = [float(r[f"rna_{sc}_{mk}"]) for r in sub]
            dfq = [float(r[f"dna_fq_{sc}_{mk}"]) for r in sub]
            v_fq = spearman(rx, dfq)
            close(v_fq, float(sr["fastq_library_value"]), 1e-5, f"common support fq {mk} {sr['support_set']}")
            if sr["biosample_value"] != "NA_unmatched_support":
                bs_pref = "dna_bs_col1_mka" if "first_srr" in sr["support_set"] else ("dna_bs_col2_mka" if "second_srr" in sr["support_set"] else f"dna_bs_{sc}")
                dbs = [float(r[f"{bs_pref}_{mk}"]) for r in sub]
                v_bs = spearman(rx, dbs)
                close(v_bs, float(sr["biosample_value"]), 1e-5, f"common support bs {mk} {sr['support_set']}")
                check(int(v_fq > 0.0 and v_bs < 0.0) == int(sr["direction_reverses"]), f"direction reversal flag mismatch {mk}")
        else:
            sss_fq = [float(r[f"dna_fq_{sc}_{mk}"]) for r in sub if r["habitat_code"] == "SSS"]
            scs_fq = [float(r[f"dna_fq_{sc}_{mk}"]) for r in sub if r["habitat_code"] == "SCS"]
            sss_bs = [float(r[f"dna_bs_{sc}_{mk}"]) for r in sub if r["habitat_code"] == "SSS"]
            scs_bs = [float(r[f"dna_bs_{sc}_{mk}"]) for r in sub if r["habitat_code"] == "SCS"]
            r_fq = statistics.mean(sss_fq) / statistics.mean(scs_fq)
            r_bs = statistics.mean(sss_bs) / statistics.mean(scs_bs)
            close(r_fq, float(sr["fastq_library_value"]), 1e-5, f"diazo fq ratio {sr['support_set']}")
            close(r_bs, float(sr["biosample_value"]), 1e-5, f"diazo bs ratio {sr['support_set']}")
            check(r_fq > 1.0 and r_bs < 1.0 and sr["direction_reverses"] == "1", "diazo direction reversal failed")

    _, pmat = read_tsv(san_dir / "results/hk23_paired_rna_dna_matrix.tsv")
    _, enr_rows = read_tsv(san_dir / "results/hk23_rna_dna_enrichment_summary.tsv")
    enr_map = {r["label"]: r for r in enr_rows}
    for lbl, rcol, dcol in (
        ("X11_16S_mat", "X11_16S_mat_RNA_ka", "X11_16S_mat_DNA_ka"),
        ("X11_23S_297515_core", "X11_23S_297515_core_RNA_ka", "X11_23S_297515_core_DNA_ka"),
        ("X11_23S_565186_arch", "X11_23S_565186_arch_RNA_ka", "X11_23S_565186_arch_DNA_ka"),
        ("X11_23S_1604880_euk", "X11_23S_1604880_euk_RNA_ka", "X11_23S_1604880_euk_DNA_ka"),
        ("X11_23S_circ80", "X11_23S_circ80_RNA_ka", "X11_23S_circ80_DNA_ka"),
        ("Sec61_2534730", "Sec61_2534730_RNA_ka", "Sec61_2534730_DNA_ka"),
    ):
        rsum = sum(float(r[rcol]) for r in pmat if r[rcol] != "")
        dsum = sum(float(r[dcol]) for r in pmat if r[dcol] != "")
        dpos = sum(1 for r in pmat if r[dcol] != "" and float(r[dcol]) > 0.0)
        er = enr_map[lbl]
        close(rsum, float(er["rna23_sum_mean_ka"]), 0.02, f"enrichment rna_sum {lbl}")
        close(dsum, float(er["dna23_sum_mean_ka"]), 0.02, f"enrichment dna_sum {lbl}")
        check(dpos == int(er["dna23_pos"]), f"enrichment dna23_pos mismatch on {lbl}")
    check(int(enr_map["X11_23S_1604880_euk"]["dna23_pos"]) == 22, "1604880_euk must be present in 22/23 HK DNA runs")
    b4_sub["hk_common_support_conflicts_and_enrichment"] = {
        "provenance_label": PROV_SCORES,
        "common_support_summary_rows_recomputed": 21,
        "common18_slices": 18,
        "common20_slices": 20,
        "euk1604880_dna_pos": 22,
    }

    # ==================================================================
    # BLOCK 5: Stored archive metadata, orthology/MAG/RPL5 audits, replay provenance & Tier 2 (checked_against_stored_summary)
    # ==================================================================
    b5_sub: dict[str, dict[str, Any]] = {}

    _, purge_rows = read_tsv(san_dir / "results/orthology_purge_breakdown.tsv")
    n_purged = sum(int(r["n_contigs"]) for r in purge_rows if r["status"] == "purged")
    n_kept = sum(int(r["n_contigs"]) for r in purge_rows if r["status"] == "retained_clean")
    check(n_purged == 492 and n_kept == 1811 and n_purged + n_kept == 2303, f"orthology purge accounting mismatch: {n_purged}+{n_kept}")

    _, mag12_rows = read_tsv(san_dir / "results/mag_12hits_provenance.tsv")
    check(len(mag12_rows) == 14, f"expected 14 rows in mag_12hits_provenance.tsv, got {len(mag12_rows)}")
    mag_contigs = {r["pilot_contig_id"] for r in mag12_rows}
    mag_bins = {r["mag_bin_id"] for r in mag12_rows}
    check(len(mag_contigs) == 12 and len(mag_bins) == 8, f"MAG 12-hit / 8-bin mismatch: {len(mag_contigs)} / {len(mag_bins)}")
    m749 = [r for r in mag12_rows if r["pilot_contig_id"] == "SRR35786808_749255"]
    check(len(m749) == 1 and m749[0]["mag_bin_id"] == "bin.161" and int(m749[0]["aln_len_bp"]) == 240 and float(m749[0]["nt_pident"]) == 100.0,
          "mag_12hits_provenance bin.161 240/240 check failed")

    _, rpl5_audit = read_tsv(san_dir / "results/rpl5_1467063_audit.tsv")
    check(len(rpl5_audit) == 70, f"expected 70 rows in rpl5_1467063_audit.tsv, got {len(rpl5_audit)}")
    tblastn_rpl5 = [r for r in rpl5_audit if r["audit_section"] == "tblastn_protein_annotation"]
    check(len(tblastn_rpl5) == 12 and all(r["overlaps_read_222bp_897_1118"] == "0" for r in tblastn_rpl5),
          "rpl5_1467063_audit TBLASTN core must have 0 overlap with 897..1118")
    orf_rpl5 = {r["subject_id"]: r for r in rpl5_audit if r["audit_section"] == "pyrodigal_orf_structure"}
    check("ORF_2_397_948_-" in orf_rpl5 and "ORF_3_966_1241_-" in orf_rpl5, "missing expected ORFs in rpl5_1467063_audit.tsv")

    _, dna_donors = read_tsv(san_dir / "results/dna_provenance_competing_donors.tsv")
    check(len(dna_donors) == 302 and all(r["arch8_mag_match"] == "unbinned" for r in dna_donors), "dna_provenance_competing_donors check failed")
    dna_targets = {r["target"] for r in dna_donors}
    check(len(dna_targets) == 302, f"expected 302 unique query targets in dna_provenance_competing_donors.tsv, got {len(dna_targets)}")
    dna_best_counts = Counter(r["best_dna_contig"] for r in dna_donors)
    dna_distinct_contigs = len(dna_best_counts)
    dna_repeated_twice = sum(1 for c in dna_best_counts.values() if c == 2)
    check(
        dna_distinct_contigs == 284 and dna_repeated_twice == 18 and set(dna_best_counts.values()) == {1, 2},
        f"DNA distinct best contig audit mismatch: distinct={dna_distinct_contigs} repeated_twice={dna_repeated_twice}",
    )
    dna_aln_eq_qlen = sum(1 for r in dna_donors if int(r["aln_bp"]) == int(r["qlen_bp"]))
    dna_aln_lt_half = sum(1 for r in dna_donors if 2 * int(r["aln_bp"]) < int(r["qlen_bp"]))
    check(dna_aln_eq_qlen == 24 and dna_aln_lt_half == 141, f"DNA alignment-length counts mismatch: eq={dna_aln_eq_qlen} lt_half={dna_aln_lt_half}")
    dna_stt3_count = sum(1 for r in dna_donors if r["family"] == "STT3")
    dna_non_stt3_count = len(dna_donors) - dna_stt3_count
    check(dna_stt3_count == 66 and dna_non_stt3_count == 236, f"DNA STT3 split mismatch: stt3={dna_stt3_count} non_stt3={dna_non_stt3_count}")
    arch_clean_set = set(arch_clean_ids)
    dna_in_clean_1811 = sum(1 for r in dna_donors if r["target"] in arch_clean_set)
    dna_outside_clean_by_fam = Counter(r["family"] for r in dna_donors if r["target"] not in arch_clean_set)
    check(
        dna_in_clean_1811 == 226 and dna_outside_clean_by_fam == Counter({"STT3": 66, "VATPase_B": 7, "VATPase_c": 3}),
        f"DNA clean-panel join mismatch: in_clean={dna_in_clean_1811} outside={dict(dna_outside_clean_by_fam)}",
    )
    mag_target_set = {r["target_id"] for r in mag12_rows}
    mag_dna_overlap = sorted(mag_target_set & dna_targets)
    mag_outside_clean = sorted(mag_target_set - arch_clean_set)
    check(len(mag_dna_overlap) == 6, f"expected 6 MAG-linked queries overlapping 302 DNA rows, got {len(mag_dna_overlap)}")
    check(
        len(mag_outside_clean) == 2 and all("__STT3_" in t for t in mag_outside_clean),
        f"expected 2 MAG-linked STT3 queries outside clean 1811 panel, got {mag_outside_clean}",
    )
    b5_sub["orthology_mag12_rpl5_and_donors"] = {
        "provenance_label": PROV_SUMMARY,
        "purged_vs_retained": [n_purged, n_kept],
        "mag_unique_contigs_and_bins": [len(mag_contigs), len(mag_bins)],
        "rpl5_audit_rows": len(rpl5_audit),
        "dna_query_best_hit_rows": len(dna_donors),
        "dna_distinct_best_contig_ids": dna_distinct_contigs,
        "dna_best_contig_ids_repeated_twice": dna_repeated_twice,
        "dna_aln_eq_query_len": dna_aln_eq_qlen,
        "dna_aln_lt_half_query_len": dna_aln_lt_half,
        "dna_non_stt3_rows": dna_non_stt3_count,
        "dna_stt3_rows": dna_stt3_count,
        "dna_joining_clean_1811_panel": dna_in_clean_1811,
        "dna_outside_clean_1811_by_family": dict(sorted(dna_outside_clean_by_fam.items())),
        "mag_queries_overlapping_dna_302": len(mag_dna_overlap),
        "mag_stt3_queries_outside_clean_1811": len(mag_outside_clean),
    }

    _, prov_rows = read_tsv(san_dir / "results/fit_replay_provenance.tsv")
    check(len(prov_rows) == 205, f"expected 205 rows in fit_replay_provenance.tsv, got {len(prov_rows)}")
    prov_in_scores = {r["fit_id"] for r in prov_rows if r["in_scores_tsv"] == "yes"}
    non_sitesum_scores = {fid for fid in scores_by_fit if not fid.endswith("_sitesum")}
    check(prov_in_scores == non_sitesum_scores and len(prov_in_scores) == 135, "fit_replay_provenance vs scores.tsv ID mismatch")
    check(all(len(r["alignment_sha256"]) == 64 and r["iqtree_version"] == "3.1.4" and r["seed"] == "161" for r in prov_rows),
          "fit_replay_provenance metadata invariant failed")
    nonempty_model_flags = sum(1 for r in prov_rows if r["model_flags"].strip())
    check(nonempty_model_flags == 0, f"expected 0 nonempty model_flags in fit_replay_provenance.tsv, got {nonempty_model_flags}")
    b5_sub["fit_replay_provenance_205"] = {
        "provenance_label": PROV_SUMMARY,
        "total_fits_documented": len(prov_rows),
        "joined_to_scores_tsv": len(prov_in_scores),
        "nonempty_model_flags": nonempty_model_flags,
    }

    _, hk24 = read_tsv(san_dir / "results/hong_kong_24slice_reconciliation.tsv")
    check(len(hk24) == 24, "expected 24 physical HK slices")
    rna_runs = [r for r in hk24 if r["rna_run"] != "MISSING"]
    dna_runs = [r for r in hk24 if r["dna_run_by_fastq_lib"] != "MISSING"]
    dna_conflicts = [r for r in dna_runs if r["dna_bs_matches_fastq"] == "archive_label_conflict"]
    pond17_yes = [r for r in rna_runs if r["rna_in_pond_17"] == "yes"]
    dec23_backfill = [r for r in rna_runs if "23 Dec 2026" in r["rna_logan_contigs_last_mod"]]
    check(len(rna_runs) == 23 and len(dna_runs) == 23 and len(dna_conflicts) == 21 and len(pond17_yes) == 17 and len(dec23_backfill) == 6,
          "HK 24-slice reconciliation invariant failed")

    _, logan70 = read_tsv(san_dir / "results/logan_70run_summary.tsv")
    check(len(logan70) == 70 and all(r["contigs_status"] == "200" and r["unitigs_status"] == "200" for r in logan70), "Logan 70-run HTTP 200 check failed")
    check(Counter(r["project"] for r in logan70) == Counter({"PRJNA1344283": 23, "PRJNA1344282": 23, "PRJNA1176214": 9, "PRJNA1281289": 15}),
          "Logan 70-run project split mismatch")

    _, sz24 = read_tsv(san_dir / "results/shenzhen_metadata_audit.tsv")
    sz_micro = [r for r in sz24 if r["project"] == "PRJNA1281289"]
    sz_field = [r for r in sz24 if r["project"] == "PRJNA1176214"]
    check(len(sz24) == 24 and len(sz_micro) == 15 and len(sz_field) == 9, "Shenzhen 24-run split mismatch")
    check(all(int(r["total_contigs"]) >= 1100000 and int(r["bact_ctrl_mrnas_hit_of_75"]) >= 24 for r in sz_micro),
          "PRJNA1281289 shotgun metatranscriptome threshold failed")

    cits = json.loads((san_dir / "results/citations_verified.json").read_text(encoding="utf-8"))
    cit_list = cits.get("citations", [])
    check(len(cit_list) == 25 and int(cits["total_citations"]) == 25 and cits.get("all_http_200") is True and all(c.get("http_status") == 200 for c in cit_list),
          "25/25 live HTTP 200 citations check failed")
    b5_sub["hk24_logan70_shenzhen24_and_citations"] = {
        "provenance_label": PROV_SUMMARY,
        "logan_http_200_runs": 70,
        "hk_dna_label_conflicts": len(dna_conflicts),
        "sz_microcosm_shotgun_runs": len(sz_micro),
        "verified_citations": len(cit_list),
    }

    # Tier 2 structural + masking input reconciliation + duplicate anchor replay checks
    _, qmb_rec = read_tsv(san_dir / "results/tier2_masking_inputs_reconciliation.tsv")
    check(len(qmb_rec) == 18, f"expected 18 rows in tier2_masking_inputs_reconciliation.tsv, got {len(qmb_rec)}")
    qmb_outcomes = Counter(r["outcome_label"] for r in qmb_rec)
    check(qmb_outcomes == Counter({"unique_surviving_split": 7, "ambiguous_masking_set": 5, "masking_conflict": 5, "threshold_bound": 1}),
          f"QMB outcome taxonomy mismatch: {dict(qmb_outcomes)}")
    no_op_rows = [r for r in qmb_rec if r["no_op_mask_flag"] == "1"]
    check(len(no_op_rows) == 2 and all(int(r["masked_cells"]) == 0 and r["input_alignment_sha256"] == r["masked_alignment_sha256"] for r in no_op_rows),
          "QMB no_op_mask_flag invariant failed")
    check(all(r["survivor_set"] == "none" for r in qmb_rec if r["outcome_label"] == "masking_conflict"),
          "masking_conflict rows must have survivor_set == none")
    pair_groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in qmb_rec:
        if r["pair_group_id"].startswith("pair_"):
            pair_groups[r["pair_group_id"]].append(r)
    check(len(pair_groups) == 7 and all(len(v) == 2 for v in pair_groups.values()), "expected 7 FIT/HC pairs in QMB reconciliation")
    for pg, pair_r in pair_groups.items():
        a_r, b_r = sorted(pair_r, key=lambda x: x["analysis_mode"])
        check(a_r["analysis_mode"] == "fit_empirical" and b_r["analysis_mode"] == "hard_cap", f"pair {pg} modes mismatch")
        for same_col in ("input_alignment_sha256", "masked_alignment_sha256", "masked_reports_sha256", "columns_evaluated", "masked_cells", "rho_cap", "k80_radius"):
            check(a_r[same_col] == b_r[same_col], f"pair {pg} differed on {same_col}")
        check(a_r["pendants_survival_vector"] != b_r["pendants_survival_vector"], f"pair {pg} must differ on pendants_survival_vector")

    t2_json = json.loads((san_dir / "results/tier2_workflow_bounds.json").read_text(encoding="utf-8"))
    _, t2_tsv = read_tsv(san_dir / "results/tier2_workflow_summary.tsv")
    tx = t2_json["texas_prespecified_endpoints_from_entry"]
    check(tx["full_texas_n45_rho"] == 0.71 and tx["replication_texas_n34_rho"] == 0.75 and tx["prespecified_threshold_rho"] == 0.80,
          "Texas pre-specified endpoint values mismatch")
    check(tx["full_texas_n45_rho"] < tx["prespecified_threshold_rho"] and tx["replication_texas_n34_rho"] < tx["prespecified_threshold_rho"],
          "Texas threshold comparison failed")
    check(tx["shenzhen_nonzero_pair_runs_disclosed_in_svg"] == 3, "Shenzhen SVG nonzero count mismatch")

    wfs = t2_json["workflows"]
    exp_wf_counts = {
        "phylo.sequence.audit": 37,
        "sequence.alignment-uniform-phylogeny.v1": 11,
        "sequence.quartet-masking-bounds.v1": 18,
        "sequence.certified-compare.v1": 13,
    }
    json_rids: set[str] = set()
    for wfid, exp_c in exp_wf_counts.items():
        wobj = wfs[wfid]
        check(wobj["run_count"] == exp_c and len(wobj["runs"]) == exp_c, f"Tier 2 run count mismatch on {wfid}")
        for r in wobj["runs"]:
            json_rids.add(r["run_id"])
    tsv_by_id = {r["run_id"]: r for r in t2_tsv}
    check(len(t2_tsv) == 79 and t2_json["total_runs"] == 79 and t2_json["unique_input_runs"] == 76 and json_rids == set(tsv_by_id),
          "Tier 2 79-run (76 unique + 3 replays) parity mismatch")

    # Verify exact 3 Euk_Homo anchor-panel replays match their parent Q1 input_sha256
    dup_rows = [r for r in t2_tsv if r["is_duplicate_execution"] == "1"]
    check(len(dup_rows) == 3, f"expected 3 duplicate Euk_Homo anchor replays, got {len(dup_rows)}")
    for dr in dup_rows:
        parent = tsv_by_id[dr["duplicate_of_run_id"]]
        check(dr["input_sha256"] == parent["input_sha256"] and dr["outcome_label"] == parent["outcome_label"],
              f"duplicate replay mismatch on {dr['run_id']} vs {dr['duplicate_of_run_id']}")

    # Verify 0 unexplained visible-input collisions in tier2_workflow_bounds.json QMB runs + parity vs reconciliation TSV
    qmb_j_by_id = {r["run_id"]: r for r in wfs["sequence.quartet-masking-bounds.v1"]["runs"]}
    for qr in qmb_rec:
        jr = qmb_j_by_id[qr["run_id"]]
        pv_j = ",".join(jr["pendants_survival_vector"]) if isinstance(jr["pendants_survival_vector"], list) else str(jr["pendants_survival_vector"])
        check(jr["outcome_label"] == qr["outcome_label"] and pv_j == qr["pendants_survival_vector"]
              and int(jr["no_op_mask_flag"]) == int(qr["no_op_mask_flag"]), f"QMB JSON vs TSV mismatch on {qr['run_id']}")
    qmb_runs_list = wfs["sequence.quartet-masking-bounds.v1"]["runs"]
    for rx, ry in itertools.combinations(qmb_runs_list, 2):
        vx = {k: v for k, v in rx.items() if k not in ("run_id", "surviving_splits", "outcome_label")}
        vy = {k: v for k, v in ry.items() if k not in ("run_id", "surviving_splits", "outcome_label")}
        check(not (vx == vy and rx.get("surviving_splits") != ry.get("surviving_splits")),
              f"unexplained QMB visible-input collision between {rx['run_id']} and {ry['run_id']}")

    psa_by_id = {r["run_id"]: r for r in wfs["phylo.sequence.audit"]["runs"]}
    for pref in ("PSA_ANC_23S_297515_arch_Euk_", "PSA_ANC_CAT_arch_Euk_"):
        for anc in ("Homo", "Arabidopsis", "Saccharomyces", "Acanthamoeba"):
            check(psa_by_id[pref + anc]["outcome_label"] == "gap_sensitive_under_model", f"expected gap_sensitive on {pref + anc}")
    check(all(r["outcome_label"] == "model_abstained" for r in wfs["sequence.alignment-uniform-phylogeny.v1"]["runs"]),
          "expected 11/11 alignment-free abstention")
    cc_by_id = {r["run_id"]: r for r in wfs["sequence.certified-compare.v1"]["runs"]}
    check(cc_by_id["CC_297515_arch_vs_08_378345"]["outcome_label"] == "unique_optimal_match" and cc_by_id["CC_297515_arch_vs_08_378345"]["forward_score"] == 3898,
          "CC 297515 vs 08_378345 check failed")

    qmb_tsv_rows = [r for r in t2_tsv if r["workflow_id"] == "sequence.quartet-masking-bounds.v1"]
    qmb_emp_outcomes = Counter(
        r["outcome_label"] for r in qmb_tsv_rows if r["run_role"] == "masking_hard_cap_empirical_branch_lengths"
    )
    qmb_unif_outcomes = Counter(
        r["outcome_label"] for r in qmb_tsv_rows if r["run_role"] == "masking_hard_cap_uniform_default_branch_lengths"
    )
    qmb_thresh_outcomes = Counter(
        r["outcome_label"] for r in qmb_tsv_rows if r["run_role"] == "masking_theoretical_k80_threshold"
    )
    qmb_cat_runs = [r["run_id"] for r in qmb_tsv_rows if "CAT" in r["run_id"]]
    check(
        sum(qmb_emp_outcomes.values()) == 10
        and qmb_emp_outcomes == Counter({"unique_surviving_split": 5, "ambiguous_masking_set": 5}),
        f"Tier 2 empirical masking breakdown mismatch: {dict(qmb_emp_outcomes)}",
    )
    check(
        sum(qmb_unif_outcomes.values()) == 7
        and qmb_unif_outcomes == Counter({"unique_surviving_split": 2, "masking_conflict": 5}),
        f"Tier 2 uniform-default masking breakdown mismatch: {dict(qmb_unif_outcomes)}",
    )
    check(
        qmb_thresh_outcomes == Counter({"threshold_bound": 1}),
        f"Tier 2 K80 threshold count mismatch: {dict(qmb_thresh_outcomes)}",
    )
    check(len(qmb_cat_runs) == 0, f"unexpected CAT masking runs in Tier 2 summary: {qmb_cat_runs}")

    psa_unique_rows = [
        r for r in t2_tsv if r["workflow_id"] == "phylo.sequence.audit" and r["is_duplicate_execution"] == "0"
    ]
    psa_unique_outcomes = Counter(r["outcome_label"] for r in psa_unique_rows)
    check(
        len(psa_unique_rows) == 34
        and psa_unique_outcomes == Counter({
            "split_supported_under_model": 10,
            "gap_sensitive_under_model": 13,
            "panel_12tax_partial_support": 8,
            "unresolved_under_model": 3,
        }),
        f"Tier 2 distinct sequence-audit breakdown mismatch: {dict(psa_unique_outcomes)}",
    )

    b5_sub["tier2_79_runs_and_masking_reconciliation"] = {
        "provenance_label": PROV_SUMMARY,
        "total_runs": 79,
        "unique_inputs": 76,
        "euk_homo_anchor_replays": 3,
        "qmb_fit_hc_pairs_reconciled": 7,
        "qmb_no_op_masks_flagged": 2,
        "qmb_masking_conflict_count": 5,
        "qmb_empirical_runs": sum(qmb_emp_outcomes.values()),
        "qmb_empirical_outcomes": dict(sorted(qmb_emp_outcomes.items())),
        "qmb_uniform_default_runs": sum(qmb_unif_outcomes.values()),
        "qmb_uniform_default_outcomes": dict(sorted(qmb_unif_outcomes.items())),
        "qmb_k80_threshold_runs": sum(qmb_thresh_outcomes.values()),
        "qmb_cat_masking_runs": len(qmb_cat_runs),
        "psa_distinct_inputs": len(psa_unique_rows),
        "psa_distinct_outcomes": dict(sorted(psa_unique_outcomes.items())),
    }

    # ==================================================================
    # BLOCK 6: Explicit upstream external-archive & external-tool scope (upstream_analysis_required)
    # ==================================================================
    b6_sub = {
        "full_archive_and_external_tool_steps": {
            "provenance_label": PROV_UPSTREAM,
            "steps_outside_compact_verifier": [
                "Full 111.6M-pair SRA streaming of SRR35786807 and SRR35786808",
                "70-run Logan S3 31-mer scans across PRJNA1344283, PRJNA1344282, PRJNA1176214, and PRJNA1281289",
                "Infernal/MAFFT covariance alignment and IQ-TREE 3.1.4 likelihood optimization",
                "305-MAG Figshare BLAST screens and 6.65M-pair low-X11 ENA FASTQ scans",
                "Local Tier 2 workflow executions across phylo.sequence.audit, sequence.alignment-uniform-phylogeny.v1, sequence.quartet-masking-bounds.v1, and sequence.certified-compare.v1",
            ],
        }
    }

    elapsed = round(time.perf_counter() - t_start, 3)
    return {
        "status": "ALL_CHECKS_PASSED",
        "conjecture": "161-x11-eukaryote-stem",
        "elapsed_seconds": elapsed,
        "provenance_vocabulary": [PROV_SEQ, PROV_SCORES, PROV_SUMMARY, PROV_UPSTREAM],
        "blocks": {
            "block1_package_integrity_and_hygiene": {"provenance_label": PROV_SUMMARY, "subchecks": b1_sub},
            "block2_sequence_rrna_switch_pe_and_quartets": {"provenance_label": PROV_SEQ, "subchecks": b2_sub},
            "block3_scores_shortlists_pooling_and_ledgers": {"provenance_label": PROV_SCORES, "subchecks": b3_sub},
            "block4_loco_null_reselection_shenzhen_and_conflicts": {"provenance_label": PROV_SCORES, "subchecks": b4_sub},
            "block5_stored_archive_metadata_and_tier2_summaries": {"provenance_label": PROV_SUMMARY, "subchecks": b5_sub},
            "block6_upstream_external_archive_scope": {"provenance_label": PROV_UPSTREAM, "subchecks": b6_sub},
        },
    }


def _refresh_manifest(root: Path) -> None:
    mp = root / "sha256_manifest.json"
    man = json.loads(mp.read_text(encoding="utf-8"))
    new_files: dict[str, dict[str, Any]] = {}
    for sub in ("baselines", "inputs", "results"):
        sub_dir = root / sub
        if not sub_dir.is_dir():
            continue
        for p in sorted(sub_dir.rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts:
                continue
            rel = p.relative_to(root).as_posix()
            raw = p.read_bytes()
            new_files[rel] = {"bytes": len(raw), "sha256": sha256_bytes(raw)}
    man["files"] = new_files
    man["file_count"] = len(new_files)
    man["total_bytes"] = sum(v["bytes"] for v in new_files.values())
    mp.write_bytes((json.dumps(man, indent=2) + "\n").encode("utf-8"))


def _replace_once(path: Path, old: str, new: str) -> None:
    txt = path.read_text(encoding="utf-8")
    check(old in txt, f"self-test target text not found in {path.name}: {old[:40]}")
    path.write_bytes(txt.replace(old, new, 1).encode("utf-8"))


def _mutate_tsv_cell(path: Path, key_col: str, key_val: str, target_col: str, new_val: str, extra_filter: tuple[str, str] | None = None) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    hdr = lines[0].split("\t")
    ki = hdr.index(key_col)
    ti = hdr.index(target_col)
    ek = hdr.index(extra_filter[0]) if extra_filter else -1
    changed = 0
    out = [lines[0]]
    for ln in lines[1:]:
        parts = ln.split("\t")
        if parts[ki] == key_val and (extra_filter is None or parts[ek] == extra_filter[1]):
            check(parts[ti] != new_val, f"no-op mutation on {path.name} {key_val} {target_col}")
            parts[ti] = new_val
            changed += 1
        out.append("\t".join(parts))
    check(changed == 1, f"expected 1 mutated row in {path.name} for {key_val}, got {changed}")
    path.write_bytes(("\n".join(out) + "\n").encode("utf-8"))


def run_self_test(san_dir: Path, tmp_base: str | None) -> None:
    def _mut_reintroduce_p0(d: Path) -> None:
        p = d / "results/pilot_junctions_reconciled.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        out = [lines[0] + "\t08_P0"] + [ln + "\t0.5" for ln in lines[1:]]
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))

    def _mut_clean_matrix(d: Path) -> None:
        p = d / "inputs/hk23_sz24_clean_selection_matrix.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        out = [lines[0]]
        hit = 0
        for ln in lines[1:]:
            if ln.startswith("target\tSRR35786807_2534730__Sec61_Asgard\t"):
                parts = ln.split("\t")
                parts[18] = "99999.0"
                out.append("\t".join(parts))
                hit += 1
            else:
                out.append(ln)
        check(hit == 1, "matrix tamper target not found")
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))

    def _mut_diag_336745_pool_sync(d: Path) -> None:
        p = d / "results/cat_vs_pool_336745_diagnosis.tsv"
        _mutate_tsv_cell(p, "contrast_id", "336745_via1212877_G4", "pool_D_shared_separate_fits", "13.8347")
        _mutate_tsv_cell(p, "contrast_id", "336745_via1212877_G4", "total_gap_CAT_minus_D_shared", "-13.5240")

    def _mut_matrix_23s_hk_cell(d: Path) -> None:
        p = d / "inputs/hk23_sz24_clean_selection_matrix.tsv"
        lines = p.read_text(encoding="utf-8").splitlines()
        hdr = lines[0].split("\t")
        ci = hdr.index("SRR35786796")
        out = [lines[0]]
        hit = 0
        for ln in lines[1:]:
            if ln.startswith("target\tX11_23S_297515_core788\t"):
                parts = ln.split("\t")
                parts[ci] = "999999.0"
                out.append("\t".join(parts))
                hit += 1
            else:
                out.append(ln)
        check(hit == 1, "23S matrix target not found")
        p.write_bytes(("\n".join(out) + "\n").encode("utf-8"))

    mutations: list[tuple[str, bool, Any]] = [
        # 4 manifest / hygiene mutations
        ("mut01_missing_manifest_file", False, lambda d: (d / "inputs/eukaryotes_17.txt").unlink()),
        ("mut02_extra_untracked_file", False, lambda d: (d / "results/rogue.tsv").write_bytes(b"a\tb\n1\t2\n")),
        ("mut03_sha256_tamper", False, lambda d: _replace_once(d / "inputs/eukaryotes_17.txt", "Euk_Homo", "Euk_Hom0")),
        ("mut04_crlf_line_ending", True, lambda d: (d / "inputs/eukaryotes_17.txt").write_bytes(
            (d / "inputs/eukaryotes_17.txt").read_bytes().replace(b"\n", b"\r\n"))),
        # Block 1 semantic hygiene
        ("mut05_b1_missing_proxy_tag", True, lambda d: _replace_once(d / "inputs/targets.tsv", "\tproxy\t", "\tauthentic\t")),
        ("mut06_b1_local_path_leak", True, lambda d: _replace_once(
            d / "results/tier2_workflow_summary.tsv", "model_abstained", "/home/user/local_leak.tsv")),
        # Block 2 sequence-level & topology mutations
        ("mut07_b2_08_378345_seq_tamper", True, lambda d: _replace_once(
            d / "inputs/candidate_rrnas.fa", "TGGAGTTTTGCAATTCCATGTGGAGTAGACTCTGTGGAAA", "TGGAGTTTTGCAATTCCATGAGGAGTAGACTCTGTGGAAA")),
        ("mut08_b2_linear_raw_walk_3127_count", True, lambda d: _mutate_tsv_cell(
            d / "results/candidate_junction_hypotheses.tsv", "hypothesis_id", "linear_raw_walk_3127", "sr_linear_placed", "29", ("run_scope", "combined_80"))),
        ("mut09_b2_circ80_match_corrupt", True, lambda d: _mutate_tsv_cell(
            d / "results/circ80_three_bioproject_contigs.tsv", "contig_id", "SRR31076167_445562", "circ80_exact_matches", "79")),
        ("mut10_b2_switch_chimera_read", True, lambda d: _replace_once(
            d / "inputs/switch_3002330_read_pairs.tsv", "SW_3002330_ARB_X11_intact", "SW_3002330_ARD_PondChimera")),
        ("mut11_b2_circle_wrap_broken", True, lambda d: _replace_once(
            d / "inputs/circle_audit_SRR35786807_read_pairs.tsv", "GTAGCTTCGTTTCCAC", "AAAAAAAAAAAAAAAA")),
        ("mut12_b2_pond_gotoh_dp_corrupt", True, lambda d: _mutate_tsv_cell(
            d / "results/pond_262796_comparison_reconciled.tsv", "comparator", "Euk_Acanthamoeba_castellanii_28S", "matches", "74",
            ("r_span_1b", "2925-3018"))),
        ("mut13_b2_pond_ungapped_117bp_corrupt", True, lambda d: _mutate_tsv_cell(
            d / "results/pond_262796_comparison_reconciled.tsv", "comparator", "Asgard_Hodarchaeales_HC1_23S", "matches", "89",
            ("alignment_criterion", "fixed_117bp_ungapped_slide_on_window_slice"))),
        ("mut14_b2_sec61_545417_r2_phred_all_q0", True, lambda d: _mutate_tsv_cell(
            d / "results/low_x11_paired_read_evidence.tsv", "read_id", "SRR35786817.545417", "r2_qual", "!" * 151)),
        ("mut15_b2_rpl5_1467063_both_pass88_full", True, lambda d: _mutate_tsv_cell(
            d / "results/low_x11_paired_read_evidence.tsv", "read_id", "SRR35786814.1467063", "both_pass88_full", "0")),
        ("mut16_b2_low_x11_seq_corrupt", True, lambda d: _replace_once(
            d / "results/low_x11_paired_read_evidence.tsv",
            "CCCTCGCCGAGCTGGGCATCGGCCCCATCGTGACCGCCGGG",
            "TTTTTTTTTTTTTTTTTTTTGGCCCCATCGTGACCGCCGGG")),
        ("mut17_b2_bin161_slice_corrupt", True, lambda d: _replace_once(
            d / "inputs/bin161_sec61_locus_slice.fa", "ACATGACTTGGCCTGCAACG", "TTTTTTTTTTTTTTTTTTTT")),
        ("mut18_b2_corrupt_backbone_edge", True, lambda d: _replace_once(
            d / "results/edges.tsv", "\tedge_0071\tstem\t", "\tedge_0071\tarchaeal\t")),
        ("mut19_b2_corrupt_quartet_compat", True, lambda d: _mutate_tsv_cell(
            d / "results/quartet_edge_compatibility.tsv", "test_id", "Q1_Heim_Homo", "compatible_archaeal", "0", ("backbone_id", "rRNA_53tax_hod_sister"))),
        # Block 3 placement, pooling & ledger mutations
        ("mut20_b3_j3_ard_08_mp_ub", True, lambda d: _mutate_tsv_cell(
            d / "results/pilot_junctions_reconciled.tsv", "label", "J3_SW3002330_ARD_PondChimera", "08_mp_ub_mm2", "9")),
        ("mut21_b3_unsupported_p0_column", True, _mut_reintroduce_p0),
        ("mut22_b3_switch_ledger_winner_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/switch_3002330_competition_ledger.tsv", "spot", "SRR35786807.11569038", "postcomp_winner", "ARD")),
        ("mut23_b3_j1a_j1b_overlap_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/j1a_j1b_overlap_audit.tsv", "metric_slice", "all_bridging_mm2", "a_only", "1", ("count_a", "4206"))),
        ("mut24_b3_r5_cat_dc_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/fits.tsv", "fit_id", "CAT_16S_297515_a402641__hod__R5", "D_C", "-45.7791")),
        ("mut25_b3_336745_fit_da_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/fits.tsv", "fit_id", "CAT_16S_336745_via2027792__hod__G4", "D_A", "-2.4566")),
        ("mut26_b3_flip_ry_r5_reversal", True, lambda d: _replace_once(
            d / "results/scores.tsv",
            "RY_CAT_16S_297515_a402641__hod__R5\trRNA_53tax_hod_sister\tproxy\tedge_0100\t-",
            "RY_CAT_16S_297515_a402641__hod__R5\trRNA_53tax_hod_sister\tproxy\tedge_0100\t-9")),
        ("mut27_b3_r5_shortlist_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/r5_shortlist_scores.tsv", "edge_id", "edge_0071", "lnL", "-999999.0", ("fit_id", "LSU_297515_a402641__heim__R5"))),
        ("mut28_b3_prot_r4_margin_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/protein_placements.tsv", "fit_id", "PROT_RPL4_SRR35786808_1369123", "R4_D_A", "1.7731")),
        ("mut29_b3_pooling_via1212877_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/loci.tsv", "pool_id", "POOL_16S_vs_336745_via1212877__hod__G4", "arch_D_shared", "13.8347")),
        # Block 4 ecological / matrix / LOCO / common-support mutations
        ("mut30_b4_clean_matrix_tamper", True, _mut_clean_matrix),
        ("mut31_b4_loco_sec61_b2_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/hk23_loco_adjusted_sensitivity.tsv", "target", "y_Sec61_2534730_rp", "adj_rho_or_diff", "0.210296",
            ("note", "LOCO drop B2 (core) [SIGN FLIP]"))),
        ("mut32_b4_common_support_summary_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/hk_dna_rna_common_support_summary.tsv", "marker_class", "bacterial_ctrl_75", "biosample_value", "0.461300",
            ("fastq_library_value", "0.510836"))),
        # Block 5 stored archive / Tier 2 reconciliation mutation
        ("mut33_b5_tier2_masking_noop_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/tier2_masking_inputs_reconciliation.tsv", "run_id", "QMB_FIT_297515_chim_Q1_MASK_post3002330", "no_op_mask_flag", "0")),
        # Additional ledger, diagnosis & matrix cross-table consistency mutations
        ("mut34_b3_j3_ard_08_sr_precomp_tamper", True, lambda d: _mutate_tsv_cell(
            d / "results/pilot_junctions_reconciled.tsv", "label", "J3_SW3002330_ARD_PondChimera", "08_sr_precomp_mm2", "99")),
        ("mut35_b3_diag_336745_pool_dsh_tamper", True, _mut_diag_336745_pool_sync),
        ("mut36_b4_matrix_23s_hk_cell_tamper", True, _mut_matrix_23s_hk_cell),
        ("mut37_b3_diag_via1212877_prop_sign", True, lambda d: _mutate_tsv_cell(
            d / "results/cat_vs_pool_336745_diagnosis.tsv", "contrast_id", "336745_via1212877_G4", "iqtree_p_prop_BL_sep_model_D", "-0.2183")),
        ("mut38_b3_diag_ry_r5_prop_sign", True, lambda d: _mutate_tsv_cell(
            d / "results/cat_vs_pool_336745_diagnosis.tsv", "contrast_id", "297515_a402641_RY_R5", "iqtree_p_prop_BL_sep_model_D", "-8.3388")),
        ("mut39_b3_diag_via1212877_comp_ratio", True, lambda d: _mutate_tsv_cell(
            d / "results/cat_vs_pool_336745_diagnosis.tsv", "contrast_id", "336745_via1212877_G4", "x11_bl_comp_SSU_to_LSU_ratio", "0.454")),
    ]

    if tmp_base:
        Path(tmp_base).mkdir(parents=True, exist_ok=True)
    caught = 0
    results_log: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="cc161_selftest_", dir=tmp_base) as td:
        for name, refresh, fn in mutations:
            work = Path(td) / name
            shutil.copytree(san_dir, work)
            fn(work)
            if refresh:
                _refresh_manifest(work)
            proc = subprocess.run(
                [sys.executable, "-B", "-I", "-O", str(work / "verify_conjecture_161.py")],
                capture_output=True,
                text=True,
                timeout=60,
            )
            rejected = proc.returncode != 0
            if rejected:
                caught += 1
            results_log.append({
                "mutation": name,
                "refreshed_manifest": refresh,
                "caught": rejected,
                "stderr_head": (proc.stderr or proc.stdout).strip().splitlines()[0][:140] if (proc.stderr or proc.stdout).strip() else "",
            })
            shutil.rmtree(work, ignore_errors=True)
    summary = {
        "self_test_status": "ALL_MUTATIONS_CAUGHT" if caught == len(mutations) else "SELF_TEST_FAILED",
        "caught": caught,
        "total": len(mutations),
        "refreshed_manifest_semantic_mutations": sum(1 for _, r, _ in mutations if r),
        "details": results_log,
    }
    print(json.dumps(summary, indent=2))
    check(caught == len(mutations), f"only caught {caught}/{len(mutations)} mutations")


def main() -> None:
    parser = argparse.ArgumentParser(description="Standalone verifier for Claude Conjecture #161 (X11).")
    parser.add_argument("--self-test", action="store_true", help="Run 39 negative mutation self-tests after full verification.")
    parser.add_argument("--tmp-dir", default=None, help="Temporary directory for --self-test copies.")
    args = parser.parse_args()
    san_dir = Path(__file__).resolve().parent
    report = verify_all(san_dir)
    print(json.dumps(report, indent=2))
    if args.self_test:
        run_self_test(san_dir, args.tmp_dir)


if __name__ == "__main__":
    main()
