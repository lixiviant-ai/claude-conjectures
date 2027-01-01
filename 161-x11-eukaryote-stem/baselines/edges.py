"""Enumerate query insertions and check a two-quartet stem signature."""
from __future__ import annotations

import argparse
import csv
import math
import re
from collections import Counter
from functools import cache
from pathlib import Path

LABEL = re.compile(r"[A-Za-z0-9_.-]+")
NUMBER = re.compile(r"[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?", re.ASCII)


def parse_newick(text):
    """Return an unrooted adjacency map and node -> leaf label map."""
    tokens = iter(re.findall(r"[^\s(),:;]+|[(),:;]", text))
    token = next(tokens, "")
    graph, names = {}, {}

    def take(expected=None):
        nonlocal token
        if expected is not None and token != expected:
            raise ValueError(f"expected {expected!r}, found {token!r}")
        old, token = token, next(tokens, "")
        return old

    def subtree():
        node = len(graph)
        graph[node] = set()
        if token == "(":
            take()
            while True:
                child = subtree()
                graph[node].add(child)
                graph[child].add(node)
                if token != ",":
                    break
                take()
            take(")")
            if LABEL.fullmatch(token):  # optional internal label / support
                take()
            if len(graph[node]) not in ((2, 3) if node == 0 else (2,)):
                raise ValueError("expected binary tree, with a two- or three-child root")
        else:
            name = take()
            if not LABEL.fullmatch(name) or name in names.values():
                raise ValueError(f"bad or duplicate leaf label {name!r}")
            names[node] = name
        if token == ":":
            take()
            value = take()
            if not NUMBER.fullmatch(value) or not math.isfinite(float(value)):
                raise ValueError(f"invalid nonnegative branch length {value!r}")
        return node

    root = subtree()
    take(";")
    if token or len(names) < 4:
        raise ValueError("supply exactly one Newick tree with at least four tips")
    if len(graph[root]) == 2:
        a, b = graph.pop(root)
        graph[a].remove(root)
        graph[b].remove(root)
        graph[a].add(b)
        graph[b].add(a)
    return graph, names


def distances(graph, start):
    dist, todo = {start: 0}, [start]
    for node in todo:
        for neighbor in graph[node]:
            if neighbor not in dist:
                dist[neighbor] = dist[node] + 1
                todo.append(neighbor)
    return dist


def enumerate_edges(backbone, euk, query="X", anchors=None):
    graph, names = parse_newick(backbone)
    tips = set(names.values())
    if not LABEL.fullmatch(query) or query in tips:
        raise ValueError("use a fresh, simple query label")
    eu = frozenset(euk)
    if len(eu) != len(euk) or not eu < tips or min(len(eu), len(tips - eu)) < 2:
        raise ValueError("need distinct known eukaryotes and at least two leaves per side")

    @cache
    def side(node, parent):
        if node in names:
            return frozenset([names[node]])
        return frozenset().union(*(side(v, node) for v in graph[node] - {parent}))

    @cache
    def render(node, parent):
        if node in names:
            return names[node]
        return "(" + ",".join(sorted(render(v, node) for v in graph[node] - {parent})) + ")"

    directed = [(u, v) for u in graph for v in graph[u]]
    stem = [(u, v) for u, v in directed if side(u, v) == eu]
    if len(stem) != 1:
        raise ValueError("the eukaryotes must form one unrooted split")
    e, a = stem[0]
    arms = [sorted((side(w, u) for w in graph[u] - {v}), key=min)
            for u, v in ((e, a), (a, e))]
    if anchors is None:
        anchors = [min(s) for pair in arms for s in pair]
    if len(anchors) != 4 or any(
            sum(name in arm for name in anchors[2*i:2*i+2]) != 1
            for i, pair in enumerate(arms) for arm in pair):
        raise ValueError("select one anchor from each of the two arms on each side")
    e1, e2, h, o = anchors
    index = {name: node for node, name in names.items()}
    ds = {name: distances(graph, index[name]) for name in anchors}

    # Return one row per canonical bipartition independent of input rooting and order.
    def key(u, v):
        return tuple(sorted(side(u, v)))

    ordered = sorted((key(u, v), key(v, u), u, v) for u, v in directed
                     if min(tips) in side(u, v))
    rows, trees = [], []
    for line, (left, right, u, v) in enumerate(ordered, 1):
        left_set, right_set = side(u, v), side(v, u)
        kind = ("stem" if eu in (left_set, right_set) else
                "crown" if left_set < eu or right_set < eu else "archaeal")

        # Unit path lengths on the tree after inserting X. A path between
        # two anchors gets one extra edge iff it crossed the insertion edge.
        def d(i, j):
            if i == query:
                i, j = j, i
            if j == query:
                return 2 + min(ds[i][u], ds[i][v])
            return ds[i][index[j]] + ((i in left_set) != (j in left_set))

        def quartet(p, q, r, s):
            choices = sorted((d(p, j) + d(k, l), f"{p},{j}|{k},{l}")
                             for j, k, l in ((q, r, s), (r, q, s), (s, q, r)))
            if not choices[0][0] < choices[1][0] == choices[2][0]:
                raise RuntimeError("inconsistent quartet distances")
            return choices[0][1]

        q1 = quartet(query, e1, h, o)
        q2 = quartet(e1, e2, query, h)
        if ((q1 == f"{query},{e1}|{h},{o}") != (kind != "archaeal") or
                (q2 == f"{e1},{e2}|{query},{h}") != (kind != "crown")):
            raise RuntimeError("quartet test disagrees with split classification")
        rows.append((line, f"edge_{line:04d}", kind, ",".join(left), ",".join(right), q1, q2))
        trees.append(f"({render(u,v)},{render(v,u)},{query});")
    counts = Counter(row[2] for row in rows)
    if counts != {"stem": 1, "crown": 2*len(eu)-2, "archaeal": 2*len(tips-eu)-2}:
        raise RuntimeError("unexpected edge-class counts")
    return [query, *anchors], rows, trees


def write_tsv(path, header, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backbone", type=Path)
    parser.add_argument("euk", type=Path, help="one eukaryote label per line")
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--query", default="X")
    parser.add_argument("--anchors", nargs=4, metavar=("E1", "E2", "H", "O"))
    args = parser.parse_args()
    try:
        euk = [s.strip() for s in args.euk.read_text(encoding="utf-8").splitlines() if s.strip()]
        labels, rows, trees = enumerate_edges(args.backbone.read_text(encoding="utf-8"),
                                             euk, args.query, args.anchors)
        out = args.out_dir
        out.mkdir(parents=True, exist_ok=False)
        write_tsv(out / "anchors.tsv", "X E1 E2 H O", [labels])
        write_tsv(out / "edges.tsv", "line edge_id class side_a side_b q1 q2", rows)
        with (out / "placements.nwk").open("x", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(trees) + "\n")
        print(f"{len(rows)} placements, stem on line {next(r[0] for r in rows if r[2] == 'stem')}")
    except (OSError, ValueError, RecursionError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
