"""Decompose a shared-edge advantage into within-locus margins and disagreement cost."""
import argparse
from collections import defaultdict
from decimal import localcontext, InvalidOperation
import json
from scores import read_rows, number, digest


def audit(edges, path):
    classes = read_rows(edges, ['edge_id','class'])
    cls = {r['edge_id']:r['class'] for r in classes}
    if len(cls)!=len(classes) or list(cls.values()).count('stem')!=1 or set(cls.values())!={'stem','archaeal','crown'}:
        raise ValueError('expected unique edges, one stem and both rival classes')
    s = next(e for e in cls if cls[e]=='stem')
    table = defaultdict(dict)
    rows = read_rows(path,['fit_id','locus','edge_id','lnL'])
    if len({r['fit_id'] for r in rows}) != 1:
        raise ValueError('mixed fit_id')
    for r in rows:
        d = table[r['locus']]
        if r['edge_id'] in d:
            raise ValueError('duplicate locus and edge')
        d[r['edge_id']] = number(r['lnL'])
    if len(table)<2 or any(set(d)!=set(cls) for d in table.values()):
        raise ValueError('need at least two loci, with all edges for each')
    out = {'fit_id':rows[0]['fit_id'],'sha256':[digest(edges),digest(path)],
           'scope':'Additive scores with independently fitted locus parameters. Extra edge choices are unpenalized. This is a diagnostic, not a topology test.'}
    with localcontext() as ctx:
        ctx.prec = 80
        for g in ['archaeal','crown','either']:
            rivals = sorted(e for e in cls if cls[e]==g or (g=='either' and e!=s))
            top = {k:max(d[e] for e in rivals) for k,d in table.items()}
            common = {e:sum(d[e] for d in table.values()) for e in rivals}
            best = max(common.values())
            stem = sum(d[s] for d in table.values())
            out[g] = {'shared_margin':str(stem-best),
                      'separate_margin':str(stem-sum(top.values())),
                      'disagreement_cost':str(sum(top.values())-best),
                      'best_shared':[e for e in rivals if common[e]==best],
                      'per_locus':{k:{'margin':str(d[s]-top[k]),
                                    'best':[e for e in rivals if d[e]==top[k]]} for k,d in table.items()}}
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('edges')
    p.add_argument('loci')
    a = p.parse_args()
    try:
        print(json.dumps(audit(a.edges,a.loci),indent=2))
    except (ValueError,OSError,InvalidOperation) as e:
        p.error(str(e))
