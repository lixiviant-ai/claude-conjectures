"""Tie-aware Spearman and exact within-habitat whole-core permutations, one Hong Kong panel."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
import json
from math import factorial, sqrt, prod
from scores import read_rows, digest


def ranks2(xs):
    order = sorted(range(len(xs)), key=xs.__getitem__)
    out = [None]*len(xs)
    i = 0
    while i < len(xs):
        j = i + 1
        while j < len(xs) and xs[order[j]] == xs[order[i]]:
            j += 1
        for k in range(i,j):
            out[order[k]] = i + j + 1 - (len(xs)+1)
        i = j
    return out


def rho(x, y):
    a,b = ranks2(x),ranks2(y)
    den2 = sum(i*i for i in a) * sum(i*i for i in b)
    return sum(i*j for i,j in zip(a,b))/sqrt(den2) if den2 else None


def analyze(path):
    rows = read_rows(path, ['run','habitat','core','depth','x','y'])
    if len(set(r['run'] for r in rows)) != len(rows):
        raise ValueError("duplicate run")
    seen = {}
    x, y = [], []
    for i,r in enumerate(rows):
        c = (r['habitat'], r['core'])
        m = seen.setdefault(c,{})
        if r['depth'] in m:
            raise ValueError("duplicate depth per core. Aggregate technical replicates first")
        m[r['depth']] = i
        x.append(F(r['x']))
        y.append(F(r['y']))
    if any(z<0 for z in x+y):
        raise ValueError('negative abundance')
    groups = defaultdict(list)
    deletes = []
    for c,m in sorted(seen.items()):
        groups[c[0],tuple(sorted(m))].append(c)
        keep = [i for i in range(len(x)) if i not in m.values()]
        deletes.append({'habitat':c[0], 'core':c[1], 'remaining':len(keep),
                        'rho':rho([x[i] for i in keep],[y[i] for i in keep])})
    n = prod(factorial(len(g)) for g in groups.values())
    if n>1000000:
        raise ValueError("more than a million permutations. Use only for the small core design")
    a,b = ranks2(x),ranks2(y)
    obs = sum(u*v for u,v in zip(a,b))
    count = 0
    for order in product(*(permutations(g) for g in groups.values())):
        score = sum(a[i]*b[seen[d][dep]] for g,order_g in zip(groups.values(),order)
                    for c,d in zip(g,order_g) for dep,i in seen[c].items())
        count += score >= obs
    stat = rho(x,y)
    return {'sha256':digest(path),'samples':len(rows),'cores':len(seen),'rho':stat,
            'leave_one_core_out':deletes,'permutations_including_identity':n,
            'greater_or_equal':count if stat is not None else None,
            'right_tail_fraction':str(F(count,n)) if n>1 and stat is not None else None,
            'null':'Permute entire y profiles among exchangeable cores of identical habitat and depth coverage. Preserves depth. No candidate-selection correction.'}


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('counts')
    try:
        print(json.dumps(analyze(p.parse_args().counts),indent=2))
    except (OSError,ValueError,ZeroDivisionError) as ex:
        p.error(str(ex))
