"""Check decimal arithmetic of an insertion scan. No likelihood optimizer is embedded."""
import argparse, csv, hashlib, json
from decimal import Decimal, InvalidOperation, localcontext
from pathlib import Path


def number(value):
    x = Decimal(value)
    if not x.is_finite() or x > 0 or abs(x) >= 10**15 or x.as_tuple().exponent < -32:
        raise ValueError("expected a finite nonpositive log likelihood with at most 32 decimal places")
    return x


def read_rows(path, columns):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        t = csv.DictReader(f, delimiter="\t")
        if not t.fieldnames or len(t.fieldnames) != len(set(t.fieldnames)) or not set(columns) <= set(t.fieldnames):
            raise ValueError(f"{path}: fields required {columns}")
        rows = list(t)
    if not rows or any(None in r or any(not r[k] or r[k].strip() != r[k] for k in columns) for r in rows):
        raise ValueError(f"{path}: empty, missing or malformed rows")
    return rows


def unique(rows):
    d = {r['edge_id']:r for r in rows}
    if len(d) != len(rows):
        raise ValueError("duplicate edge")
    return d


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def analyze(edge_file, score_file, sites=None):
    with localcontext() as ctx:
        ctx.prec = 80
        return compute(edge_file, score_file, sites)


def compute(edge_file, score_file, sites):
    edges = unique(read_rows(edge_file, ['edge_id','class']))
    scores = unique(read_rows(score_file, ['edge_id','fit_id','lnL']))
    if set(edges) != set(scores):
        raise ValueError("missing or unexpected edges")
    if len({r['fit_id'] for r in scores.values()}) != 1:
        raise ValueError("mixed fit_id, separate the analysis cells")
    groups = {g:sorted(e for e,r in edges.items() if r['class'] == g)
              for g in ('stem','archaeal','crown')}
    if not all(groups.values()) or len(groups['stem']) != 1 or sum(map(len,groups.values())) != len(edges):
        raise ValueError("require one stem and nonempty archaeal and crown classes")
    ln = {e:number(r['lnL']) for e,r in scores.items()}
    s = groups['stem'][0]
    result = {'fit_id':scores[s]['fit_id'], 'edges':len(edges), 'stem':s, 'stem_lnL':str(ln[s]),
              'edges_sha256':digest(edge_file), 'scores_sha256':digest(score_file),
              'scope':'Exact table arithmetic. Verify topology, inputs and optimization separately.'}
    for g in ('archaeal','crown'):
        top = max(ln[e] for e in groups[g])
        result[g] = {'best':[e for e in groups[g] if ln[e] == top], 'lnL':str(top),
                     'stem_minus_best':str(ln[s]-top)}
    if sites is None:
        return result
    rs = read_rows(sites, ['fit_id','competitor','site','block','stem','other'])
    e = rs[0]['competitor']
    if e == s or e not in edges or any(r['fit_id'] != scores[s]['fit_id'] or r['competitor'] != e for r in rs):
        raise ValueError("mixed or invalid comparison")
    if sorted(int(r['site']) for r in rs) != list(range(1,len(rs)+1)):
        raise ValueError("use each 1-based fitted site exactly once")
    blocks, totals = {}, [Decimal(0),Decimal(0)]
    for r in rs:
        a,b = number(r['stem']),number(r['other'])
        totals[0] += a
        totals[1] += b
        k = r['block']
        blocks[k] = blocks.get(k,Decimal(0)) + a - b
    if totals != [ln[s],ln[e]]:
        raise ValueError("totals differ. For screening use sums of site decimals for ALL edges and audit rounding separately")
    delta = ln[s] - ln[e]
    left = delta
    removed = set()
    # For any k, no other k disjoint blocks can remove more positive support.
    for k in sorted(blocks, key=lambda t:(-blocks[t],t)):
        if left <= 0:
            break
        removed.add(k)
        left -= blocks[k]
    result['fixed_pair'] = {'sites_sha256':digest(sites),'other':e,'lead':str(delta),
         'block_contributions':{k:str(v) for k,v in sorted(blocks.items())},
         'fewest_blocks_to_nonpositive':len(removed),'removed':sorted(removed),
         'remaining_lead':str(left),'retained_sites':sum(r['block'] not in removed for r in rs),
         'scope':'Screen only. Empty retained data give no evidence. Refit all edges after every selected mask.'}
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('edges')
    p.add_argument('scores')
    p.add_argument('--sites')
    a = p.parse_args()
    try:
        print(json.dumps(analyze(a.edges, a.scores, a.sites), indent=2))
    except (ValueError, OSError, InvalidOperation) as ex:
        p.error(str(ex))
