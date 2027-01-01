"""Enumerate exact FR placements of selected observed read pairs on small linear or circular targets."""
import argparse, csv, sys
from scores import read_rows
from switch import read_fasta, revcomp


def hits(seq, pattern, circ):
    text = seq + seq[:len(pattern)-1] if circ else seq
    pos = text.find(pattern)
    while pos >= 0 and pos<len(seq):
        yield pos
        pos = text.find(pattern, pos+1)


def placements(seq, r1, r2, low, high, circ=False):
    # Coordinates refer to the supplied forward reference. Span includes the two outer bases.
    # On a reverse-strand fragment, R2 is the forward read at the left of this interval.
    n = len(seq)
    if not (max(len(r1),len(r2)) <= low <= high <= n):
        raise ValueError("need max(mate lengths) <= low <= high <= every target length")
    if not r1 or not r2 or set(r1+r2)-set('ACGT'):
        raise ValueError("expected ACGT reads")
    for strand, left, right in [('+',r1,revcomp(r2)),('-',r2,revcomp(r1))]:
        rights = list(hits(seq,right,circ))
        for i in hits(seq,left,circ):
            for j in rights:
                span = j + len(right) - i
                if circ and span < low:
                    span += n
                if low <= span <= high:
                    yield strand,i+1,j+1,span,int(i+span>n),int(i+len(left)>n or j+len(right)>n)


def replay(path, panel, low, high, circular, stream):
    refs = read_fasta(panel)
    if not set(circular)<=set(refs):
        raise ValueError('unknown circular reference')
    rows = read_rows(path,['run','spot','r1','r2'])
    if len({(r['run'],r['spot']) for r in rows})!=len(rows):
        raise ValueError('duplicate run and spot')
    w = csv.writer(stream,delimiter='\t',lineterminator='\n')
    w.writerow("run spot reference strand left_start right_start span fragment_wrap read_wrap".split())
    for r in rows:
        found = False
        for name,seq in refs.items():
            for p in placements(seq,r['r1'],r['r2'],low,high,name in circular):
                w.writerow([r['run'],r['spot'],name,*p])
                found=True
        if not found:
            w.writerow([r['run'],r['spot'],'NO_EXACT_PAIR']+['.']*6)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reads')
    p.add_argument('panel')
    p.add_argument('low',type=int)
    p.add_argument('high',type=int)
    p.add_argument('--circle',action='append',default=[])
    a=p.parse_args()
    try:
        replay(a.reads,a.panel,a.low,a.high,a.circle,sys.stdout)
    except (ValueError,OSError) as ex:
        p.error(str(ex))
