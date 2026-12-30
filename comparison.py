"""Independent, within-cohort rank contrasts. No pooling across trials."""
import json
import math
from itertools import combinations
from statistics import median
from cohorts import monocytes

def contrast(a,b):
    if not a or not b or not all(math.isfinite(v) for v in a+b):
        raise ValueError('Invalid or empty group')
    # Twice the centered rank. Ties receive their common midrank.
    sample=a+b
    ranks=[sum((x>y)-(x<y) for y in sample) for x in sample]
    obs=sum(ranks[:len(a)])
    size=min(len(a),len(b))
    tail=sum(abs(sum(r))>=abs(obs) for r in combinations(ranks,size))
    # Leave out one participant from either group. This is a sensitivity
    # range, not a confidence interval.
    def delta(x,y):
        return sum((u>v)-(u<v) for u in x for v in y)/(len(x)*len(y))
    loo=[delta(a[:i]+a[i+1:],b) for i in range(len(a)) if len(a)>1]
    loo.extend(delta(a,b[:j]+b[j+1:]) for j in range(len(b)) if len(b)>1)
    return dict(loo=[min(loo),max(loo)] if loo else None,n=[len(a),len(b)],medians=[median(a),median(b)],
                delta=obs/(len(a)*len(b)),p=tail/math.comb(len(sample),size))

def adjust(rows):
    ordered=sorted(rows,key=lambda r:r['p'])
    ceiling=1
    for i in range(len(rows),0,-1):
        row=ordered[i-1]
        ceiling=min(ceiling,row['p']*len(rows)/i)
        row['q']=ceiling

def analyze(source):
    studies={k:monocytes(source,k) for k in ('ven','ser')}
    if studies['ven'].keys()!=studies['ser'].keys():
        raise ValueError('Incompatible panels')
    panel={gene:{k:contrast(d[gene]['yes'],d[gene]['no']) for k,d in studies.items()}
           for gene in studies['ven']}
    adjust([r for g in panel.values() for r in g.values()])
    return panel

def write(source,root):
    (root/'comparison.json').write_text(json.dumps(analyze(source),indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    import sys
    import build
    from pathlib import Path
    if len(sys.argv)>1:
        build.CACHE=Path(sys.argv[1])
    from build import source,ROOT
    write(source,ROOT)
