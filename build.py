"""Rebuild the public, aggregated snapshot. Raw files stay outside public/."""
import models
import csv
import gzip
import json
import statistics
import sys
from pathlib import Path
from urllib.request import urlretrieve

CACHE = Path(sys.argv[1] if __name__ == '__main__' and len(sys.argv)>1 else '.cache')
ROOT = Path(__file__).parent / 'public'
PAIRS = {'P31645': (0, '5I71', '5I6X'), 'P04179': (24, '1N0J', '1MSD')}
CATALOG=json.loads(ROOT.with_name("proteins.json").read_text())
AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
              'ARNDCQEGHILKMFPSTWYV'))

def source(name, url):
    CACHE.mkdir(exist_ok=True)
    path = CACHE/name
    if not path.exists():
        tmp = CACHE/(name+'.part')
        urlretrieve(url, tmp)
        tmp.replace(path)
    return path

def structure(code, offset, uid):
    path = source(code+'.pdb', f'https://files.rcsb.org/download/{code}.pdb')
    points = {}
    verified = False
    for line in path.read_text().splitlines():
        if line.startswith('DBREF ') and line.split()[2]=='A':
            fields = line.split()
            verified = fields[6]==uid and int(fields[8])-int(fields[3])==offset
            start,end = map(int,fields[3:5])
        if line.startswith('ATOM  ') and line[21]=='A' and line[12:16].strip()=='CA' and line[16] in ' A':
            if not verified:
                raise ValueError(code)
            n = int(line[22:26])
            if start<=n<=end:
                points[n+offset] = [AA[line[17:20]], *map(float,line[30:54].split())]
    if len(points)<100:
        raise ValueError('Incomplete structure')
    return points

def cohorts(rows):
    subjects = {}
    for i,(sid,visit,arm,response) in enumerate(zip(*(rows[k] for k in ('subject_id','visit','treatment','response')),strict=True)):
        info = subjects.setdefault(sid,dict(arm=arm,response=response))
        if info['arm']!=arm or info['response']!=response or visit in info:
            raise ValueError('Inconsistent pair')
        info[visit]=i
    groups = {}
    for s in subjects.values():
        groups.setdefault(s['arm']+s['response'],[]).append((s['T0'],s['T8']))
    return groups

def expression(genes):
    base='https://ftp.ncbi.nlm.nih.gov/geo/'
    annotation=source('annot.gz',base+'platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz')
    probes={}
    with gzip.open(annotation,'rt') as f:
        for line in f:
            cols=line.split('\t')
            gene=cols[2] if len(cols)>2 else ''
            if gene=='ATP5A1':
                gene='ATP5F1A'
            if gene in genes:
                probes[cols[0]]=gene
    matrix=source('full.gz',base+'series/GSE146nnn/GSE146446/matrix/GSE146446_series_matrix.txt.gz')
    meta={}
    with gzip.open(matrix,'rt') as f:
        for row in csv.reader(f,delimiter='\t'):
            if not row: continue
            if row[0]=='!Sample_characteristics_ch1':
                meta[row[1].split(': ')[0]]=[x.split(': ',1)[1] for x in row[1:]]
            if row[0]=='ID_REF':
                groups=cohorts(meta)
                if len(row)!=407 or sum(map(len,groups.values()))!=203:
                    raise ValueError('Unexpected series')
            if row[0] in probes:
                values=list(map(float,row[1:]))
                stats={}
                for group,pairs in groups.items():
                    delta=[values[b]-values[a] for a,b in pairs]
                    stats[group]=[len(delta),round(statistics.mean(delta),5),round(statistics.stdev(delta),5)]
                genes[probes[row[0]]]['probes'][row[0]]=stats
    if not all(g['probes'] for g in genes.values()):
        raise ValueError('Missing probe')

def build():
    from cohorts import anxiety,venlafaxine
    genes={}
    CACHE.mkdir(exist_ok=True)
    for section,entries in CATALOG.items():
        for gene,uid in entries.items():
            path=CACHE/(uid+'.model')
            if not path.exists():
                path.write_text(json.dumps(models.fetch(uid)))
            m=json.loads(path.read_text())
            if m['gene']!=gene or m['species']!='Homo sapiens' or m['id']!=uid or len(m['seq'])!=len(m['points']):
                raise ValueError(gene)
            structures={}
            if uid in PAIRS:
                offset,*codes=PAIRS[uid]
                structures={code:structure(code,offset,uid) for code in codes}
            score=round(statistics.mean(r[3] for r in m['points']),2)
            genes[gene]=dict(uid=uid,seq=m['seq'],points=m['points'],score=score,name=m['name'],
                             module=section,version=m['version'],pdb=structures,probes={})
    expression(genes)
    import comparison
    comparison.write(source,ROOT)
    sets=dict(ven=venlafaxine(source),dass=anxiety(source))
    for key,value in [('cohorts',sets),('data',genes)]:
        (ROOT/(key+'.json')).write_text(json.dumps(value,allow_nan=False,separators=(',',':')))

if __name__=='__main__':
    build()
