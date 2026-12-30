"""Public aggregates. No respondent-level exports."""
import csv
import gzip
import io
import statistics
from collections import Counter
from zipfile import ZipFile
import xml.etree.ElementTree as ET

def sheets(path):
    with ZipFile(path) as z:
        strings=[''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        for name in sorted(z.namelist()):
            if not name.startswith('xl/worksheets/sheet') or not name.endswith('.xml'):
                continue
            rows=[]
            for row in ET.fromstring(z.read(name)).findall('.//{*}row'):
                cells={}
                for c in row.findall('{*}c'):
                    val=c.findtext('{*}v')
                    if val is not None:
                        cells[c.get('r').rstrip('0123456789')]=strings[int(val)] if c.get('t')=='s' else val
                rows.append(cells)
            yield rows

def venlafaxine(source):
    url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132312/'
    meta=source('ven.gz',url+'matrix/GSE132312_series_matrix.txt.gz')
    book=source('ven.xlsx',url+'suppl/GSE132312_GA_RT-PCR_Venlafaxin_study.xlsx')
    with gzip.open(meta,'rt') as f:
        info={r[0]:r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0] in ('!Sample_title','!Sample_characteristics_ch1')}
    labels={'group: Healthy Controls':'control','group: Non-Responder to Venlafaxine Treatment':'no',
            'group: Responders to Venlafaxine Treatment':'yes'}
    groups={t.rsplit('[',1)[-1].rstrip(']'):labels[v] for t,v in zip(info['!Sample_title'],info['!Sample_characteristics_ch1'],strict=True)}
    sheet=next(s for s in sheets(book) if s[0]['A'].startswith('# Matrix normalized'))
    headers=next(r for r in sheet if r.get('A')=='ID_REF')
    cols={c:groups[label] for c,label in headers.items() if label in groups}
    if Counter(cols.values())!={'control':22,'no':9,'yes':5} or len(set(headers[c] for c in cols))!=36:
        raise ValueError('Unexpected sample labels')
    results={}
    for row in sheet:
        if not row.get('A','').endswith('_2TO(-dCT)'): continue
        values={}
        for group in ('yes','no','control'):
            a=[float(row[c]) for c in cols if cols[c]==group and row.get(c) not in (None,'null','')]
            values[group]=[len(a),round(statistics.median(a),7)] if a else [0,None]
        results[row['C']]=values
    if len(results)!=20: raise ValueError('Unexpected panel')
    return results

def anxiety(source):
    archive=source('dass.zip','https://openpsychometrics.org/_rawdata/DASS_data_21.02.19.zip')
    dep=[3,5,10,13,16,17,21,24,26,31,34,37,38,42]
    anx=[2,4,7,9,15,19,20,23,25,28,30,36,40,41]
    bins=[[0]*5 for _ in range(5)]
    total=0
    with ZipFile(archive) as z, z.open('DASS_data_21.02.19/data.csv') as f:
        rows=csv.reader(io.TextIOWrapper(f,encoding='latin1'),delimiter='\t')
        header=next(rows)
        indexes=[header.index(f'Q{i}A') for i in dep+anx]
        for row in rows:
            total+=1
            if len(row)!=len(header) or any(row[i] not in ('1','2','3','4') for i in indexes): continue
            scores=[int(row[i])-1 for i in indexes]
            bins[sum(scores[:14])//10][sum(scores[14:])//10]+=1
    return dict(total=total,bins=bins)
