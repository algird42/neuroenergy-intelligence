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

def monocytes(source,key):
    series,drug,expected={
        'ven':('GSE132312','Venlafaxin',{'control':22,'no':9,'yes':5}),
        'ser':('GSE132314','Sertraline',{'control':42,'no':6,'yes':13,'combo':16})
    }[key]
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/{series}/'
    meta=source(key+'.gz',url+f'matrix/{series}_series_matrix.txt.gz')
    book=source(key+'.xlsx',url+f'suppl/{series}_GA_RT-PCR_{drug}_study.xlsx')
    with gzip.open(meta,'rt') as f:
        info={r[0]:r[1:] for r in csv.reader(f,delimiter='\t') if r and r[0] in ('!Sample_title','!Sample_characteristics_ch1')}
    labels={'group: Healthy Controls':'control','group: Non-Responder to Venlafaxine Treatment':'no',
            'group: Responders to Venlafaxine Treatment':'yes',
            'group: Responders to Sertralin Treatment':'yes',
            'group: Non-Responder to Sertralin Treatment':'no',
            'group: Responders to Sertralin+Celecoxib Treatment':'combo'}
    groups={t.rsplit('[',1)[-1].rstrip(']'):labels[v] for t,v in zip(info['!Sample_title'],info['!Sample_characteristics_ch1'],strict=True)}
    sheet=next(s for s in sheets(book) if s[0]['A'].startswith('# Matrix normalized'))
    headers=next(r for r in sheet if r.get('A')=='ID_REF')
    cols={c:groups[label] for c,label in headers.items() if label in groups}
    if (Counter(cols.values())!=expected or len(set(headers[c] for c in cols))!=sum(expected.values())
            or len(info['!Sample_title'])!=len(cols)):
        raise ValueError('Unexpected sample labels')
    results={}
    for row in sheet:
        if not row.get('A','').endswith('_2TO(-dCT)'): continue
        values={}
        for group in ('yes','no','control'):
            a=[float(row[c]) for c in cols if cols[c]==group and row.get(c) not in (None,'null','')]
            values[group]=a
        results[row['C']]=values
    if len(results)!=20: raise ValueError('Unexpected panel')
    return results

def venlafaxine(source):
    return {gene:{k:[len(v),round(statistics.median(v),7)] for k,v in groups.items()}
            for gene,groups in monocytes(source,'ven').items()}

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
