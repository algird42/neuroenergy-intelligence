"""AlphaFold DB reader adapted from A1."""
import json
import math
import re
from functools import lru_cache
from urllib.request import urlopen

ACCESSION = re.compile(r'(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})')
def parse_pdb(lines, seq):
    points = []
    for line in lines:
        if line.startswith(b'ATOM  ') and line[12:16].strip()==b'CA':
            xyzp = [float(line[i:j]) for i,j in [(30,38),(38,46),(46,54),(60,66)]]
            if not all(map(math.isfinite, xyzp)) or not 0 <= xyzp[-1] <= 100:
                raise ValueError('Некорректные координаты или pLDDT.')
            points.append(xyzp)
    if len(points)!=len(seq) or len(points)<2:
        raise ValueError('Число координат не совпало с длиной последовательности.')
    return points


@lru_cache(maxsize=32)
def fetch(key):
    if not ACCESSION.fullmatch(key):
        raise ValueError('Неверный UniProt ID.')
    with urlopen('https://alphafold.ebi.ac.uk/api/prediction/'+key,timeout=18) as response:
        records = json.load(response)
    rec = next((r for r in records if r.get('modelEntityId')=='AF-'+key+'-F1'
                and not r.get('isComplex') and r.get('uniprotAccession')==key), None)
    if not rec or not rec.get('pdbUrl') or rec.get('sequenceStart',1)!=1:
        raise ValueError('Нет подходящей модели F1 в формате PDB.')
    if not rec['pdbUrl'].startswith('https://alphafold.ebi.ac.uk/files/'):
        raise ValueError('Неизвестный источник координат.')
    seq = rec['sequence']
    with urlopen(rec['pdbUrl'],timeout=30) as response:
        points = parse_pdb(response,seq)
    return dict(id=key, species=rec['organismScientificName'], gene=rec.get('gene') or '',
                name=rec.get('uniprotDescription') or rec.get('uniprotId') or key,
                seq=seq, points=points, version=rec['latestVersion'],
                fragments=sum(not r.get('isComplex') for r in records))
