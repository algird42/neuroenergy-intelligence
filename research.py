"""Public bibliographic metadata. Adapted from A1 discovery.fetch."""
from datetime import datetime,timezone
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

ROOT=Path(__file__).parent/'public'
DRUGS=json.loads((ROOT/'drugs.json').read_text())
GENES=json.loads((ROOT/'data.json').read_text())
TOPICS={
    'anxiety':'TITLE_ABS:anxiety AND TITLE_ABS:depression',
    'depression':'TITLE_ABS:(depression OR depressive)',
    'mito':'TITLE_ABS:(mitochondria OR mitochondrial) AND TITLE_ABS:(depression OR depressive)',
    'scales':'TITLE_ABS:("GAD-7" OR "HADS-A" OR "HAM-A" OR "DASS-42") AND TITLE_ABS:(depression OR depressive) AND (HAS_SUPPL:Y OR HAS_DATA:Y)'
}

def search(term,topic):
    if term not in (*DRUGS,*GENES,'all') or topic not in TOPICS:
        raise ValueError('Unknown filter')
    query='SRC:MED AND OPEN_ACCESS:Y AND '+TOPICS[topic]
    if term!='all':
        query+=f' AND TITLE_ABS:"{term}"'
    args=urlencode(dict(query=query,format='json',pageSize=12))
    with urlopen('https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+args,timeout=18) as r:
        data=json.load(r)
    papers=[]
    for p in data['resultList']['result']:
        pmid=str(p.get('pmid',''))
        if pmid.isdigit() and p.get('isOpenAccess')=='Y' and p.get('source')=='MED':
            papers.append(dict(id=pmid,title=p['title'],journal=p.get('journalTitle',''),year=p.get('pubYear','')))
    return dict(term=term,topic=topic,query=query,count=data['hitCount'],papers=papers,
                stamp=datetime.now(timezone.utc).isoformat(timespec='seconds'))

if __name__=='__main__':
    topics=[('venlafaxine','anxiety'),('sertraline','anxiety'),('escitalopram','anxiety'),('all','scales')]
    snapshot=[search(*pair) for pair in topics]
    (ROOT/'papers.json').write_text(json.dumps(snapshot,ensure_ascii=False))
