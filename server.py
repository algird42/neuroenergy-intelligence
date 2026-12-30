"""Loopback server for the public NeuroEnergy atlas."""
import research
import json
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.request import urlopen
import models

PUBLIC = Path(__file__).resolve().parent/'public'
ALLOWED = {g['uid'] for g in json.loads((PUBLIC/'data.json').read_text()).values()}

def trial():
    with urlopen('https://clinicaltrials.gov/api/v2/studies/NCT01407094',timeout=15) as response:
        report=json.load(response)
    results=report['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    measure=next(m for m in results if m['title']=='Hamilton Rating Scale for Depression'
                 and m['timeFrame']=='Week 8' and m['paramType']=='MEAN'
                 and m['dispersionType']=='Standard Deviation')
    names={g['id']:g['title'] for g in measure['groups']}
    values=measure['classes'][0]['categories'][0]['measurements']
    groups={names[g['groupId']]:[float(g['value']),float(g['spread'])] for g in values}
    return [groups['Sertraline'],groups['Placebo']]

class Handler(SimpleHTTPRequestHandler):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,directory=str(PUBLIC),**kwargs)

    def do_GET(self):
        if not self.path.startswith('/api/'):
            return super().do_GET()
        uid=self.path.removeprefix('/api/model/')
        try:
            if self.path.startswith('/api/papers/'):
                _,_,_,term,topic=self.path.split('/')
                data=research.search(term,topic)
            elif self.path=='/api/embarc':
                data=trial()
            elif self.path.startswith('/api/model/') and uid in ALLOWED:
                data=models.fetch(uid)
            else:
                return self.send_error(404)
            body=json.dumps(data,allow_nan=False).encode()
        except (OSError,ValueError,KeyError,TypeError,IndexError,StopIteration):
            return self.send_error(502)
        self.send_response(200)
        self.send_header('Content-Type','application/json')
        self.send_header('Content-Length',str(len(body)))
        self.end_headers()
        self.wfile.write(body)

if __name__=='__main__':
    print('NeuroEnergy · http://127.0.0.1:8766',flush=True)
    ThreadingHTTPServer(('127.0.0.1',8766),Handler).serve_forever()
