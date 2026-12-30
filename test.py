import json
import unittest
from build import cohorts,ROOT

class Data(unittest.TestCase):
    def test_snapshot(self):
        data=json.loads((ROOT/'data.json').read_text())
        self.assertEqual(len(data),100)
        for g in data.values():
            self.assertEqual(len(g['seq']),len(g['points']))
            self.assertAlmostEqual(sum(p[3] for p in g['points'])/len(g['seq']),g['score'],delta=.1)
            self.assertTrue(g['probes'])
            for groups in g['probes'].values():
                self.assertEqual({k:v[0] for k,v in groups.items()},dict(DLX1=75,DLX0=21,PLB1=44,PLB0=63))

    def test_pairing(self):
        rows=dict(subject_id=['1','1'],visit=['T8','T0'],treatment=['PLB']*2,response=['1']*2)
        self.assertEqual(cohorts(rows),{'PLB1':[(1,0)]})
        rows['response'][0]='0'
        with self.assertRaises(ValueError):
            cohorts(rows)

    def test_open_aggregates(self):
        sets=json.loads((ROOT/'cohorts.json').read_text())
        self.assertEqual(sum(map(sum,sets['dass']['bins'])),39775)
        self.assertEqual(len(sets['ven']),20)
        for row in sets['ven'].values():
            for name,limit in [('yes',5),('no',9),('control',22)]:
                n,value=row[name]
                self.assertTrue(0<n<=limit)
                self.assertGreaterEqual(value,0)

    def test_catalog(self):
        import research
        self.assertEqual(len(research.DRUGS),36)
        self.assertEqual(len({d['atc'] for d in research.DRUGS.values()}),36)
        self.assertIn('Велаксин',research.DRUGS['venlafaxine']['brands'])
        self.assertEqual(research.DRUGS['venlafaxine']['atc'],'N06AX16')
        self.assertEqual(len({g['uid'] for g in research.GENES.values()}),100)
        self.assertEqual(sum(g['module']=='A8' for g in research.GENES.values()),40)

    def test_query_scope(self):
        from research import search
        with self.assertRaises(ValueError):
            search('user-supplied','anxiety')
        data=json.loads((ROOT/'papers.json').read_text())
        self.assertEqual({d['term'] for d in data},{'all','venlafaxine','sertraline','escitalopram'})
        for d in data:
            self.assertIn('OPEN_ACCESS:Y',d['query'])
            self.assertTrue(d['papers'])
            self.assertTrue(all(p['id'].isdigit() for p in d['papers']))

class Comparison(unittest.TestCase):
    def test_exact_contrast(self):
        from comparison import contrast
        a=contrast([1,2,3],[4,5,6])
        self.assertEqual((a['delta'],a['p']),(-1,0.1))
        self.assertEqual(a['loo'],[-1,-1])
        self.assertEqual(contrast([2,2],[2,2])['p'],1)
        self.assertEqual(contrast([2,2],[2,1])['delta'],0.5)
        with self.assertRaises(ValueError):
            contrast([float('nan')],[1])

    def test_bh(self):
        from comparison import adjust
        rows=[{'p':p} for p in (.5,.01,.02,.04)]
        adjust(rows)
        self.assertEqual([r['q'] for r in rows],[.5,.04,.04,.04*4/3])

    def test_aggregate_consistency(self):
        panel=json.loads((ROOT/'comparison.json').read_text())
        ven=json.loads((ROOT/'cohorts.json').read_text())['ven']
        self.assertEqual(panel.keys(),ven.keys())
        for g,d in panel.items():
            self.assertEqual(d['ven']['n'],[5,7 if g=='CCL7' else 9])
            self.assertEqual(d['ser']['n'],[13,6])
            self.assertEqual([round(x,7) for x in d['ven']['medians']],[ven[g][k][1] for k in ['yes','no']])
            for r in d.values():
                self.assertTrue(0<=r['p']<=r['q']<=1)
                self.assertTrue(-1<=r['loo'][0]<=r['delta']<=r['loo'][1]<=1)
        self.assertEqual(sum(d['ven']['delta']*d['ser']['delta']>0 for d in panel.values()),8)
        self.assertTrue(all(r['q']>.05 for d in panel.values() for r in d.values()))
