import json
import unittest
from build import cohorts,ROOT

class Data(unittest.TestCase):
    def test_snapshot(self):
        data=json.loads((ROOT/'data.json').read_text())
        self.assertEqual(len(data),6)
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
