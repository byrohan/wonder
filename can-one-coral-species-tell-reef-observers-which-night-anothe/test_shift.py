"""Check the shift comparison's leakage boundaries and common information set."""
import csv
import unittest
from datetime import date
from math import isclose

from conditional_shift import PHASES, Past, distribution_forecasts, run
from replay import Cycle, DAY
from source_data import ROOT, Site


class ModelTests(unittest.TestCase):
    def test_no_anomaly_information(self):
        target = [Past(2015, 5, 2), Past(2016, 5, 4)]
        joint = [Past(2015, 5, 2, 1), Past(2016, 5, 4, 1)]
        moon = date(2017, 5, 10)
        f, pdf = distribution_forecasts(target, joint, moon, moon+DAY)
        self.assertEqual(f['beta'], 0)
        self.assertEqual(pdf['calendar'], pdf['cue'])
        self.assertTrue(isclose(sum(pdf['cue']), 1))
        self.assertTrue(all(p == 0 for phase,p in zip(PHASES, pdf['cue']) if phase <= 1))

    def test_last_possible_issue(self):
        moon = date(2020, 5, 7)
        target = [Past(2018, 4, -12), Past(2019, 4, -13)]
        joint = [Past(2018, 4, -12, -14), Past(2019, 4, -13, -15)]
        f, _ = distribution_forecasts(target, joint, moon, moon+13*DAY)
        for model in ('calendar','cue','unit_shift'):
            for suffix in ('lo','night','hi'):
                self.assertEqual(f[model+'_'+suffix], moon+14*DAY)

    def test_forecast_invariant_to_unseen_target(self):
        site = Site(1,'X','R','S',1)
        def cycle(year, phases):
            moon = date(year, 4, 10)
            return Cycle(site, moon, {s:(moon+p*DAY,) for s,p in phases.items()})
        past = [cycle(2001, {'A':1,'B':3}), cycle(2002, {'A':2,'B':5})]
        cases = []
        for test in [{'A':1, 'B':4}, {'A':1}, {'A':1,'B':8,'C':11}]:
            p, rs=run([*past,cycle(2003,test)],'many')
            cases.append((p, next(r for r in rs if r['season']==2003 and r['target']=='B')))
        for p, row in cases:
            self.assertEqual(p,cases[0][0])
            for key in ('issue','cue','beta','calendar_night','cue_night','cue_lo','cue_hi'):
                self.assertEqual(row[key],cases[0][1][key])
        self.assertEqual(cases[1][1]['status'],'issued_target_unrecorded')
        _, rows=run([*past,cycle(2003,{'A':1,'B':1})],'many')
        self.assertEqual(rows[0]['status'],'same_night')
        self.assertIsNone(rows[0]['issue'])

    def test_same_roster_reproduces_original_trigger(self):
        def load(path):
            with path.open() as f:
                return {(r['site_id'],r['season'],r['moon'],r['target']):
                        (r['status'],r['issue'],r['target_first']) for r in csv.DictReader(f)}
        for source,name in [('csd','csd_one'),('maldives','landaa_one')]:
            self.assertEqual(load(ROOT/'results'/source/'forecasts.csv'),
                             load(ROOT/'results/shift'/name/'forecasts.csv'))

if __name__=='__main__':
    unittest.main()
