"""Reproducible checks for the three search modes and the independent checker."""
from fractions import Fraction as F
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from check_giant import check_json
from fast_moments import solve, verify
from reference import crosscheck, oracle

EXAMPLES = Path(__file__).resolve().parent/'examples'
TARGET = 10**80+12345


class SearchTests(unittest.TestCase):
    def compare_modes(self, L, v, digits=16):
        baseline = solve(L,v,digits)
        options = [{'refined':True}]
        if F(L) <= 2:
            options.append({'small':True})
        for kw in options:
            alt = solve(L,v,digits,**kw)
            for key in ('winners','F_interval','finite','strict_finite','strict_closure'):
                self.assertEqual(baseline[key],alt[key],(L,v,key,alt['mode']))
            if kw.get('small'):
                self.assertLessEqual(alt['counts']['scored'],4)
                self.assertEqual(alt['counts']['sturm_nodes'],0)
        return baseline

    def test_two_tied_laws(self):
        rec = self.compare_modes('31/22','1829/6292',32)
        keys = {(w['t'],w['m'],w['h'],w['j']) for w in rec['winners']}
        self.assertEqual(keys,{(0,1,1,2),(1,1,1,1)})
        self.assertEqual(set(oracle(F(31,22),F(7037,6292))[0]),keys)
        self.assertEqual(rec['strict_finite'],{'status':'attained','min_trials':2})
        self.assertEqual(rec,json.loads((EXAMPLES/'algebraic-tie.json').read_text()))

    def test_every_score_in_small_lists(self):
        # Independent outward-rounded binomial and Poisson convolutions.
        for j in range(1,13):
            L = F(j,4)
            k = int(L)
            for r in range(7):
                tau = (k+(L-k)**2)*r/6
                if tau < L:
                    crosscheck(self.compare_modes(L,L-tau))

    def test_large_interior_multiplicities(self):
        for name,target in [('interior80',None),('target80',TARGET)]:
            path = EXAMPLES/(name+'.json')
            data = json.loads(path.read_text())
            result = self.compare_modes(data['mean'],data['variance'],96)
            self.assertEqual(result,data)
            self.assertEqual(data['counts']['largest_equality_expansion'],0)
            proof = check_json(80,path,target)
            self.assertEqual(proof['h'],data['winners'][0]['h'])
            self.assertEqual(proof['j'],2)
            self.assertGreater(min(pair[0] for pair in
                                   proof['central_score_gap_intervals_scaled'].values()),0)

    def test_large_finite_length(self):
        L = F(6,5)
        result = self.compare_modes(L,L-1-F(1,10**80))
        self.assertEqual(result['finite']['min_trials'],1+4*10**78)
        self.assertEqual(result['strict_finite']['status'],'supremum_only')
        self.assertGreater(result['counts']['norm_rejections'],0)
        self.assertEqual(result['counts']['largest_equality_expansion'],0)

    def test_boundaries(self):
        for L in (F(1,2),10**90):
            result = self.compare_modes(L,L)
            self.assertEqual(len(result['winners']),1)
            self.assertEqual(result['winners'][0]['j'],'all_nonnegative_integers')
        self.assertEqual(self.compare_modes('3/2','1/4')['strict_finite']['status'],
                         'infeasible')
        with self.assertRaises(ValueError):
            solve('1/2','1/10')
        with self.assertRaises(ValueError):
            solve(3,2,small=True)

    def test_modified_records(self):
        path = EXAMPLES/'interior80.json'
        record = json.loads(path.read_text())
        record['winners'][0]['y']='0'
        with patch.object(Path,'read_text',return_value=json.dumps(record)):
            with self.assertRaises(ArithmeticError):
                check_json(80,path)
        other = json.loads((EXAMPLES/'algebraic-tie.json').read_text())
        other['counts']['comparisons']+=1
        with self.assertRaises(ValueError):
            verify(other)

    def test_interval_shape(self):
        path = EXAMPLES/'interior80.json'
        record = json.loads(path.read_text())
        lo,hi = record['F_interval']
        for bad in ({lo:'ignored',hi:'ignored'}, [lo], [lo,hi,hi], [lo,1], None):
            record['F_interval'] = bad
            with patch.object(Path,'read_text',return_value=json.dumps(record)):
                with self.assertRaisesRegex(ValueError,'two decimal strings'):
                    check_json(80,path)
        places = record['digits']
        record['F_interval'] = ['0.'+'0'*places, '0.'+'0'*(places-1)+'1']
        with patch.object(Path,'read_text',return_value=json.dumps(record)):
            with self.assertRaisesRegex(ArithmeticError,'F interval'):
                check_json(80,path)

    def test_replay_input_types(self):
        with self.assertRaisesRegex(ValueError,'JSON object'):
            verify([])
        doc = json.loads((EXAMPLES/'algebraic-tie.json').read_text())
        for field,value in [('mean',[]),('variance',None),('digits',True),('mode',{})]:
            with self.assertRaises(ValueError):
                verify({**doc,field:value})


if __name__=='__main__':
    unittest.main(verbosity=2)
