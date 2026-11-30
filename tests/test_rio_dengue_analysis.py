"""Tests sans accès Internet : python -m unittest discover -s tests -v"""
from pathlib import Path
import sys
import unittest
import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import rio_dengue_analysis as m

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'/'rio_2023_2025_weekly.csv'

class TestRioData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.full=m.load_data(DATA)
        cls.train,cls.test=m.split_years(cls.full)

    def test_complete_real_data(self):
        self.assertEqual(len(self.full),106)
        self.assertEqual(len(self.train),34)
        self.assertEqual(len(self.test),34)
        self.assertEqual(int(self.train.cases.sum()),115634)
        self.assertEqual(int(self.test.cases.sum()),9333)

    def test_dates_are_weekly(self):
        self.assertTrue(self.full.date.is_monotonic_increasing)
        self.assertEqual(self.full.epiweek.nunique(),106)
        self.assertEqual(int((self.full.date.diff().dropna().dt.days!=7).sum()),0)

    def test_archived_scores_reconciled(self):
        x=m.audit_first_attempt(self.full,
            ROOT/'data'/'validation_2025_premier_essai.json',
            ROOT/'data'/'validation_2025_premieres_predictions.csv')
        self.assertAlmostEqual(x['metrics']['constant_SEIR']['RMSE'],263.658590623,places=5)
        self.assertAlmostEqual(x['metrics']['temperature_humidity_interaction_SEIR']['RMSE'],64376.4493853,places=4)
        self.assertEqual(x['original_max_beta_date'],'2025-03-16')
        self.assertAlmostEqual(x['original_max_beta_value'],61.2626281,places=4)

    def test_invalid_missing_week_rejected(self):
        x=self.full.drop(index=[5]).reset_index(drop=True)
        p=ROOT/'tests'/'_tmp_week_test.csv'
        try:
            x.to_csv(p,index=False)
            with self.assertRaises(ValueError):
                m.load_data(p)
        finally:
            p.unlink(missing_ok=True)

    def test_2025_missing_values_rejected(self):
        x=self.full.copy()
        x.loc[x.date=='2025-03-16','humidity_pct']=np.nan
        p=ROOT/'tests'/'_tmp_nan_test.csv'
        try:
            x.to_csv(p,index=False)
            with self.assertRaises(ValueError):
                m.load_data(p)
        finally:
            p.unlink(missing_ok=True)

    def test_train_only_weather_standardization(self):
        spec=m.ModelSpec('temp+humid',('T','H'),4)
        X,meta=m.make_covariates(self.full,self.train,self.test,spec)
        modified=self.full.copy()
        modified.loc[modified.date.dt.year==2025,'temperature_c'] += 10.0
        X2,meta2=m.make_covariates(modified,self.train,self.test,spec)
        np.testing.assert_allclose(X[:34],X2[:34],atol=1e-12)
        self.assertEqual(meta['T'],meta2['T'])
        self.assertTrue(np.max(np.abs(X[34:]-X2[34:]))>1.0)

    def test_one_week_lag_correctly_precedes_january(self):
        spec=m.ModelSpec('temp',('T',),4)
        X,meta=m.make_covariates(self.full,self.train,self.test,spec)
        lagged=self.full.set_index('date').temperature_c.shift(4)
        jan_t=lagged.loc[self.train.date.iloc[0]]
        expected=(jan_t-meta['T']['mean'])/meta['T']['std']
        self.assertAlmostEqual(float(X[0,0]),expected,places=8)

    def test_seir_conservation_and_reporting(self):
        p=m.BiologicalAssumptions(N=10000,susceptible_fraction=.7)
        out=m.simulate_seir(np.full(12,.6),first_week_cases=20,pars=p)
        mass=out['states'][:,:4].sum(axis=1)
        np.testing.assert_allclose(mass,p.N,atol=1e-3)
        self.assertTrue(np.all(out['weekly_cases']>=0))
        np.testing.assert_allclose(out['weekly_cases'],p.rho*np.diff(out['states'][:,4]))

    def test_beta_positive(self):
        spec=m.ModelSpec('test',('T',))
        beta=m.beta_from_parameters(np.array([np.log(.3),.25]),np.array([[-1.],[0.],[1.]]),spec)
        np.testing.assert_allclose(beta,[.3*np.exp(-.25),.3,.3*np.exp(.25)])

    def test_beta_extreme_rejected_not_silently_clipped(self):
        spec=m.ModelSpec('test',('T',))
        with self.assertRaises(ValueError):
            m.beta_from_parameters(np.array([np.log(.5),.8]),np.array([[10.]]),spec)

    def test_metrics_and_peak(self):
        s=m.metrics([1,3,7,5],[2,4,4,6])
        self.assertAlmostEqual(s['RMSE'],np.sqrt(12/4))
        self.assertEqual(s['peak_date_error_weeks'],1)

if __name__=='__main__':
    unittest.main()