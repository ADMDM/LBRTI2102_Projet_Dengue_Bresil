"""Tests de cohérence : python -m unittest discover -s tests -v."""
import sys
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rio_pipeline import (Settings,load_rio_data,get_weather_matrix,
                          beta_weather,simulate_weeks,evaluation_metrics,
                          peak_metrics,TRAIN_WEEKS)


class TestSEIR(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.weather,cls.observed = load_rio_data(
            Path(__file__).resolve().parents[1]/'data/rio_2023_2024_climate_dengue.csv')

    def test_34_weeks_observed(self):
        self.assertEqual(len(self.observed),34)
        self.assertEqual(len(self.weather),105)
        self.assertEqual(int(self.observed.cases.max()),15067)

    def test_climate_lags(self):
        X,norm=get_weather_matrix(self.weather,self.observed,('T','H'),4)
        self.assertEqual(X.shape,(34,2))
        np.testing.assert_allclose(X[:TRAIN_WEEKS].mean(axis=0),[0,0],atol=1e-10)
        np.testing.assert_allclose(X[:TRAIN_WEEKS].std(axis=0),[1,1],atol=1e-10)
        self.assertIn('T',norm)
        self.assertIn('H',norm)

    def test_lag_is_past(self):
        _,obs=self.weather,self.observed
        X,_=get_weather_matrix(self.weather,obs,('T',),1)
        before=self.weather.set_index('date').loc[obs.date.iloc[0]-pd.Timedelta(days=7),'temp_med']
        # Confirme que le calcul lit bien le climat de la semaine PRECEDENTE
        first=X[0,0]
        all_values=self.weather.set_index('date')['temp_med'].reindex(obs.date-pd.Timedelta(days=7)).values
        expected=(before-all_values[:22].mean())/all_values[:22].std()
        self.assertAlmostEqual(first,expected,8)

    def test_mass_conservation(self):
        cfg=Settings()
        sim=simulate_weeks(cfg,np.ones(10)*0.7)
        np.testing.assert_allclose(sim['states'][:,:4].sum(axis=1),cfg.N,atol=1e-4)
        self.assertTrue((sim['weekly_cases']>=0).all())

    def test_case_observation_equals_delta_C(self):
        cfg=Settings()
        sim=simulate_weeks(cfg,np.ones(8)*0.5)
        np.testing.assert_allclose(sim['weekly_cases'],cfg.rho*np.diff(sim['states'][:,4]))

    def test_baseline_nested(self):
        X,_=get_weather_matrix(self.weather,self.observed,('T','H'),2)
        beta=beta_weather(0.7,np.array([0.,0.]),X)
        np.testing.assert_allclose(beta,np.ones(34)*.7)

    def test_nonphysical_initial_conditions(self):
        with self.assertRaises(ValueError):
            Settings(rho=1.5).initial_state()
        with self.assertRaises(ValueError):
            Settings(susceptible_fraction=0).initial_state()

    def test_metrics_and_peak(self):
        result=evaluation_metrics([1,2,3],[2,2,2]);self.assertAlmostEqual(result['RMSE'],(2/3)**.5)
        p=peak_metrics(self.observed,self.observed.cases.values)
        self.assertEqual(p['peak_week_error'],0)
        self.assertEqual(p['observed_peak_week'],'2024-02-18')

if __name__=='__main__':unittest.main()