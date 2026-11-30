"""Tests unitaires (uniquement fichiers synthétiques). Aucune donnée Rio publiée."""
from pathlib import Path
import tempfile
import zipfile
import gzip
import unittest
import sys
import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rio_pipeline import (
    Settings,seir_rhs,simulate_weeks,beta_from_weather,
    prepare_real_data,make_demo_data,standardize_weather,
    fit_transmission,score
)

class SEIRModelTests(unittest.TestCase):
    def test_population_conservation(self):
        p=Settings(N=10_000,sigma=.25,gamma=.20,rho=.5,
                   susceptible_fraction=.75,initial_E=15,initial_I=8)
        sim=simulate_weeks(p,np.full(12,.35))
        np.testing.assert_allclose(sim["states"][:,:4].sum(axis=1),p.N,atol=1e-5)
        self.assertTrue(np.all(sim["states"] >= -1e-6))
        self.assertTrue(np.all(sim["weekly_cases"] >= -1e-6))
        self.assertEqual(len(sim["weekly_cases"]),12)
    def test_flux_balance(self):
        p=Settings(N=1000,sigma=.2,gamma=.15,rho=.7,initial_E=2,initial_I=1)
        rhs=np.array(seir_rhs(0,p.initial_state(),.4,p))
        self.assertAlmostEqual(rhs[:4].sum(),0.,places=12)
        self.assertAlmostEqual(rhs[4],p.sigma*2)
    def test_weather_nesting(self):
        x=np.array([-2.,0.,1.])
        b=beta_from_weather(.32,0.,0.,x,x)
        np.testing.assert_allclose(b,.32)
        v=beta_from_weather(.32,.5,-.3,x,x)
        self.assertTrue(np.all(v > 0))
    def test_bad_settings(self):
        p=Settings(N=1000,rho=1.5)
        with self.assertRaises(ValueError):
            p.initial_state()
    def test_synthetic_data_label(self):
        wave,N,meta=make_demo_data(42)
        self.assertIn("SYNTHETIC",meta["mode"])
        self.assertEqual(len(wave),42)
    def test_training_only_normalization(self):
        wave,_,_=make_demo_data(42)
        w1=wave.copy()
        train=26
        a,_,m=standardize_weather(w1,train)
        w1.loc[train:,"temperature_lag"] += 200
        a2,_,m2=standardize_weather(w1,train)
        np.testing.assert_allclose(a[:train],a2[:train])
        self.assertEqual(m,m2)
    def test_fit_shapes(self):
        wave,N,_=make_demo_data(30)
        cfg=Settings(N=N,rho=.55,susceptible_fraction=.65,
                     initial_E=25,initial_I=15)
        zt,zp,_=standardize_weather(wave,20)
        result=fit_transmission(cfg,zt,zp,wave.cases.to_numpy(),20,climate=False)
        self.assertEqual(len(result["simulation"]["weekly_cases"]),30)
        self.assertTrue(result["parameters"]["beta0"] > 0)
    def test_score(self):
        metrics=score([10.,20.],[12.,22.])
        self.assertAlmostEqual(metrics["RMSE"],2)
        self.assertAlmostEqual(metrics["MAE"],2)

class ArchiveTests(unittest.TestCase):
    @staticmethod
    def _create_zip(path,remove_week=False):
        dates=pd.date_range("2023-12-31",periods=15,freq="7D")
        weekkeys=[202352]+[202400+i for i in range(1,len(dates))]
        cases=pd.DataFrame({"date":dates.strftime("%Y-%m-%d"),"epiweek":weekkeys,
            "geocode":[3304557]*len(dates),"casos":np.arange(len(dates))+1})
        meteo=pd.DataFrame({"date":dates.strftime("%Y-%m-%d"),"epiweek":weekkeys,
            "geocode":[3304557]*len(dates),"temp_med":25+np.arange(len(dates))*.1,
            "precip_tot":np.ones(len(dates))*30})
        if remove_week:
            meteo=meteo.drop(index=5)
        pop=pd.DataFrame({"geocode":[3304557],"year":[2024],"population":[6700000]})
        with zipfile.ZipFile(path,"w") as out:
            for name,data in [("dengue.csv.gz",cases),
                             ("climate.csv.gz",meteo),
                             ("datasus_population_2001_2024.csv.gz",pop)]:
                out.writestr("data_sprint_2025/"+name,
                    gzip.compress(data.to_csv(index=False).encode("utf-8")))
    def test_extract_from_nested_zip(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"test.zip"
            self._create_zip(p)
            wave,N,meta=prepare_real_data(p,"2024-01-07","2024-03-24",lag_weeks=1)
            self.assertEqual(len(wave),12)
            self.assertEqual(N,6700000)
            self.assertEqual(float(wave.iloc[0]["temperature_lag"]),25.)
            self.assertEqual(meta["population_year"],2024)
    def test_missing_climate_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"test.zip"
            self._create_zip(p,remove_week=True)
            with self.assertRaises(ValueError):
                prepare_real_data(p,"2024-01-07","2024-03-24",lag_weeks=1)

if __name__=="__main__":
    unittest.main()
