"""Tests dédiés aux améliorations post-Consensus (sans réseau).

Lancer : python -m unittest discover -s tests -v
"""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import rio_dengue_analysis as m

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"/"rio_2023_2025_weekly.csv"


class TestConsensusExtensions(unittest.TestCase):
    def test_gaussian_thermal_suitability_bounded(self):
        temps=np.array([18.,28.,38.])
        v=m.thermal_suitability(temps)
        self.assertAlmostEqual(v[1],1.0)
        self.assertTrue(np.all((v>0)&(v<=1)))
        self.assertAlmostEqual(v[0],v[2])

    def test_reporting_delay_preserves_full_convolution_total(self):
        onsets=np.array([0.,10.,0.,0.])
        z=m.reported_cases_with_delay(onsets,[.5,.5])
        np.testing.assert_allclose(z,[0,5,5,0])
        with self.assertRaises(ValueError):
            m.reported_cases_with_delay(onsets,[.2,.3])

    def test_bounded_thermal_features_training_only(self):
        full=m.load_data(DATA)
        a,b=m.split_years(full)
        sp=m.ModelSpec("borné",("G","B","GB"),4)
        X,meta=m.make_covariates(full,a,b,sp)
        changed=full.copy()
        changed.loc[changed.date.dt.year==2025,"temperature_c"]+=3.0
        X2,_=m.make_covariates(changed,a,b,sp)
        np.testing.assert_allclose(X[:len(a)],X2[:len(a)],atol=1e-12)
        self.assertTrue(np.max(np.abs(X[len(a):]-X2[len(a):]))>1e-6)
        self.assertTrue(np.all(np.isfinite(X)))


if __name__=="__main__":
    unittest.main()
