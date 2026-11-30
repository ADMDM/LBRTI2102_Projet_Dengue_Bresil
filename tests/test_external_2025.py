"""Synthetic unit tests of the 2024->2025 code, NOT epidemiological evidence."""
import unittest
from datetime import datetime
import numpy as np
import pandas as pd
import rio_external_validation as rv


class ExternalValidationTests(unittest.TestCase):
    def test_population_conservation_initially(self):
        y = rv.model_state(100_000., 100.)
        self.assertAlmostEqual(sum(y[:4]), 100_000.)
        self.assertGreaterEqual(y.min(), 0.)

    def test_synthetic_numerical_incidence_nonnegative(self):
        incidence = rv.simulate(100_000., 30., np.full(7, 0.4))
        self.assertEqual(len(incidence), 7)
        self.assertTrue(np.all(incidence >= 0.))

    def test_constant_beta_nested_in_climate_model(self):
        x = np.array([[0.1, -0.5, 0.02], [0.2, 0.4, 0.08]])
        pred = rv.beta_series(x, np.array([np.log(0.35), 0., 0., 0.]))
        np.testing.assert_allclose(pred, 0.35)

    def test_training_moments_not_test_moments(self):
        dates_2024 = pd.date_range("2024-01-07", periods=34, freq="7D")
        dates_2025 = pd.date_range("2025-01-05", periods=34, freq="7D")
        train = pd.DataFrame({"date": dates_2024,
                              "temperature_lag": np.arange(34.),
                              "humidity_lag": np.arange(34.) + 55})
        test = pd.DataFrame({"date": dates_2025,
                             "temperature_lag": np.arange(34.) + 200.,
                             "humidity_lag": np.arange(34.) + 355.})
        Xtr, Xte, normalizer = rv.predictors(train, test)
        self.assertAlmostEqual(float(np.mean(Xtr[:, 0])), 0.)
        self.assertGreater(float(np.mean(Xte[:, 0])), 3.)
        self.assertLess(float(normalizer["means"][0]), 34.)

    def test_missing_2025_wave_is_not_silently_imputed(self):
        df = pd.DataFrame({"date": pd.date_range("2025-01-05",periods=5,freq="7D")})
        with self.assertRaises(ValueError):
            rv.season(df, "2025-01-05", "2025-08-24")

    def test_strict_data_schema(self):
        d = pd.date_range("2024-01-07",periods=10,freq="7D")
        a=pd.DataFrame({"SE":range(202401,202411),"data_iniSE":d,
                        "casprov":np.ones(10,dtype=int)})
        b=pd.DataFrame({"epiweek":range(202401,202411),
                        "temp_med_avg":np.ones(10)*26,
                        "umid_med":np.ones(10)*75,
                        "precip_tot_sum":np.ones(10)*12})
        joined,meta=rv.clean_sources(a,b,rainfall_verified=True)
        self.assertEqual(len(joined),10)
        self.assertTrue(meta["rainfall_corrected_verified"])
        self.assertAlmostEqual(float(joined.rainfall_mm.sum()),120.)

    def test_duplicate_week_rejected(self):
        d=pd.date_range("2024-01-07",periods=2,freq="7D")
        a=pd.DataFrame({"SE":[202401,202401],"data_iniSE":d,"casprov":[2,3]})
        b=pd.DataFrame({"epiweek":[202401,202402],
                        "temp_med_avg":[25.,26.],"umid_med":[70.,71.]})
        with self.assertRaises(ValueError):
            rv.clean_sources(a,b,rainfall_verified=False)


if __name__ == "__main__":
    unittest.main()
