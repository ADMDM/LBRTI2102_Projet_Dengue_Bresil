"""
LBRTI2102 — External validation 2024 -> 2025, Rio de Janeiro municipality.
Authors: Adam Malila and Augustin Van Ingelgem.

Scientific design:
  - Two core human SEIR variants (constant beta, T+RH+interaction, lag=4).
  - When API rain is verified: third pre-specified T+corrected rainfall variant.
  - Fit ONLY 2024. Transfer beta parameters unchanged to 2025.
  - 2025 conditional evaluation: the first 2025 count initializes E and I,
    so this is not a forecast made in 2024.
  - Mosqlimate API weekly rainfall is corrected with precip_fixed=true.
  - Historical rainfall from FTP archives is NOT treated as corrected.
  - If no 2025 series is available, raise a clear error; never manufacture one.

Usage:
  export MOSQLIMATE_API_KEY="your private key"
  python rio_external_validation.py --source api

or, using IMDC-2026 CSV.GZ downloaded via FileZilla:
  python rio_external_validation.py --source local \
     --cases data/dengue.csv.gz --climate data/climate.csv.gz

Local 2026 raw rainfall must NOT be assumed corrected. The model uses
temperature and relative humidity only in both modes.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

RIO = 3304557
N_DEFAULT = 6_729_894   # value from user's prior IBGE 2024 population extract
SIGMA = 0.2             # day^-1: assumption to verify
GAMMA = 0.2             # day^-1: assumption to verify
RHO = 0.4               # effective reporting fraction: scenario assumption
SUSCEPTIBLE_FRACTION = 0.20  # scenario assumption, not measured
LAG_WEEKS = 4           # pre-specified based on prior exploratory 2024 study
RAW_BASE = "https://api.mosqlimate.org/api/datastore"
TRAIN_START, TRAIN_END = "2024-01-07", "2024-08-25"
TEST_START, TEST_END = "2025-01-05", "2025-08-24"


def fetch_pages(endpoint: str, query: dict, api_key: str) -> pd.DataFrame:
    """Paginated API GET; authenticate via X-UID-Key; no token saved to disk."""
    if not api_key:
        raise ValueError(
            "Mosqlimate API key missing. Set MOSQLIMATE_API_KEY, "
            "or use --source local with downloaded 2026 CSV.GZ files."
        )
    all_rows = []
    session = requests.Session()
    for page in range(1, 21):
        p = dict(query, page=page, per_page=100)
        response = session.get(
            f"{RAW_BASE}/{endpoint}/", params=p,
            headers={"X-UID-Key": api_key, "accept": "application/json"},
            timeout=90,
        )
        response.raise_for_status()
        payload = response.json()
        if not isinstance(payload, dict) or not isinstance(payload.get("items"), list):
            raise ValueError(f"Unexpected Mosqlimate {endpoint} API response")
        items = payload["items"]
        all_rows.extend(items)
        pagination = payload.get("pagination") or {}
        if page >= int(pagination.get("total_pages", page)) or not items:
            break
    if not all_rows:
        raise ValueError(f"Mosqlimate {endpoint}: no results for Rio {RIO}")
    return pd.DataFrame(all_rows)


def read_local_rio(path: str | Path) -> pd.DataFrame:
    """Chunked filtered CSV(.GZ) input; never load all Brazilian cities in memory."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(path)
    parts = []
    for chunk in pd.read_csv(path, compression="infer", chunksize=50000, low_memory=False):
        col = next((name for name in ("geocode", "geocodigo", "municipio_geocodigo")
                    if name in chunk.columns), None)
        if not col:
            raise ValueError(f"{path.name}: missing municipality/geocode column")
        matched = chunk.loc[pd.to_numeric(chunk[col], errors="coerce").eq(RIO)]
        if len(matched):
            parts.append(matched.copy())
    if not parts:
        raise ValueError(f"Rio municipality {RIO} not found in {path.name}")
    return pd.concat(parts, ignore_index=True)


def get_sources(source: str, *, key: str = "", cases: str = "", climate: str = ""):
    if source == "api":
        case_data = fetch_pages("infodengue", {
            "disease": "dengue", "geocode": RIO,
            "start": "2023-10-01", "end": "2025-09-15",
        }, key)
        climate_data = fetch_pages("climate/weekly", {
            "geocode": RIO, "start": 202340, "end": 202538,
            "precip_fixed": "true",
        }, key)
        rainfall_verified = True
    else:
        if not cases or not climate:
            raise ValueError("Local mode requires both --cases and --climate")
        case_data = read_local_rio(cases)
        climate_data = read_local_rio(climate)
        rainfall_verified = False
        warnings.warn("Rainfall from raw archive is not verified as corrected. "
                      "Rainfall will NOT be included in the model.", RuntimeWarning)
    return case_data, climate_data, rainfall_verified


def pick(df: pd.DataFrame, *names: str) -> str:
    col = next((name for name in names if name in df.columns), None)
    if col is None:
        raise ValueError(f"Missing column {names}; available: {list(df.columns)}")
    return col


def clean_sources(cases: pd.DataFrame, climate: pd.DataFrame,
                  rainfall_verified: bool) -> tuple[pd.DataFrame, dict]:
    """Strict join by epidemiological week; no silent filling or deduplication."""
    ac = pick(cases, "SE", "epiweek")
    ad = pick(cases, "data_iniSE", "date")
    ay = pick(cases, "casprov", "casos")
    be = pick(climate, "epiweek", "SE")
    bt = pick(climate, "temp_med_avg", "temp_med")
    bh = pick(climate, "umid_med", "rel_humid_med")
    bp = next((x for x in ("precip_tot_sum", "precip_tot")
               if x in climate.columns), None)
    a = cases[[ac, ad, ay]].copy()
    a.columns = ["epiweek", "date", "cases"]
    b_cols = [be, bt, bh] + ([bp] if bp else [])
    b = climate[b_cols].copy()
    b.columns = ["epiweek", "temperature_c", "humidity_pct"] + (
        ["rainfall_mm"] if bp else []
    )
    a["epiweek"] = pd.to_numeric(a["epiweek"], errors="raise").astype(int)
    b["epiweek"] = pd.to_numeric(b["epiweek"], errors="raise").astype(int)
    a["date"] = pd.to_datetime(a["date"], errors="raise")
    if a.epiweek.duplicated().any() or b.epiweek.duplicated().any():
        raise ValueError("Duplicate epidemiological weeks; inspect source first")
    if rainfall_verified and bp is None:
        raise ValueError("Corrected rain requested, but precip_tot_sum missing")
    joined = a.merge(b, on="epiweek", how="left", validate="one_to_one")
    joined = joined.sort_values("date").reset_index(drop=True)
    needed = ["cases", "temperature_c", "humidity_pct"]
    for column in needed:
        joined[column] = pd.to_numeric(joined[column], errors="coerce")
    if joined[needed].isna().any().any():
        raise ValueError("Missing cases or weather; do not silently impute")
    if (joined.cases < 0).any() or not joined.humidity_pct.between(0, 100).all():
        raise ValueError("Invalid cases or humidity")
    if not (joined.date.diff().dropna() == pd.Timedelta(days=7)).all():
        raise ValueError("Missing/non-consecutive case weeks in the requested period")
    # Important: apply the lag on the FULL continuous pre-2024 / 2024 / 2025 series.
    joined["temperature_lag"] = joined["temperature_c"].shift(LAG_WEEKS)
    joined["humidity_lag"] = joined["humidity_pct"].shift(LAG_WEEKS)
    if "rainfall_mm" in joined and rainfall_verified:
        joined["rainfall_mm"] = pd.to_numeric(joined["rainfall_mm"], errors="coerce")
        if joined["rainfall_mm"].isna().any():
            raise ValueError("Missing corrected rainfall; cannot model its effect")
        if (joined["rainfall_mm"] < 0).any():
            raise ValueError("Negative corrected rainfall")
        joined["rainfall_lag"] = joined["rainfall_mm"].shift(LAG_WEEKS)
    return joined, {
        "cases_column": ay, "temperature_column": bt,
        "humidity_column": bh,
        "rainfall_column": bp if rainfall_verified else None,
        "rainfall_corrected_verified": rainfall_verified,
    }


def season(frame: pd.DataFrame, start: str, end: str) -> pd.DataFrame:
    d = frame.loc[frame.date.between(start, end)].copy().reset_index(drop=True)
    if len(d) != 34:
        raise ValueError(
            f"Expected 34 weeks {start}..{end}; got {len(d)}. "
            "Insufficient or incomplete data for cross-year comparison."
        )
    if d[["temperature_lag", "humidity_lag"]].isna().any().any():
        raise ValueError("Lagged weather not available; request earlier weeks")
    return d


def predictors(train: pd.DataFrame, test: pd.DataFrame):
    """Normalize on 2024 only; 2025 moments must never be used."""
    a = train[["temperature_lag", "humidity_lag"]].to_numpy(float)
    b = test[["temperature_lag", "humidity_lag"]].to_numpy(float)
    mu = a.mean(axis=0)
    sd = a.std(axis=0)
    if min(sd) < 1e-8:
        raise ValueError("Weather variation insufficient in 2024")
    ta = (a - mu) / sd
    tb = (b - mu) / sd
    x_train = np.column_stack([ta[:, 0], ta[:, 1], ta[:, 0]*ta[:, 1]])
    x_test = np.column_stack([tb[:, 0], tb[:, 1], tb[:, 0]*tb[:, 1]])
    return x_train, x_test, {"means": mu.tolist(), "stds": sd.tolist()}


def model_state(population: float, first_week_cases: float):
    if population <= 0 or first_week_cases < 0:
        raise ValueError("Invalid population/first-week cases")
    # The first weekly report only initializes the epidemic state; not a fitted
    # 2025 coefficient. This makes the test a CONDITIONAL transfer evaluation.
    seed = max(10.0, float(first_week_cases) / RHO)
    susceptible = SUSCEPTIBLE_FRACTION * population
    recovered = population - susceptible - 2*seed
    if recovered < 0:
        raise ValueError("Inconsistent susceptible fraction or initial infected")
    return np.array([susceptible, seed, seed, recovered, 0.], dtype=float)


def simulate(population: float, counts_seed: float, beta: np.ndarray) -> np.ndarray:
    current = model_state(population, counts_seed)
    weekly = []
    for b in np.asarray(beta, float):
        if not np.isfinite(b) or b <= 0:
            raise ValueError("Invalid transmission rate")
        def rhs(_, y):
            S,E,I,R,C=y
            inf = b*S*I/population
            progress = SIGMA*E
            rec = GAMMA*I
            return [-inf, inf-progress, progress-rec, rec, progress]
        sol = solve_ivp(rhs, (0, 7), current, t_eval=[7.],
                        rtol=1e-7, atol=1e-7, max_step=1.0)
        if not sol.success:
            raise RuntimeError(sol.message)
        nxt = sol.y[:, -1]
        if abs(nxt[:4].sum()-population) > max(1e-3, population*1e-8):
            raise ArithmeticError("Population not conserved")
        weekly.append(RHO*(nxt[4]-current[4]))
        current=nxt
    return np.asarray(weekly)


def beta_series(x: np.ndarray, parameters: np.ndarray) -> np.ndarray:
    exponent = np.dot(x, parameters[1:]) if len(parameters) > 1 else np.zeros(len(x))
    if np.max(np.abs(exponent)) > 18:
        raise ValueError("Climate extrapolation outside safe range")
    return float(np.exp(parameters[0]))*np.exp(exponent)


def fit_2024(population: float, obs: pd.DataFrame, x: np.ndarray):
    y = obs.cases.to_numpy(float)
    z = np.asarray(x, dtype=float)
    n_features = z.shape[1]
    def objective(parameters):
        try:
            pred = simulate(population, y[0], beta_series(z, parameters))
            return np.sqrt(np.maximum(pred, 0)+1)-np.sqrt(y+1)
        except (ValueError, ArithmeticError, RuntimeError, OverflowError):
            return np.full(len(y), 1e4)
    lower = [np.log(.01)] + [-1.2]*n_features
    upper = [np.log(3)] + [1.2]*n_features
    results = []
    for start_beta in (0.25, 0.6, 1.0):
        initial = [np.log(start_beta)] + [0]*n_features
        results.append(least_squares(objective, initial, bounds=(lower,upper),
                                     max_nfev=150))
    best = min(results, key=lambda a: float(np.dot(a.fun, a.fun)))
    if not best.success:
        warnings.warn(f"2024 optimizer ({n_features} covariates) "
                      f"not converged: {best.message}")
    return best.x


def scores(y, yh):
    a=np.asarray(y,float); b=np.asarray(yh,float)
    return {"RMSE":float(np.sqrt(np.mean((a-b)**2))),
            "MAE":float(np.mean(np.abs(a-b))),
            "bias":float(np.mean(b-a)),
            "peak_date_error_weeks":int(np.argmax(b)-np.argmax(a)),
            "peak_height_error_pct":float(100*(np.max(b)-np.max(a))/max(1.,np.max(a)))}


def run_cross_year(data: pd.DataFrame, out_dir: str | Path,
                   population: float = N_DEFAULT, provenance: dict | None = None):
    """2025 untouched during 2024 fitting; historical model selected in advance."""
    folder = Path(out_dir);folder.mkdir(parents=True,exist_ok=True)
    train = season(data, TRAIN_START, TRAIN_END)
    test = season(data, TEST_START, TEST_END)
    if not (train.date.max() < test.date.min()):
        raise ValueError("Chronological leakage: test must follow train")
    x_train,x_test,norm = predictors(train,test)
    candidates = [
        ("constant_SEIR", x_train[:, :0], x_test[:, :0]),
        ("temperature_humidity_interaction_SEIR", x_train, x_test),
    ]
    if provenance and provenance.get("rainfall_corrected_verified"):
        if "rainfall_lag" not in train or "rainfall_lag" not in test:
            raise ValueError("Corrected lagged precipitation missing")
        rain_train = np.log1p(train["rainfall_lag"].to_numpy(float))
        rain_test = np.log1p(test["rainfall_lag"].to_numpy(float))
        if not np.isfinite(rain_train).all() or not np.isfinite(rain_test).all():
            raise ValueError("Corrected rainfall contains invalid/missing values")
        rp_mean = float(rain_train.mean())
        rp_sd = float(rain_train.std())
        if rp_sd <= 1e-8:
            warnings.warn("Rain has no training variability: omit T+corrected rain")
        else:
            norm["rain_mean_log1p"] = rp_mean
            norm["rain_std_log1p"] = rp_sd
            candidates.append((
                "temperature_corrected_rain_SEIR",
                np.column_stack([x_train[:, 0], (rain_train-rp_mean)/rp_sd]),
                np.column_stack([x_test[:, 0], (rain_test-rp_mean)/rp_sd]),
            ))
    models={}
    plots={}
    for name,tr_x,te_x in candidates:
        fit = fit_2024(population,train,tr_x)
        p_train=simulate(population,train.cases.iloc[0],beta_series(tr_x,fit))
        p_test=simulate(population,test.cases.iloc[0],beta_series(te_x,fit))
        models[name]={"parameters":fit.tolist(),
            "training_2024":scores(train.cases,p_train),
            "conditional_transfer_2025":scores(test.cases.iloc[1:],p_test[1:])}
        plots[name]=(p_train,p_test,beta_series(te_x,fit))
    out=pd.DataFrame({"date":test.date,"observed_2025":test.cases})
    for name in models: out[name] = plots[name][1]
    out.to_csv(folder/"2025_conditional_predictions.csv",index=False)
    (folder/"cross_year_results.json").write_text(json.dumps({
        "method":"2024 calibration -> 2025 conditional transfer; 2025 week 1 seeds E/I",
        "warning":"NOT a fully prospective forecast; parameters frozen, initial 2025 week observed for seeding and excluded from scoring.",
        "validation_weeks_scored":len(test)-1,
        "train_start":TRAIN_START,"train_end":TRAIN_END,
        "test_start":TEST_START,"test_end":TEST_END,
        "lag_weeks":LAG_WEEKS,"normalizer_training_2024":norm,
        "fixed_assumptions":{"N":population,"sigma":SIGMA,"gamma":GAMMA,
                             "rho":RHO,"susceptible_fraction":SUSCEPTIBLE_FRACTION},
        "provenance":provenance,"models":models,
    },indent=2,ensure_ascii=False),encoding="utf-8")
    # 5 complementary charts with human-readable axes and explicit periods.
    fig,ax=plt.subplots(figsize=(11,4.7))
    ax.plot(test.date,test.cases,lw=2.3,label="Observed dengue cases",color="black")
    ax.plot(test.date,plots["constant_SEIR"][1],ls="--",label="Constant SEIR")
    ax.plot(test.date,plots["temperature_humidity_interaction_SEIR"][1],
            label="T + RH + interaction SEIR")
    if "temperature_corrected_rain_SEIR" in plots:
        ax.plot(test.date,plots["temperature_corrected_rain_SEIR"][1],
                label="T + corrected rainfall SEIR",alpha=.85)
    ax.set(title="Independent year 2025 — conditional transfer of 2024 parameters",
           xlabel="2025 epidemiological week",ylabel="Weekly probable cases")
    ax.legend();fig.autofmt_xdate();fig.tight_layout()
    fig.savefig(folder/"01_2025_predictions.png",dpi=180);plt.close(fig)

    fig,ax=plt.subplots(figsize=(11,4))
    ax.plot(test.date, test.temperature_c,label="Mean temperature (°C)")
    ax.set(xlabel="Week",ylabel="Temperature (°C)",title="2025 temperature")
    fig.autofmt_xdate();fig.tight_layout()
    fig.savefig(folder/"02_2025_temperature.png",dpi=180);plt.close(fig)

    fig,ax=plt.subplots(figsize=(11,4))
    ax.plot(test.date,test.humidity_pct,label="Relative humidity",color="tab:purple")
    ax.set(xlabel="Week",ylabel="Relative humidity (%)",title="2025 humidity")
    fig.autofmt_xdate();fig.tight_layout()
    fig.savefig(folder/"03_2025_humidity.png",dpi=180);plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4))
    ax.plot(test.date, plots["constant_SEIR"][2],ls="--",label="Constant effective β")
    ax.plot(test.date, plots["temperature_humidity_interaction_SEIR"][2],
            label="Climate-forced effective β")
    ax.set(xlabel="Week",ylabel="Transmission rate β (day⁻¹)",
           title="Frozen 2024 parameters applied to 2025 weather")
    ax.legend();fig.autofmt_xdate();fig.tight_layout()
    fig.savefig(folder/"04_2025_effective_transmission.png",dpi=180);plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4))
    for name in models:
        ax.plot(test.date, plots[name][1]-test.cases,
                label=name.replace("_"," "))
    ax.axhline(0,color="black",linewidth=.9)
    ax.set(xlabel="Week",ylabel="Predicted - observed cases",
           title="2025 model residuals")
    ax.legend();fig.autofmt_xdate();fig.tight_layout()
    fig.savefig(folder/"05_2025_residuals.png",dpi=180);plt.close(fig)

    return models


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",choices=["api","local"],default="api")
    parser.add_argument("--cases",default="")
    parser.add_argument("--climate",default="")
    parser.add_argument("--population",type=float,default=N_DEFAULT)
    parser.add_argument("--out",default="outputs/external_2025")
    args = parser.parse_args()
    cases,climate,verified = get_sources(
        args.source,key=os.environ.get("MOSQLIMATE_API_KEY",""),
        cases=args.cases,climate=args.climate)
    data,metadata = clean_sources(cases,climate,verified)
    metadata.update({"source":args.source,"municipality":RIO})
    Path(args.out).mkdir(parents=True,exist_ok=True)
    data.to_csv(Path(args.out)/"rio_multiyear_joined.csv",index=False)
    result=run_cross_year(data,args.out,args.population,metadata)
    print("Completed conditional transfer (2024 fit -> 2025) under the fixed assumptions.")
    for name,vals in result.items():
        print(name, vals["conditional_transfer_2025"])


if __name__ == "__main__":
    main()
