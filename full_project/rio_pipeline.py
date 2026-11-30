"""
LBRTI2102 — Process-based modelling in bioscience engineering
Climate-driven dengue transmission in Rio de Janeiro (IBGE 3304557).
Adam Malila and Augustin Van Ingelgem — UCLouvain, 2026-27.

A complete, *reproducible modelling pipeline*, derived from the course's
compartmental SIR/SEIR and inverse-modelling teaching examples.

Models:
    dS/dt = -beta(t)*S*I/N
    dE/dt =  beta(t)*S*I/N - sigma*E
    dI/dt =  sigma*E - gamma*I
    dR/dt =  gamma*I
    dC/dt =  sigma*E

C is an auxiliary counter of E -> I transitions; it is NOT part of N.
The mosquitoes are represented indirectly via beta(t). This is a reduced
human SEIR model, not an explicit human-mosquito transmission model.

Baseline: beta(t) = beta0
Weather:  beta(t) = beta0 * exp(theta_T*zT(t-lag)+theta_P*zP(t-lag))
Expected reported cases/week = rho * (C(week_end) - C(week_start)).

Data: InfoDengue/Mosqlimate Sprint CSVs, municipality 3304557.
Input:  a big ZIP containing dengue.csv.gz, climate.csv.gz and
        datasus_population_*.csv.gz; OR a directory containing those files.
Only the Rio rows are read, in chunks. No full unzip is required.

CRITICAL: scientific parameters such as susceptibility, ascertainment and
mean progression periods must be justified BEFORE interpreting real results.
The default values in this code are pedagogical scenario assumptions, NOT
estimates from Rio.
"""
from __future__ import annotations

import argparse
from contextlib import ExitStack
from dataclasses import dataclass, replace
import gzip
import json
from pathlib import Path
import shutil
import warnings
import zipfile

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

RIO_CODE = 3304557
MM_PER_REFERENCE = 1.0


@dataclass(frozen=True)
class Settings:
    """Fixed population and state-transition assumptions (units: people, days)."""
    N: float
    sigma: float = 1.0 / 5.0
    gamma: float = 1.0 / 5.0
    rho: float = 0.40
    susceptible_fraction: float = 0.20
    initial_E: float = 100.0
    initial_I: float = 100.0

    def initial_state(self) -> np.ndarray:
        if not (self.N > 0 and self.sigma > 0 and self.gamma > 0):
            raise ValueError("N, sigma, gamma must be > 0")
        if not (0 < self.rho <= 1 and 0 < self.susceptible_fraction <= 1):
            raise ValueError("rho and susceptible_fraction must be in (0, 1]")
        S = self.N * self.susceptible_fraction
        R = self.N - S - self.initial_E - self.initial_I
        if min(S, R, self.initial_E, self.initial_I) < 0:
            raise ValueError("Inconsistent initial compartment counts")
        return np.array([S, self.initial_E, self.initial_I, R, 0.], dtype=float)


def seir_rhs(t: float, y: np.ndarray, beta: float,
             settings: Settings) -> list[float]:
    """Flux-balance RHS. Rate units: day^-1; flux units: people/day."""
    S, E, I, R, C = y
    infection = beta * S * I / settings.N
    progression = settings.sigma * E
    removal = settings.gamma * I
    return [-infection, infection - progression,
            progression - removal, removal, progression]


def simulate_weeks(settings: Settings, beta_weekly: np.ndarray,
                   *, rtol: float = 1e-8, atol: float = 1e-8) -> dict:
    """Solve the ODE on each 7-day epidemiological week with a fixed beta.

    RK45 uses adaptive internal steps. Integrating each week separately
    avoids accidental interpolation across discontinuities in beta(t).
    """
    beta = np.asarray(beta_weekly, dtype=float)
    if beta.ndim != 1 or len(beta) == 0 or np.any(~np.isfinite(beta)) or np.any(beta <= 0):
        raise ValueError("beta must be a non-empty array of finite positive rates")
    states = np.empty((len(beta) + 1, 5), dtype=float)
    states[0] = settings.initial_state()
    for k, b in enumerate(beta):
        result = solve_ivp(seir_rhs, (0.0, 7.0), states[k],
                           args=(float(b), settings), method="RK45",
                           t_eval=[7.0], rtol=rtol, atol=atol,
                           max_step=1.0)
        if not result.success:
            raise RuntimeError(f"RK45 failed in week {k}: {result.message}")
        states[k+1] = result.y[:, -1]
    mass_error = np.max(np.abs(states[:, :4].sum(axis=1) - settings.N))
    if mass_error > max(1e-5, settings.N*1e-7):
        raise ArithmeticError(f"SEIR mass balance violated: {mass_error}")
    if np.min(states) < -max(1e-6, settings.N*1e-9):
        raise ArithmeticError("Negative population caused by numerical solver")
    incidence = settings.rho * np.diff(states[:, 4])
    if np.min(incidence) < -1e-6:
        raise ArithmeticError("Cumulative counter is decreasing")
    return {"states": states, "weekly_cases": incidence,
            "mass_error": float(mass_error), "beta": beta}


def beta_from_weather(beta0: float, theta_T: float, theta_P: float,
                      zT: np.ndarray, zP: np.ndarray) -> np.ndarray:
    """Positive semi-empirical climate-modulated effective transmission."""
    exponent = theta_T*np.asarray(zT) + theta_P*np.asarray(zP)
    if beta0 <= 0 or not np.isfinite(exponent).all():
        raise ValueError("Nonphysical transmission parameters")
    if np.max(np.abs(exponent)) > 18:
        raise ValueError("Climate extrapolation too extreme for this parameterization")
    return beta0*np.exp(exponent)


def _members(source: Path, prefix: str):
    """Select the relevant CSV.GZ member without extracting a large archive."""
    matches = []
    if source.is_dir():
        matches = [p for p in source.rglob("*")
                   if p.is_file() and p.name.lower().startswith(prefix)
                   and (p.name.endswith(".csv.gz") or p.name.endswith(".csv"))]
    elif source.suffix.lower() == ".zip":
        with zipfile.ZipFile(source) as zf:
            matches = [i.filename for i in zf.infolist() if not i.is_dir()
                       and Path(i.filename).name.lower().startswith(prefix)
                       and (i.filename.lower().endswith(".csv.gz")
                            or i.filename.lower().endswith(".csv"))]
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected exactly one {prefix} CSV(.gz) in {source}, "
            f"found {len(matches)}. Check the archive's file names.")
    return matches[0]


def stream_rio(source: str | Path, prefix: str, chunksize: int = 70_000) -> pd.DataFrame:
    """Read only rows with geocode=3304557 from huge files, in bounded chunks.

    Supports either a 2025/2026 Sprint ZIP, or a folder of the original
    CSV.GZ files. Never loads Brazil-wide tables entirely in memory.
    """
    source = Path(source)
    if not source.exists():
        raise FileNotFoundError(f"Data archive not found: {source}")
    member = _members(source, prefix)
    result = []
    with ExitStack() as stack:
        if source.is_dir():
            fileobj = stack.enter_context(open(member, "rb"))
        else:
            archive = stack.enter_context(zipfile.ZipFile(source))
            fileobj = stack.enter_context(archive.open(member))
        if str(member).lower().endswith(".gz"):
            fileobj = stack.enter_context(gzip.GzipFile(fileobj=fileobj))
        reader = pd.read_csv(fileobj, chunksize=chunksize, low_memory=False)
        for chunk in reader:
            chunk.columns = chunk.columns.astype(str).str.strip()
            col = "geocode" if "geocode" in chunk else "geocodigo" if "geocodigo" in chunk else None
            if col is None:
                raise ValueError(f"{member} does not have a municipality geocode column")
            wanted = pd.to_numeric(chunk[col], errors="coerce").eq(RIO_CODE)
            if wanted.any():
                result.append(chunk.loc[wanted].copy())
    if not result:
        raise ValueError(f"No records for Rio ({RIO_CODE}) in {member}")
    return pd.concat(result, ignore_index=True)


def prepare_real_data(source: str | Path, start_date: str, end_date: str,
                      lag_weeks: int = 1) -> tuple[pd.DataFrame, float, dict]:
    """Get one single-wave weekly dataframe (plus pre-window lagged weather).

    Join by epidemiological week YYYYWW. Never join by row order.
    Use real week dates for the chronological model/validation split.
    """
    if lag_weeks < 0 or lag_weeks > 8:
        raise ValueError("lag_weeks must lie between 0 and 8")
    cases = stream_rio(source, "dengue.")  # select dengue.csv.gz, not dengue_updated_2025.csv.gz
    climate = stream_rio(source, "climate.")
    pop = stream_rio(source, "datasus_population_")
    for df, name in [(cases, "dengue"), (climate, "climate")]:
        required = {"date", "epiweek"}
        if not required.issubset(df.columns):
            raise ValueError(f"{name} missing columns: {required-set(df.columns)}")
        df["epiweek"] = pd.to_numeric(df["epiweek"], errors="raise").astype(int)
        df["date"] = pd.to_datetime(df["date"], errors="raise")
        if df["epiweek"].duplicated().any():
            raise ValueError(f"Duplicate Rio epiweeks in {name}")
    case_col = "casos" if "casos" in cases else "casprov" if "casprov" in cases else None
    t_col = "temp_med" if "temp_med" in climate else "temp_med_avg" if "temp_med_avg" in climate else None
    p_col = next((name for name in ("precip_tot", "precip_tot_sum", "precip_med")
                  if name in climate.columns), None)
    if not all([case_col, t_col, p_col]):
        raise ValueError("Unsupported source columns; check Sprint dataset documentation.")
    a = cases[["date","epiweek",case_col]].rename(columns={case_col:"cases"})
    b = climate[["date","epiweek",t_col,p_col]].rename(
        columns={"date":"climate_date",t_col:"temperature_c",p_col:"rainfall_mm"})
    precipitation_method = "observed weekly precipitation total (mm)"
    if p_col == "precip_med":
        # Sprint 2025 archive unexpectedly lacks documented precip_tot (mm).
        # The available precip_med is a WEEKLY MEAN RATE (mm/h), not a total.
        # 168 hours * mm/h is only an approximate 7-day amount, NOT the
        # corrected ERA5(-Land) total. Legacy precipitation ETL may be wrong.
        import warnings
        b["rainfall_mm"] = pd.to_numeric(b["rainfall_mm"], errors="coerce") * 168.0
        precipitation_method = (
            "APPROXIMATION: 168 h * precip_med (mm/h), legacy archive; "
            "historical precipitation potentially affected by ETL error. "
            "REPLACE with corrected precip_tot_sum from Mosqlimate API "
            "(precip_fixed=true) before interpreting scientific results."
        )
        warnings.warn(precipitation_method, RuntimeWarning, stacklevel=2)
    joined = a.merge(b, on="epiweek", how="left", validate="one_to_one")
    joined = joined.sort_values("date").reset_index(drop=True)
    in_window = joined["date"].between(pd.Timestamp(start_date), pd.Timestamp(end_date))
    if not in_window.any():
        raise ValueError("No matching case weeks for the selected period")
    # Keep enough historical climate weeks before the start for the lag.
    joined["temperature_lag"] = joined["temperature_c"].shift(lag_weeks)
    joined["rainfall_lag"] = joined["rainfall_mm"].shift(lag_weeks)
    wave = joined.loc[in_window].copy().reset_index(drop=True)
    for col in ["cases","temperature_c","rainfall_mm","temperature_lag","rainfall_lag"]:
        wave[col] = pd.to_numeric(wave[col], errors="coerce")
    if wave[["cases","temperature_c","rainfall_mm","temperature_lag","rainfall_lag"]].isna().any().any():
        raise ValueError("Missing or unavailable observations in selected wave/lag window")
    if (wave[["cases","rainfall_mm","rainfall_lag"]] < 0).any().any():
        raise ValueError("Negative cases or precipitation")
    if not (wave["date"].diff().dropna() == pd.Timedelta(days=7)).all():
        raise ValueError("The chosen wave has a missing/nonconsecutive epidemiological week")
    if not (wave["date"] == wave["climate_date"]).all():
        raise ValueError("Disease and climate week start dates disagree")
    if not {"year","population"}.issubset(pop.columns):
        raise ValueError("Population file is missing year/population columns")
    pop["year"] = pd.to_numeric(pop["year"], errors="raise").astype(int)
    target_year = pd.Timestamp(start_date).year
    pp = pop.loc[pop["year"] <= target_year].sort_values("year")
    if pp.empty:
        raise ValueError("No population reference year at or before the wave")
    population = float(pp.iloc[-1]["population"])
    if population <= 0:
        raise ValueError("Population must be positive")
    meta = {"source":str(source),"population_year":int(pp.iloc[-1]["year"]),
            "population":population,"lag_weeks":lag_weeks,
            "source_case_column":case_col,"source_temperature_column":t_col,
            "source_precipitation_column":p_col,
            "precipitation_method":precipitation_method}
    return wave, population, meta


def make_demo_data(weeks: int = 42, seed: int = 2026) -> tuple[pd.DataFrame,float,dict]:
    """Clearly labelled SYNTHETIC test data, never observations of Rio."""
    rng = np.random.default_rng(seed)
    t = np.arange(weeks)
    temp = 25. + 2.5*np.sin(2*np.pi*t/26)
    rain = np.maximum(0., 55. + 35.*np.cos(2*np.pi*t/17))
    zT = (temp-temp[:26].mean())/temp[:26].std()
    logP = np.log1p(rain)
    zP = (logP-logP[:26].mean())/logP[:26].std()
    settings = Settings(N=150_000, rho=.55, susceptible_fraction=.65,
                        initial_E=25., initial_I=15.)
    simulation = simulate_weeks(settings,beta_from_weather(.40,.27,.15,zT,zP))
    y = rng.poisson(np.maximum(simulation["weekly_cases"],0))
    frame = pd.DataFrame({"date":pd.date_range("2024-01-07",periods=weeks,freq="7D"),
            "epiweek": 202400 + 1 + t, "cases":y,
            "temperature_c":temp,"rainfall_mm":rain,
            "temperature_lag":temp,"rainfall_lag":rain})
    return frame, settings.N, {"mode":"SYNTHETIC DEMO — NOT RIO DATA",
                              "source":"deterministic generated example; educational only",
                              "population_year":None}


def standardize_weather(wave: pd.DataFrame, train_weeks: int) -> tuple[np.ndarray,np.ndarray,dict]:
    """Train-only normalization prevents test leakage."""
    T = wave["temperature_lag"].to_numpy(float)
    P = np.log1p(wave["rainfall_lag"].to_numpy(float)/MM_PER_REFERENCE)
    means = [float(T[:train_weeks].mean()), float(P[:train_weeks].mean())]
    scales = [float(T[:train_weeks].std()),float(P[:train_weeks].std())]
    if min(scales) <= 1e-10:
        raise ValueError("Insufficient weather variability in training weeks")
    zT=(T-means[0])/scales[0]
    zP=(P-means[1])/scales[1]
    return zT,zP,{"mean_T":means[0],"std_T":scales[0],
                   "mean_logP":means[1],"std_logP":scales[1]}


def score(obs, pred) -> dict[str,float]:
    obs,pred = np.asarray(obs,float),np.asarray(pred,float)
    if obs.shape != pred.shape or len(obs)==0:
        raise ValueError("Incompatible observation/prediction arrays")
    return {"MAE":float(np.mean(np.abs(obs-pred))),
            "RMSE":float(np.sqrt(np.mean(np.square(obs-pred))))}


def fit_transmission(settings: Settings, zT, zP, observed, train_weeks: int,
                     climate: bool = False) -> dict:
    """Inverse modelling as in lecture 3 / homework: use train weeks ONLY."""
    y=np.asarray(observed,float)
    if train_weeks < 12 or len(y)-train_weeks < 8:
        raise ValueError("Need at least 12 training and 8 validation weeks")
    def residual(x):
        beta0=np.exp(x[0])
        t,p=(x[1],x[2]) if climate else (0.,0.)
        try:
            b=beta_from_weather(beta0,t,p,zT[:train_weeks],zP[:train_weeks])
            pred=simulate_weeks(settings,b)["weekly_cases"]
            return np.log1p(np.maximum(pred,0))-np.log1p(y[:train_weeks])
        except (ValueError,RuntimeError,ArithmeticError,OverflowError):
            return np.full(train_weeks,100.0)
    # Multiple deterministic starts reduce the chance of a bad local optimum.
    attempts=[]
    for b0 in (.15,.35,.7):
        x0=np.array([np.log(b0)]+([0.,0.] if climate else []),float)
        lo=np.array([np.log(.01)]+([-1.2,-1.2] if climate else []))
        hi=np.array([np.log(3.)]+([1.2,1.2] if climate else []))
        result=least_squares(residual,x0,bounds=(lo,hi),max_nfev=120)
        attempts.append(result)
    best=min(attempts,key=lambda f:float(np.sum(f.fun**2)))
    beta0=float(np.exp(best.x[0]))
    t,p=(float(best.x[1]),float(best.x[2])) if climate else (0.,0.)
    sim=simulate_weeks(settings,beta_from_weather(beta0,t,p,zT,zP))
    return {"name":"SEIR + temperature + rain" if climate else "SEIR constant beta",
            "parameters":{"beta0":beta0,"theta_T":t,"theta_P":p},
            "converged":bool(best.success),"training_cost":float(np.sum(best.fun**2)),
            "simulation":sim}


def indicators(y, weeks: pd.Series) -> dict:
    idx=int(np.argmax(y))
    return {"peak_week":str(weeks.iloc[idx].date()),
            "peak_cases":float(np.max(y)),"total_cases":float(np.sum(y))}


def sensitivity(settings,zT,zP,wave,fit):
    """One-at-a-time parameter perturbation, WITHOUT refitting."""
    p=fit["parameters"]
    reference=fit["simulation"]["weekly_cases"]
    output=[{"factor":"Reference","change":"0%","total":float(reference.sum()),
             "peak":float(reference.max())}]
    for key in ["beta0","theta_T","theta_P"]:
        for mult,label in [(0.9,"-10%"),(1.1,"+10%")]:
            params=dict(p)
            params[key]*=mult
            rr=simulate_weeks(settings,beta_from_weather(
                params["beta0"],params["theta_T"],params["theta_P"],zT,zP))
            output.append({"factor":key,"change":label,
                           "total":float(rr["weekly_cases"].sum()),
                           "peak":float(rr["weekly_cases"].max())})
    for key in ["sigma","gamma","rho","susceptible_fraction"]:
        for mult,label in [(0.9,"-10%"),(1.1,"+10%")]:
            cfg=replace(settings,**{key:getattr(settings,key)*mult})
            rr=simulate_weeks(cfg,fit["simulation"]["beta"])
            output.append({"factor":key,"change":label,
                           "total":float(rr["weekly_cases"].sum()),
                           "peak":float(rr["weekly_cases"].max())})
    return pd.DataFrame(output)


def scenario_curves(settings,zT,zP,wave,fit,norm) -> dict:
    """Conditional perturbations, not causal forecasts."""
    p=fit["parameters"]
    weather={
        "Observed historical forcing":(zT,zP),
        "+1 degree C":(zT + 1/norm["std_T"],zP),
        "+20 percent rainfall":(zT,(np.log1p(wave["rainfall_lag"].to_numpy(float)*1.2)
            -norm["mean_logP"])/norm["std_logP"])}
    curves={}
    for name,(u,v) in weather.items():
        curves[name]=simulate_weeks(settings,beta_from_weather(
            p["beta0"],p["theta_T"],p["theta_P"],u,v))["weekly_cases"]
    return curves


def make_figures(wave,settings,train_weeks,base,forced,zT,zP,sens,curves,outdir):
    outdir.mkdir(parents=True,exist_ok=True)
    weeks=wave["date"]
    def fmt(ax):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y",alpha=.2)
    fig,ax=plt.subplots(figsize=(10,4))
    ax.plot(weeks,wave["cases"],label="Observed cases",marker="o",ms=3)
    ax.axvline(weeks.iloc[train_weeks],color="black",linestyle=":",label="Validation starts")
    ax.set(title="Observed weekly dengue cases",ylabel="Reported cases/week",xlabel="Week")
    ax.legend();fmt(ax);fig.tight_layout();fig.savefig(outdir/"01_cases.png",dpi=160);plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4))
    ax.plot(weeks,wave["temperature_c"],label="Temperature (°C)")
    ax.set(ylabel="°C",xlabel="Week",title="Weekly temperature")
    fmt(ax);fig.tight_layout();fig.savefig(outdir/"02_temperature.png",dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,4))
    ax.bar(weeks,wave["rainfall_mm"],width=5,label="Rainfall",alpha=.85)
    ax.set(ylabel="mm/week",xlabel="Week",title="Weekly precipitation")
    fmt(ax);fig.tight_layout();fig.savefig(outdir/"03_rainfall.png",dpi=160);plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4))
    ax.scatter(weeks,wave["cases"],s=15,label="Observed")
    ax.plot(weeks,base["simulation"]["weekly_cases"],label="Constant beta")
    ax.plot(weeks,forced["simulation"]["weekly_cases"],label="Climate forcing")
    ax.axvline(weeks.iloc[train_weeks],color="black",ls=":",label="Validation begins")
    ax.set(title="Observed vs modelled weekly cases",ylabel="Reported cases/week",xlabel="Week")
    ax.legend();fmt(ax);fig.tight_layout();fig.savefig(outdir/"04_fit_validation.png",dpi=170);plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4))
    ax.plot(weeks,forced["simulation"]["beta"],label="Estimated beta(t)")
    ax.set(title="Climate-modulated effective transmission",ylabel="1/day",xlabel="Week")
    fmt(ax);fig.tight_layout();fig.savefig(outdir/"05_beta.png",dpi=160);plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4))
    states=forced["simulation"]["states"]
    boundaries=pd.date_range(weeks.iloc[0],periods=len(states),freq="7D")
    for idx,lab in enumerate(["S","E","I","R"]):
        ax.plot(boundaries,states[:,idx],label=lab)
    ax.set(title="Compartment trajectories (model simulation)",ylabel="People",xlabel="Week")
    ax.legend();fmt(ax);fig.tight_layout();fig.savefig(outdir/"06_compartments.png",dpi=160);plt.close(fig)

    norm_sens=sens.loc[sens["factor"]!="Reference"].copy()
    center=float(sens.loc[sens["factor"]=="Reference","total"].iloc[0])
    norm_sens["relative_change"]=100*(norm_sens["total"]-center)/center if center>0 else np.nan
    fig,ax=plt.subplots(figsize=(10,4))
    ax.barh(norm_sens["factor"]+" "+norm_sens["change"],
            norm_sens["relative_change"])
    ax.axvline(0,color="black",lw=1)
    ax.set(title="One-at-a-time sensitivity (no refitting)",
           xlabel="Change in total modelled cases (%)")
    fmt(ax);fig.tight_layout();fig.savefig(outdir/"07_sensitivity.png",dpi=160);plt.close(fig)

    fig,ax=plt.subplots(figsize=(10,4))
    for label,series in curves.items(): ax.plot(weeks,series,label=label)
    ax.set(title="Hypothetical climate scenarios — NOT causal predictions",
           ylabel="Modelled cases/week",xlabel="Week")
    ax.legend();fmt(ax);fig.tight_layout();fig.savefig(outdir/"08_scenarios.png",dpi=160);plt.close(fig)


def write_results_tex(summary: dict, out: Path) -> None:
    """LaTeX macros are deliberately withheld for SYNTHETIC demonstration data."""
    if summary["data_mode"] != "REAL":
        content = r"""\newcommand{\DataMode}{SYNTHETIC DEMO — no Rio results}
\newcommand{\ValidationRMSEBase}{Not estimated}
\newcommand{\ValidationRMSEClimate}{Not estimated}
\newcommand{\ValidationMAEBase}{Not estimated}
\newcommand{\ValidationMAEClimate}{Not estimated}
\newcommand{\ModelComparison}{Real-data analysis pending}
"""
    else:
        vals=summary["metrics"]
        b=vals["baseline"]["validation"]
        c=vals["climate"]["validation"]
        content=("\n".join([
          r"\newcommand{\DataMode}{REAL DATA}",
          rf"\newcommand{{\ValidationRMSEBase}}{{{b['RMSE']:.1f}}}",
          rf"\newcommand{{\ValidationRMSEClimate}}{{{c['RMSE']:.1f}}}",
          rf"\newcommand{{\ValidationMAEBase}}{{{b['MAE']:.1f}}}",
          rf"\newcommand{{\ValidationMAEClimate}}{{{c['MAE']:.1f}}}",
          r"\newcommand{\ModelComparison}{See the numerical validation results}",
          ""]))
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(content,encoding="utf-8")


def pack_overleaf(template: Path, output: Path, results_tex: Path, figures: Path):
    """Produce an Overleaf-uploadable ZIP from the template + actual generated figures."""
    target=output/"LBRTI2102_Overleaf_Rio.zip"
    with zipfile.ZipFile(target,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for f in template.rglob("*"):
            if not f.is_file() or f.name=="generated_results.tex":
                continue
            z.write(f,f.relative_to(template))
        z.write(results_tex,"generated_results.tex")
        for f in sorted(figures.glob("*.png")):
            z.write(f,Path("figures")/f.name)
    return target


def run_analysis(mode="real", source="data/raw/data_sprint_2025.zip",
                 start="2024-01-07",end="2024-08-25",lag_weeks=1,
                 train_fraction=.65, rho=.4, susceptible_fraction=.2,
                 sigma=1/5,gamma=1/5,out_dir="outputs",overleaf_dir="overleaf"):
    """Main modelling sequence: data → ODE → calibration → sensitivity → validation."""
    if mode not in ("real","demo"):
        raise ValueError("mode must be real or demo")
    if mode=="demo":
        wave,N,meta=make_demo_data()
    else:
        wave,N,meta=prepare_real_data(source,start,end,lag_weeks)
    wave=wave.reset_index(drop=True)
    observed=wave["cases"].to_numpy(float)
    if np.any(~np.isfinite(observed)) or np.any(observed<0):
        raise ValueError("Invalid observed weekly case counts")
    ntrain=int(np.floor(train_fraction*len(wave)))
    if ntrain<12 or len(wave)-ntrain<8:
        raise ValueError("Need >=12 training and >=8 validation weeks")
    zT,zP,norm=standardize_weather(wave,ntrain)
    if mode=="demo":
        cfg=Settings(N=N,rho=.55,susceptible_fraction=.65,
                     sigma=.2,gamma=.2,initial_E=25,initial_I=15)
    else:
        # Transparent, user-adjustable initialization, NOT a biological estimate.
        seed=max(10.0,float(observed[0])/max(rho,.01))
        cfg=Settings(N=N,sigma=sigma,gamma=gamma,rho=rho,
                     susceptible_fraction=susceptible_fraction,
                     initial_E=seed,initial_I=seed)
    baseline=fit_transmission(cfg,zT,zP,observed,ntrain,climate=False)
    climate=fit_transmission(cfg,zT,zP,observed,ntrain,climate=True)
    fits={"baseline":baseline,"climate":climate}
    metrics={}
    for key,fit in fits.items():
        yhat=fit["simulation"]["weekly_cases"]
        metrics[key]={"training":score(observed[:ntrain],yhat[:ntrain]),
                      "validation":score(observed[ntrain:],yhat[ntrain:]),
                      "parameters":fit["parameters"],"converged":fit["converged"],
                      "population_mass_error":fit["simulation"]["mass_error"]}
    sens=sensitivity(cfg,zT,zP,wave,climate)
    scenarios=scenario_curves(cfg,zT,zP,wave,climate,norm)
    destination=Path(out_dir)/("REAL" if mode=="real" else "SYNTHETIC_DEMO")
    make_figures(wave,cfg,ntrain,baseline,climate,zT,zP,sens,scenarios,destination)
    # Small, municipality-only table that can be shared for independent audit.
    wave.to_csv(destination/"rio_weekly_filtered.csv",index=False)
    comparison=pd.DataFrame({"week_start":wave["date"],"epiweek":wave["epiweek"],
        "observed":observed,"pred_baseline":baseline["simulation"]["weekly_cases"],
        "pred_climate":climate["simulation"]["weekly_cases"],
        "block":["training"]*ntrain+["validation"]*(len(wave)-ntrain)})
    comparison.to_csv(destination/"weekly_comparison.csv",index=False)
    sens.to_csv(destination/"sensitivity.csv",index=False)
    summary={"data_mode":"REAL" if mode=="real" else "SYNTHETIC_DEMO",
        "warning":"SYNTHETIC DEMONSTRATION — DO NOT USE FOR SCIENTIFIC CLAIMS" if mode!="real" else
          "Real observations used; parameters and assumptions still require scientific justification",
        "source":meta,"weeks":int(len(wave)),"training_weeks":ntrain,
        "validation_weeks":int(len(wave)-ntrain),"train_end":str(wave["date"].iloc[ntrain-1].date()),
        "validation_start":str(wave["date"].iloc[ntrain].date()),
        "settings":{"N":cfg.N,"sigma":cfg.sigma,"gamma":cfg.gamma,"rho":cfg.rho,
                    "susceptible_fraction":cfg.susceptible_fraction,
                    "initial_E":cfg.initial_E,"initial_I":cfg.initial_I},
        "normalization_training_only":norm,"lag_weeks":lag_weeks,"metrics":metrics,
        "indicators":{"observed":indicators(observed,wave["date"]),
           "baseline":indicators(baseline["simulation"]["weekly_cases"],wave["date"]),
           "climate":indicators(climate["simulation"]["weekly_cases"],wave["date"])}}
    (destination/"results.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding="utf-8")
    macros=destination/"generated_results.tex"
    write_results_tex(summary,macros)
    template=Path(overleaf_dir)
    if template.is_dir() and (template/"main.tex").exists():
        summary["overleaf_zip"]=str(pack_overleaf(template,destination,macros,destination))
    print("SOURCE MODE =",summary["data_mode"],"| weeks =",len(wave))
    print("Population reference =",round(N),", model susceptible fraction =",cfg.susceptible_fraction)
    for key in ("baseline","climate"):
        print(key,"training RMSE =",metrics[key]["training"]["RMSE"],
              "| validation RMSE =",metrics[key]["validation"]["RMSE"])
    print("Output directory:",destination)
    return {"summary":summary,"data":wave,"comparison":comparison,
            "baseline":baseline,"climate":climate,"sensitivity":sens,
            "scenarios":scenarios,"outdir":destination}


def main():
    parser=argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--mode",choices=("real","demo"),default="real")
    parser.add_argument("--source",default="data/raw/data_sprint_2025.zip")
    parser.add_argument("--start",default="2024-01-07")
    parser.add_argument("--end",default="2024-08-25")
    parser.add_argument("--lag-weeks",type=int,default=1)
    parser.add_argument("--train-fraction",type=float,default=.65)
    parser.add_argument("--rho",type=float,default=.4)
    parser.add_argument("--susceptible-fraction",type=float,default=.2)
    parser.add_argument("--sigma",type=float,default=1/5)
    parser.add_argument("--gamma",type=float,default=1/5)
    parser.add_argument("--out-dir",default="outputs")
    parser.add_argument("--overleaf-dir",default="overleaf")
    args=parser.parse_args()
    run_analysis(**vars(args))


if __name__=="__main__":
    main()
