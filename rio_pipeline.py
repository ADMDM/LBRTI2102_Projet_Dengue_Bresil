"""LBRTI2102 — Modélisation mécaniste de la dengue à Rio de Janeiro.

Adam Malila & Augustin Van Ingelgem — UCLouvain, 2026–2027.

Un SEUL moteur de calcul pour le notebook Jupyter et la version .py.
La variable C est un compteur des transitions E->I, non une population.

Préambule scientifique :
- Le modèle n'inclut pas les moustiques explicitement : beta(t) est effectif.
- Ces 34 semaines de 2024 servent à une étude RETROSPECTIVE CONDITIONNELLE.
- La pluie hebdomadaire correcte manque à l'archive disponible. Ne PAS
  utiliser precip_med (mm/h) comme si elle était precip_tot (mm).
- rainy_days est conservé comme variable exploratoire, mais dérivé de la pluie
  dont la chaîne de traitement demande vérification.
- On ne retouche JAMAIS les paramètres en utilisant les 12 semaines de test.

Exécution :
    python rio_pipeline.py --data data/rio_2023_2024_climate_dengue.csv
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
import argparse
import json
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

RIO_CODE = 3304557
N_RIO_2024 = 6_729_894.0  # Valeur issue du fichier population du Sprint dans REAL.zip
WAVE_START = pd.Timestamp("2024-01-07")
WAVE_END = pd.Timestamp("2024-08-25")
TRAIN_WEEKS = 22
SOURCES = {
    "climate": "Mosqlimate Sprint 2025, climate.csv.gz; Rio/3304557",
    "cases": "InfoDengue via Mosqlimate Sprint 2025, dengue.csv.gz; probable cases/casos",
    "population": "Mosqlimate Sprint 2025, datasus_population_2001_2024.csv.gz; Rio 2024",
    "quality_note": "precip_tot ABSENT. precip_med (mm/h) unverified and NOT USED in main models. rainy_days exploratory."
}
FEATURE_COLUMNS = {
    "T": ("temp_med", "Température moyenne", "°C"),
    "Tmin": ("temp_min", "Température minimale", "°C"),
    "Tmax": ("temp_max", "Température maximale", "°C"),
    "H": ("rel_humid_med", "Humidité relative moyenne", "%"),
    "Trange": ("thermal_range", "Amplitude thermique", "°C"),
    "Rdays": ("rainy_days", "Jours pluvieux [à vérifier]", "jours/semaine"),
}


@dataclass(frozen=True)
class Settings:
    """Hypothèses FIXÉES et encore à justifier par la littérature.

    N : population totale [personnes] ; sigma : fin latence [jour-1],
    gamma : fin période infectieuse [jour-1], rho : part rapportée [-].
    susceptible_fraction : susceptible à la date initiale [-].
    """
    N: float = N_RIO_2024
    sigma: float = 1.0 / 5.0
    gamma: float = 1.0 / 5.0
    rho: float = 0.4
    susceptible_fraction: float = 0.2
    initial_E: float = 4417.5
    initial_I: float = 4417.5

    def initial_state(self) -> np.ndarray:
        if self.N <= 0 or self.sigma <= 0 or self.gamma <= 0:
            raise ValueError("N, sigma et gamma doivent être strictement positifs")
        if not (0 < self.rho <= 1) or not (0 < self.susceptible_fraction <= 1):
            raise ValueError("rho et la fraction susceptible doivent être dans (0,1]")
        S = self.N * self.susceptible_fraction
        E = self.initial_E
        I = self.initial_I
        R = self.N - S - E - I
        if min(S, E, I, R) < 0:
            raise ValueError("Les conditions initiales sont physiquement incompatibles")
        return np.array([S, E, I, R, 0.0], dtype=float)


def load_rio_data(csv_path: str | Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Charge un petit CSV public filtré, sans avoir à télécharger 471 Mo.

    Renvoie (meteo historique, cas sur 34 semaines). Les dates précédant 2024
    permettent de calculer les retards sans inventer des mesures absentes.
    """
    path = Path(csv_path)
    if not path.is_file():
        raise FileNotFoundError(f"CSV préparé absent : {path}")
    df = pd.read_csv(path, parse_dates=["date"])
    expected = {"date", "epiweek", "geocode", "cases", "temp_med",
                "temp_min", "temp_max", "rel_humid_med", "thermal_range", "rainy_days"}
    if not expected.issubset(df.columns):
        raise ValueError(f"Colonnes manquantes : {sorted(expected - set(df.columns))}")
    if df["date"].duplicated().any():
        raise ValueError("Des dates sont répétées dans les données météo")
    if not pd.to_numeric(df["geocode"], errors="coerce").eq(RIO_CODE).all():
        raise ValueError("Le fichier contient des communes autres que Rio (3304557)")
    df = df.sort_values("date").reset_index(drop=True)
    df["epiweek"] = pd.to_numeric(df["epiweek"]).astype(int)
    if not df["date"].diff().dropna().eq(pd.Timedelta(days=7)).all():
        raise ValueError("Semaines météorologiques non contiguës")
    observed = df.loc[df.date.between(WAVE_START, WAVE_END)].copy().reset_index(drop=True)
    if len(observed) != 34 or observed.cases.isna().any():
        raise ValueError("On attend 34 semaines complètes de dengue en 2024")
    if not (observed["cases"] >= 0).all():
        raise ValueError("Cas négatifs")
    for tag, (col, _, _) in FEATURE_COLUMNS.items():
        if df[col].isna().any():
            raise ValueError(f"Valeur climatique manquante dans {col}")
    if (df["rainy_days"] < 0).any() or (df["rainy_days"] > 7).any():
        raise ValueError("rainy_days doit être compris entre 0 et 7")
    return df, observed


def get_weather_matrix(weather: pd.DataFrame, observed: pd.DataFrame,
                       feature_keys: tuple[str, ...], lag_weeks: int,
                       train_weeks: int = TRAIN_WEEKS) -> tuple[np.ndarray, dict]:
    """Standardise chaque variable selon les semaines de calibration UNIQUEMENT.

    Les données météo sont décalées en amont : météo à t-lag pour cas à t.
    Les mêmes moyenne/écart-type sont ensuite appliqués à la validation.
    """
    if not 0 <= lag_weeks <= 4:
        raise ValueError("Choisir un retard préspécifié entre 0 et 4 semaines")
    if not 10 <= train_weeks <= len(observed):
        raise ValueError("La période de calibration est invalide")
    if not feature_keys:
        return np.empty((len(observed), 0)), {}
    look = weather.set_index("date")
    values = []
    summary = {}
    for key in feature_keys:
        if key not in FEATURE_COLUMNS:
            raise KeyError(f"Variable non définie : {key}")
        col = FEATURE_COLUMNS[key][0]
        date_lag = observed["date"] - pd.Timedelta(days=7 * lag_weeks)
        x = look[col].reindex(date_lag).to_numpy(float)
        if not np.isfinite(x).all():
            raise ValueError(f"Données manquantes pour {key} avec lag {lag_weeks}")
        mean = float(x[:train_weeks].mean())
        scale = float(x[:train_weeks].std())
        if scale <= 1e-8:
            raise ValueError(f"Pas assez de variation pour {key}")
        values.append((x - mean) / scale)
        summary[key] = {"mean_training": mean, "std_training": scale,
                        "source_column": col, "unit": FEATURE_COLUMNS[key][2]}
    return np.column_stack(values), summary


def rhs_seir(t: float, y: np.ndarray, beta: float, settings: Settings):
    """Conservation des personnes dans S+E+I+R et compteur auxiliaire C.

    E->I est utilisé comme proxy des débuts de cas observables, pas comme
    représentation exhaustive de l'apparition de symptômes ou des déclarations.
    """
    S, E, I, R, C = y
    infection = beta * S * I / settings.N
    progression = settings.sigma * E
    recovery = settings.gamma * I
    return [-infection, infection - progression, progression - recovery,
            recovery, progression]


def simulate_weeks(settings: Settings, beta_weekly: Iterable[float]) -> dict:
    """Intègre sur des intervalles hebdomadaires avec RK45 adaptatif (SciPy).

    beta est constant *à l'intérieur* d'une semaine, puis mis à jour.
    Les rapports attendus pour la semaine sont rho * Delta C.
    """
    beta = np.asarray(list(beta_weekly), dtype=float)
    if beta.ndim != 1 or len(beta) == 0 or not np.isfinite(beta).all() or (beta <= 0).any():
        raise ValueError("Taux beta invalides")
    states = np.empty((len(beta) + 1, 5), float)
    states[0] = settings.initial_state()
    reports = np.empty(len(beta), float)
    for i, current_beta in enumerate(beta):
        result = solve_ivp(rhs_seir, [0.0, 7.0], states[i],
                           args=(float(current_beta), settings),
                           method="RK45", t_eval=[7.0],
                           rtol=3e-6, atol=1e-5, max_step=3.0)
        if not result.success:
            raise RuntimeError(f"Erreur RK45 semaine {i}: {result.message}")
        states[i + 1] = result.y[:, -1]
        reports[i] = settings.rho * (states[i + 1, 4] - states[i, 4])
    mass_error = np.max(abs(states[:, :4].sum(axis=1) - settings.N))
    if mass_error > max(1e-4, settings.N*1e-8):
        raise ArithmeticError(f"Population non conservée: {mass_error}")
    if states.min() < -max(1e-6, settings.N*1e-10):
        raise ArithmeticError("Population négative")
    return {"states": states, "weekly_cases": reports, "beta": beta,
            "mass_error": float(mass_error)}


def beta_weather(beta0: float, coefficients: np.ndarray, standardized: np.ndarray) -> np.ndarray:
    """beta = beta0*exp(sum theta_j*z_j) ; assure beta>0.

    Rappel : coefficients statistiques *conditionnels*, non des effets causaux.
    """
    if beta0 <= 0 or not np.isfinite(beta0):
        raise ValueError("beta0 doit être positif")
    exponents = standardized @ np.asarray(coefficients, dtype=float)
    if np.max(abs(exponents)) > 18:
        raise ValueError("Forçage trop extrême pour cette paramétrisation")
    return beta0 * np.exp(exponents)


def evaluation_metrics(observed: np.ndarray, predicted: np.ndarray) -> dict:
    """Deux erreurs en nombre de cas par semaine (et non en %)."""
    o = np.asarray(observed, float)
    p = np.asarray(predicted, float)
    if o.shape != p.shape or o.size == 0:
        raise ValueError("Longueurs de séries incompatibles")
    return {"RMSE": float(np.sqrt(np.mean((o-p)**2))),
            "MAE": float(np.mean(abs(o-p)))}


def fit_model(settings: Settings, standardized: np.ndarray, observations: np.ndarray,
              train_weeks: int = TRAIN_WEEKS,
              objective: str = "sqrt") -> dict:
    """Calibre beta0 et les coefficients climatiques UNIQUEMENT sur train.

    Les racines carrées des comptes donnent plus de poids au pic que la
    différence des log(1+y), sans imposer une loi de comptage irréaliste.
    Plusieurs initialisations déterministes réduisent les minima locaux.
    """
    obs = np.asarray(observations, float)
    if standardized.shape[0] != obs.size or not 10 <= train_weeks < obs.size:
        raise ValueError("Dimensions/partition invalides")
    if objective not in {"sqrt", "log"}:
        raise ValueError("Fonction de perte 'sqrt' ou 'log' requise")
    nfeatures = standardized.shape[1]
    def residual(x):
        try:
            beta = beta_weather(np.exp(x[0]), x[1:], standardized[:train_weeks])
            estimates = simulate_weeks(settings, beta)["weekly_cases"]
            if objective == "sqrt":
                return np.sqrt(np.maximum(estimates, 0) + 1) - np.sqrt(obs[:train_weeks] + 1)
            return np.log1p(np.maximum(estimates, 0)) - np.log1p(obs[:train_weeks])
        except (ValueError, ArithmeticError, OverflowError, RuntimeError):
            return np.ones(train_weeks)*1e3
    starts = [np.array([np.log(b)] + [0.0]*nfeatures) for b in (0.35, 1.0)]
    low = [np.log(.01)] + [-2.0]*nfeatures
    high = [np.log(4.0)] + [2.0]*nfeatures
    attempts = [least_squares(residual, x0, bounds=(low, high),
                              max_nfev=100, ftol=5e-5, xtol=5e-5, gtol=5e-5)
                for x0 in starts]
    best = min(attempts, key=lambda a: float(np.dot(a.fun, a.fun)))
    beta = beta_weather(float(np.exp(best.x[0])), best.x[1:], standardized)
    simulation = simulate_weeks(settings, beta)
    prediction = simulation["weekly_cases"]
    return {"beta0": float(np.exp(best.x[0])),
            "coefficients": best.x[1:].astype(float),
            "objective": objective,
            "training_cost": float(np.dot(best.fun, best.fun)),
            "converged": bool(best.success), "simulation": simulation,
            "train_metrics": evaluation_metrics(obs[:train_weeks],prediction[:train_weeks]),
            "valid_metrics": evaluation_metrics(obs[train_weeks:],prediction[train_weeks:])}


def peak_metrics(observed: pd.DataFrame, prediction: np.ndarray) -> dict:
    """Sur la vague entière. Pic dans TRAIN : ne le qualifier jamais d'externe."""
    o = observed["cases"].to_numpy(float)
    p = np.asarray(prediction, float)
    idx_o = int(np.argmax(o))
    idx_p = int(np.argmax(p))
    return {"observed_peak_week": str(observed.date.iloc[idx_o].date()),
            "predicted_peak_week": str(observed.date.iloc[idx_p].date()),
            "peak_week_error": idx_p-idx_o,
            "observed_peak_cases": float(o[idx_o]),
            "predicted_peak_cases": float(p[idx_p]),
            "peak_height_error_pct": float(100*(p[idx_p]/o[idx_o]-1))}


def compare_candidates(settings: Settings, weather: pd.DataFrame,
                       observed: pd.DataFrame,
                       *, train_weeks: int=TRAIN_WEEKS,
                       objective: str="sqrt") -> tuple[pd.DataFrame,dict]:
    """Jeu de modèles préétabli à petite dimension.

    Le tableau compare les scores des candidats, mais CHOISIR un candidat
    *après avoir regardé* toutes leurs RMSE de validation invaliderait le test.
    """
    y = observed["cases"].to_numpy(float)
    candidates = [("Sans météo", (), 0), ("T seule, 1 semaine", ("T",), 1),
                  ("T seule, 4 semaines", ("T",), 4)]
    candidates += [("T+H",("T","H"),lag) for lag in range(5)]
    candidates += [("Tmin+H",("Tmin","H"),lag) for lag in range(5)]
    candidates += [("T+H+jours pluvieux [exploratoire]",("T","H","Rdays"),lag)
                   for lag in range(5)]
    details = {}
    rows = []
    for name, keys, lag in candidates:
        X, norms = get_weather_matrix(weather, observed, keys, lag, train_weeks)
        fit = fit_model(settings, X, y, train_weeks, objective)
        k = f"{name} / lag={lag}"
        details[k] = {"model": name, "features": keys, "lag": lag,
                      "scaling": norms, "fit": fit}
        p = peak_metrics(observed, fit["simulation"]["weekly_cases"])
        rows.append({"model": name, "lag_weeks": lag, "n_parameters": 1+len(keys),
                     "train_RMSE": fit["train_metrics"]["RMSE"],
                     "validation_RMSE_exploratory": fit["valid_metrics"]["RMSE"],
                     "validation_MAE_exploratory": fit["valid_metrics"]["MAE"],
                     "peak_week_error": p["peak_week_error"],
                     "peak_cases_predicted": p["predicted_peak_cases"],
                     "beta0": fit["beta0"],
                     "converged": fit["converged"]})
    return pd.DataFrame(rows), details


def sensitivity_analysis(settings:Settings, chosen_fit:dict,
                         X:np.ndarray, observed:pd.DataFrame) -> pd.DataFrame:
    """Sensibilité OAT, paramètres FIXES (sans recalibration)."""
    base_beta = chosen_fit["simulation"]["beta"]
    cases0 = chosen_fit["simulation"]["weekly_cases"]
    rows = [{"variable":"référence", "perturbation":"0%",
             "peak_cases":float(cases0.max()),
             "peak_week": str(observed.date.iloc[np.argmax(cases0)].date()),
             "total_cases":float(cases0.sum())}]
    for key in ["sigma", "gamma", "rho", "susceptible_fraction", "initial_E", "initial_I"]:
        for f, lab in [(.9,"-10%"),(1.1,"+10%")]:
            changed = replace(settings, **{key: getattr(settings,key)*f})
            try:
                c=simulate_weeks(changed,base_beta)["weekly_cases"]
            except (ValueError,ArithmeticError):
                continue
            rows.append({"variable":key,"perturbation":lab,
                         "peak_cases":float(c.max()),
                         "peak_week": str(observed.date.iloc[np.argmax(c)].date()),
                         "total_cases":float(c.sum())})
    return pd.DataFrame(rows)


def create_figures(weather:pd.DataFrame, obs:pd.DataFrame, details:dict,
                   selected_key:str, split:int, out_dir:Path) -> list[Path]:
    """Graphiques enregistrés pour Overleaf et pour audit scientifique."""
    out_dir=Path(out_dir);out_dir.mkdir(parents=True,exist_ok=True)
    charts=[]
    dates=obs.date
    y=obs.cases.to_numpy()
    fig,ax=plt.subplots(figsize=(11,4))
    ax.plot(dates,y,marker="o",linewidth=1.8,label="Cas probables observés")
    ax.axvline(dates.iloc[split],linestyle="--",alpha=.7,label="Début de la validation")
    ax.axvline(dates.iloc[np.argmax(y)],linestyle=":",alpha=.7,label="Pic observé")
    ax.set(title="Dengue à Rio — vague 2024 (cas réels)",ylabel="Cas / semaine",xlabel="Semaine")
    ax.legend();ax.grid(alpha=.2);fig.autofmt_xdate();fig.tight_layout()
    charts.append(out_dir/"01_observed_cases.png");fig.savefig(charts[-1],dpi=150);plt.close(fig)

    fig,axes=plt.subplots(2,1,figsize=(11,7),sharex=True)
    fresh=weather.set_index("date").loc[dates]
    axes[0].plot(dates,fresh.temp_med,label="Température moyenne (°C)")
    axes[0].plot(dates,fresh.temp_min,label="Température minimale (°C)",alpha=.7)
    axes[0].set_ylabel("Température (°C)");axes[0].legend();axes[0].grid(alpha=.2)
    axes[1].plot(dates,fresh.rel_humid_med,label="Humidité relative moyenne (%)")
    axes[1].set_ylabel("Humidité relative (%)");axes[1].legend();axes[1].grid(alpha=.2)
    axes[1].set_xlabel("Semaine");fig.autofmt_xdate();fig.tight_layout()
    charts.append(out_dir/"02_climate_inputs.png");fig.savefig(charts[-1],dpi=150);plt.close(fig)

    fig,ax=plt.subplots(figsize=(11,5))
    ax.plot(dates,y,marker="o",color="black",linewidth=2,label="Observations")
    for name in ["Sans météo / lag=0", "T seule, 4 semaines / lag=4", selected_key]:
        if name in details:
            pred=details[name]["fit"]["simulation"]["weekly_cases"]
            ax.plot(dates,pred,label=name)
    ax.axvline(dates.iloc[split],color="gray",linestyle="--",alpha=.7)
    ax.set(title="SEIR : cas observés et simulations (calibration puis validation)",
           ylabel="Cas / semaine",xlabel="Semaine")
    ax.legend();ax.grid(alpha=.2);fig.autofmt_xdate();fig.tight_layout()
    charts.append(out_dir/"03_model_comparison.png");fig.savefig(charts[-1],dpi=150);plt.close(fig)

    best=details[selected_key]["fit"]
    fig,ax=plt.subplots(figsize=(11,3.8))
    ax.plot(dates,best["simulation"]["beta"],label="β(t) effectif")
    ax.axvline(dates.iloc[split],color="gray",linestyle="--",alpha=.7)
    ax.set(title="Taux de transmission effectif — modèle climatique exploratoire",
           ylabel="β(t) [jour⁻¹]",xlabel="Semaine")
    ax.grid(alpha=.2);fig.autofmt_xdate();fig.tight_layout()
    charts.append(out_dir/"04_effective_transmission.png");fig.savefig(charts[-1],dpi=150);plt.close(fig)

    states=best["simulation"]["states"]
    fig,axes=plt.subplots(2,1,figsize=(10,6.6))
    axes[0].plot(np.arange(len(states)),states[:,0],label="S")
    axes[0].plot(np.arange(len(states)),states[:,3],label="R")
    axes[0].set(ylabel="Personnes",title="Compartiments SEIR (modèle choisi, hypothèses fixes)")
    axes[0].legend();axes[0].grid(alpha=.2)
    axes[1].plot(np.arange(len(states)),states[:,1],label="E")
    axes[1].plot(np.arange(len(states)),states[:,2],label="I")
    axes[1].set(xlabel="Semaine depuis janvier 2024",ylabel="Personnes")
    axes[1].legend();axes[1].grid(alpha=.2);fig.tight_layout()
    charts.append(out_dir/"05_compartments.png");fig.savefig(charts[-1],dpi=150);plt.close(fig)
    return charts


def run_analysis(data_file:str|Path, out_dir:str|Path,
                 selected_name:str="T+H", selected_lag:int=4,
                 settings:Settings|None=None) -> dict:
    """Point d'entrée UNIQUE du notebook et du script autonome.

    selected_lag=4 est une piste EXPLORATOIRE issue de la même vague de 2024.
    Les métriques de validation ne représentent pas un test externe indépendant
    après l'exploration de plusieurs variables et lags.
    """
    settings = settings or Settings()
    out_dir=Path(out_dir);out_dir.mkdir(parents=True,exist_ok=True)
    weather,observed=load_rio_data(data_file)
    table, details = compare_candidates(settings,weather,observed)
    key=f"{selected_name} / lag={selected_lag}"
    if key not in details:
        raise KeyError("Modèle demandé absent des candidats")
    ref=details[key]
    prediction=ref["fit"]["simulation"]["weekly_cases"]
    sensitivity=sensitivity_analysis(settings,ref["fit"],np.empty((len(observed),0)),observed)
    figures=create_figures(weather,observed,details,key,TRAIN_WEEKS,out_dir)
    frame=observed[["date","epiweek","cases"]].copy()
    frame["prediction_SEIR_constant"]=details["Sans météo / lag=0"]["fit"]["simulation"]["weekly_cases"]
    frame["prediction_SEIR_temperature_humidite"]=prediction
    frame["block"] = ["calibration"]*TRAIN_WEEKS+["validation"]*(len(frame)-TRAIN_WEEKS)
    frame.to_csv(out_dir/"observed_vs_predicted.csv",index=False)
    table.to_csv(out_dir/"candidate_models.csv",index=False)
    sensitivity.to_csv(out_dir/"sensitivity.csv",index=False)
    summary={"study":"Rio de Janeiro / 3304557, dengue onset 2024",
             "caveat":"EXPLORATORY only: many candidate models inspected, no independent post-selection test",
             "precipitation":"No valid precip_tot. Not used in final climate candidate; rainy_days exploratory only",
             "sources":SOURCES,"N":settings.N,"train_weeks":TRAIN_WEEKS,
             "test_weeks":len(observed)-TRAIN_WEEKS,
             "settings":{k:float(getattr(settings,k)) for k in settings.__dataclass_fields__},
             "observed_peak":peak_metrics(observed,observed.cases.values),
             "selected_model":{"name":key,"variables":ref["features"],
                               "lag_weeks":ref["lag"],"beta0":ref["fit"]["beta0"],
                               "theta":ref["fit"]["coefficients"].tolist(),
                               "train":ref["fit"]["train_metrics"],
                               "validation_exploratory":ref["fit"]["valid_metrics"],
                               "peak":peak_metrics(observed,prediction)},
             "baseline":{"train":details["Sans météo / lag=0"]["fit"]["train_metrics"],
                         "validation_exploratory":details["Sans météo / lag=0"]["fit"]["valid_metrics"]},
             "naive_zero_validation_RMSE":evaluation_metrics(
                 observed.cases.values[TRAIN_WEEKS:],
                 np.zeros(len(observed)-TRAIN_WEEKS))["RMSE"]}
    (out_dir/"results.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
    return {"weather":weather,"observations":observed,"candidates":table,
            "details":details,"selected":ref,"sensitivity":sensitivity,
            "figures":figures,"summary":summary,"predictions":frame,"out_dir":out_dir}


def main():
    ap=argparse.ArgumentParser(description="Dengue Rio / SEIR exploratoire — données réelles filtrées")
    ap.add_argument("--data",default="data/rio_2023_2024_climate_dengue.csv")
    ap.add_argument("--out",default="outputs/REAL_exploratory")
    ap.add_argument("--selected-name",default="T+H")
    ap.add_argument("--selected-lag",type=int,default=4)
    a=ap.parse_args()
    result=run_analysis(a.data,a.out,a.selected_name,a.selected_lag)
    print("\nAnalyse terminée — série réelle (exploratoire)\n")
    print("Pic observé :",result['summary']['observed_peak']['observed_peak_week'])
    print("Pic simulé :",result['summary']['selected_model']['peak']['predicted_peak_week'])
    print("RMSE de validation (exploratoire) :",round(result['summary']['selected_model']['validation_exploratory']['RMSE'],2))
    print("Sorties :",Path(a.out).resolve())

if __name__ == "__main__":
    main()