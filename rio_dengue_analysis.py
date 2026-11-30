#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""LBRTI2102 — Dengue Rio : audit 2024–2025 et modèles SEIR reproductibles.

Auteurs : Adam Malila et Augustin Van Ingelgem — UCLouvain, 2026–2027.
Cours : Process-based Modelling in Bioscience Engineering.

OBJECTIF
========
Étudier pourquoi le SEIR « température + humidité + interaction » ajusté sur
2024 donne de très mauvais résultats en 2025, puis mener une expérience de
régularisation et de simplification **sans utiliser 2025 pour sélectionner
les nouveaux modèles**. Les mêmes fonctions sont appelées par le notebook.

DONNÉES
=======
- data/rio_2023_2025_weekly.csv : sous-ensemble Rio = 3304557 provenant du
  ZIP de résultats 2025 communiqué par les étudiants.
- data/validation_2025_premier_essai.json : résultat original, conservé
  sans modification, à titre d'audit.
- La pluie historique n'est PAS utilisée : sa provenance/correction n'est pas
  établie. On travaille seulement avec la température et l'humidité.

ATTENTION MÉTHODOLOGIQUE
=======================
- 2024 est la période de calibration et de sélection interne (22/12 semaines).
- 2025 sert à évaluer **conditionnellement** des modèles dont les paramètres
  de transmission sont gelés après calibration sur l'ensemble de 2024.
- La première semaine 2025 sert à amorcer E et I et est exclue des scores.
- Le retard 4 semaines a été choisi lors de l'exploration initiale de 2024.
- Nous connaissons déjà l'échec du modèle climatique sur 2025, donc tout
  nouveau choix de modèle est une analyse *post-hoc*, pas une validation externe
  indépendante. Une nouvelle année non consultée est nécessaire ensuite.
- Les valeurs de S(0)/N, rho, sigma, gamma sont des hypothèses scénarios ;
  elles ne sont pas estimées indépendamment. Le modèle humain SEIR ne décrit
  PAS explicitement la dynamique biologique du moustique.

EXÉCUTER DANS LE TERMINAL DE VS CODE
====================================
python -m pip install -r requirements.txt
python rio_dengue_analysis.py --data data/rio_2023_2025_weekly.csv \
    --out outputs/ANALYSE_2024_2025

Options : --quick (moins de configurations) ; --no-plots (pas de PNG).
Les tableaux CSV, le JSON des résultats et les figures sont créés dans OUT.

FONCTIONS RÉUTILISABLES
=======================
load_data, split_years, simulate_seir, make_covariates, fit_seir, metrics,
run_analysis, generate_figures. Aucune dépendance au notebook Jupyter.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from dataclasses import dataclass, replace, asdict
from pathlib import Path
from typing import Sequence
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')  # le script peut aussi fonctionner sans serveur graphique
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

PROJECT_ROOT = Path(__file__).resolve().parent
RIO_IBGE = 3304557
N_POP = 6_729_894.0
WINDOW_2024 = ('2024-01-07', '2024-08-25')
WINDOW_2025 = ('2025-01-05', '2025-08-24')
INNER_TRAIN_WEEKS = 22
ORIGINAL_REVIEWED_LAG = 4
FEATURE_LABELS = {
    'T': 'Température', 'H': 'Humidité relative',
    'TH': 'Interaction T×H', 'T2': 'Température²',
    'trend': 'Tendance temporelle',
    'G': 'Aptitude thermique unimodale (28 °C)',
    'B': 'Humidité avec effet borné tanh',
    'GB': 'Interaction thermique × humidité bornées',
}


@dataclass(frozen=True)
class BiologicalAssumptions:
    """Hypothèses scénarios, pas paramètres biologiques inférés.

    N = taille de population municipale (personnes) ; sigma, gamma (jour^-1).
    rho = probabilité de notification/observation ; susceptible_fraction est la
    fraction initiale susceptible (incertaine à cause des sérotypes et immunités).
    """
    N: float = N_POP
    sigma: float = 1.0 / 5.0
    gamma: float = 1.0 / 5.0
    rho: float = 0.40
    susceptible_fraction: float = 0.20

    def initial_state(self, observed_first_week: float) -> np.ndarray:
        if self.N <= 0 or self.sigma <= 0 or self.gamma <= 0:
            raise ValueError('N, sigma et gamma doivent être strictement positifs.')
        if not (0 < self.rho <= 1 and 0 < self.susceptible_fraction <= 1):
            raise ValueError('rho et susceptible_fraction doivent être dans (0,1].')
        if observed_first_week < 0 or not np.isfinite(observed_first_week):
            raise ValueError('Première semaine observée non valide.')
        seed = max(10.0, float(observed_first_week) / self.rho)
        susceptible = self.N * self.susceptible_fraction
        removed = self.N - susceptible - 2*seed
        if removed < 0:
            raise ValueError('Somme des états initiaux supérieure à N.')
        return np.array([susceptible, seed, seed, removed, 0.], dtype=float)


@dataclass(frozen=True)
class ModelSpec:
    name: str
    features: tuple[str, ...]
    lag: int = 0
    ridge: float = 0.0
    coefficient_bound: float = 0.45
    # Un maximum physique n'est PAS connu ; la borne ci-dessous ne doit pas
    # être traitée comme biologique. Une variante bornée est un *stress test*.
    max_beta: float | None = None

    @property
    def nparameters(self) -> int:
        return 1 + len(self.features)


def load_data(path: Path | str) -> pd.DataFrame:
    """Lire les observations Rio préparées, avec contrôles stricts de qualité.

    Le CSV est un instantané de la série 2023–2025 filtrée pour Rio. Il ne faut
    ni traiter les semaines manquantes comme zéro ni confondre cas et prévalence.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f'Données de Rio introuvables : {path}')
    df = pd.read_csv(path, parse_dates=['date'])
    needed = ['date', 'epiweek', 'cases', 'temperature_c', 'humidity_pct']
    if not set(needed).issubset(df.columns):
        raise ValueError(f'Colonnes manquantes : {set(needed)-set(df.columns)}')
    df = df[needed].copy().sort_values('date').reset_index(drop=True)
    if df.date.isna().any() or df.date.duplicated().any():
        raise ValueError('Dates manquantes ou doublons ; vérifier le jeu de données.')
    if df.epiweek.duplicated().any():
        raise ValueError('Semaines épidémiologiques dupliquées.')
    for col in ['epiweek','cases','temperature_c','humidity_pct']:
        df[col] = pd.to_numeric(df[col], errors='raise')
    if df[needed[1:]].isna().any().any():
        raise ValueError('Valeurs manquantes : aucun remplissage automatique.')
    if (df.cases < 0).any() or not df.humidity_pct.between(0,100).all():
        raise ValueError('Cas négatifs ou humidité impossible.')
    if (df.date.diff().dropna() != pd.Timedelta(days=7)).any():
        raise ValueError('La série contient des trous ou intervalles non hebdomadaires.')
    return df


def split_years(data: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fenêtres 2024 et 2025 fixées AVANT le calcul."""
    a = data.loc[data.date.between(*WINDOW_2024)].copy().reset_index(drop=True)
    b = data.loc[data.date.between(*WINDOW_2025)].copy().reset_index(drop=True)
    if len(a) != 34 or len(b) != 34:
        raise ValueError(f'Attendu 34 semaines par saison ; reçu {len(a)}, {len(b)}.')
    return a,b


def seir_derivatives(t: float, y: np.ndarray, beta: float,
                     pars: BiologicalAssumptions) -> list[float]:
    """Bilans de personnes/jour ; C compte E→I et n'appartient PAS à N."""
    S,E,I,R,C = y
    flux_inf = beta * S * I / pars.N
    flux_prog = pars.sigma * E
    flux_sort = pars.gamma * I
    return [-flux_inf, flux_inf-flux_prog,
            flux_prog-flux_sort, flux_sort, flux_prog]


def simulate_seir(beta: Sequence[float], first_week_cases: float,
                  pars: BiologicalAssumptions = BiologicalAssumptions()) -> dict:
    """Intégrer à RK45, semaine par semaine, avec beta constant pendant 7 jours.

    Hypothèse de discrétisation : la météo hebdomadaire force un taux beta
    constant sur chaque semaine. RK45 a des pas internes adaptatifs. L'incidence
    attendue est rho*[C(t+7)-C(t)], pas l'effectif infectieux I(t).
    """
    beta = np.asarray(beta,dtype=float)
    if beta.ndim != 1 or len(beta)==0 or not np.isfinite(beta).all() or (beta<=0).any():
        raise ValueError('beta doit être une série strictement positive et finie.')
    states = np.empty((len(beta)+1,5),float)
    states[0]=pars.initial_state(first_week_cases)
    for k,b in enumerate(beta):
        sol=solve_ivp(seir_derivatives,(0.,7.),states[k],args=(float(b),pars),
                      rtol=2e-7,atol=1e-6,max_step=1.0,t_eval=[7.],method='RK45')
        if not sol.success:
            raise RuntimeError(f'Échec d’intégration en semaine {k}: {sol.message}')
        states[k+1]=sol.y[:,-1]
    if np.max(np.abs(states[:,:4].sum(axis=1)-pars.N)) > max(1e-3,pars.N*1e-8):
        raise ArithmeticError('La population N n’est pas conservée.')
    if np.min(states) < -max(1e-6,pars.N*1e-9):
        raise ArithmeticError('Un état est négatif au-delà de la tolérance.')
    incidence=pars.rho*np.diff(states[:,4])
    return {'weekly_cases':incidence,'states':states,'beta':beta}


def thermal_suitability(temperature_c: np.ndarray | float,
                        optimum_c: float = 28.0,
                        width_c: float = 6.0) -> np.ndarray:
    """Réponse thermique unimodale G(T), bornée dans (0,1].

    L'optimum 28 °C et la largeur 6 °C sont des hypothèses de scénario.
    Cette fonction agrégée n'est pas une loi entomologique calibrée pour Rio.
    """
    if width_c <= 0:
        raise ValueError("La largeur thermique doit être > 0")
    t = np.asarray(temperature_c, dtype=float)
    if not np.isfinite(t).all():
        raise ValueError("Température non finie")
    return np.exp(-0.5*((t-optimum_c)/width_c)**2)


def reported_cases_with_delay(weekly_onsets: Sequence[float],
                              weights: Sequence[float]) -> np.ndarray:
    """Retards de notification ILLUSTRATIFS (pas un nowcast observé).

    weights[j] est la fraction des entrées E→I notifiées j semaines après.
    Le bord droit est tronqué et ne conserve donc pas les notifications
    qui surviendraient après la dernière semaine de la simulation.
    """
    cases=np.asarray(weekly_onsets,float)
    w=np.asarray(weights,float)
    if (cases.ndim!=1 or w.ndim!=1 or len(w)==0 or not np.isfinite(w).all()
        or np.any(w<0) or not np.isclose(w.sum(),1.) or
        not np.isfinite(cases).all() or np.any(cases<0)):
        raise ValueError('Cas et poids de notification invalides')
    return np.convolve(cases,w,mode='full')[:len(cases)]


def _normalize(train_values: np.ndarray, all_values: np.ndarray, label: str):
    m=float(np.mean(train_values)); s=float(np.std(train_values))
    if not np.isfinite(s) or s<1e-8:
        raise ValueError(f'Variable presque constante dans la calibration : {label}')
    return (all_values-m)/s,{'mean':m,'std':s}


def make_covariates(full: pd.DataFrame, ref: pd.DataFrame,
                    target: pd.DataFrame, spec: ModelSpec) -> tuple[np.ndarray,dict]:
    """Construire X sans fuite d'information : moments calculés sur ref seulement.

    Les décalages de température et d'humidité sont calculés dans la série
    continue complète pour que janvier ait les données météo d'avant janvier.
    ref peut être le bloc interne 2024 (22 semaines) ou les 34 semaines 2024.
    """
    if spec.lag<0 or spec.lag>8:
        raise ValueError('Retard autorisé : de 0 à 8 semaines.')
    shifted = full[['date','temperature_c','humidity_pct']].copy()
    shifted['T_lag']=shifted.temperature_c.shift(spec.lag)
    shifted['H_lag']=shifted.humidity_pct.shift(spec.lag)
    dates=pd.concat([ref[['date']],target[['date']]],ignore_index=True)
    tmp=shifted.set_index('date').reindex(dates.date)
    if tmp[['T_lag','H_lag']].isna().any().any():
        raise ValueError('Pas assez d’historique climatique pour appliquer le retard.')
    nref=len(ref)
    T,statT=_normalize(tmp['T_lag'].to_numpy()[:nref],tmp['T_lag'].to_numpy(),'T')
    H,statH=_normalize(tmp['H_lag'].to_numpy()[:nref],tmp['H_lag'].to_numpy(),'H')
    # Le temps est relatif à chaque vague. La tendance sert de contrôle,
    # pas de paramètre causal et n'implique pas que la météo soit informative.
    # Une continuation dans la même saison garde son indice chronologique ;
    # une nouvelle année recommence à la semaine 0.
    target_start = len(ref) if ref.date.iloc[0].year == target.date.iloc[0].year else 0
    t=np.concatenate([np.arange(len(ref)),
                      np.arange(target_start,target_start+len(target))]).astype(float)
    ztrend,statt=_normalize(t[:nref],t,'trend')
    # Transferts 2024→2025 : transformations bornées, centrées sur train seul.
    # G ne dépasse jamais 1 ; B est bornée via tanh. Les valeurs d'optimum et
    # de largeur thermique restent HYPOTHÉTIQUES (pas mesurées à Rio).
    Graw=thermal_suitability(tmp['T_lag'].to_numpy(float))
    G=Graw-float(Graw[:nref].mean())
    Braw=np.tanh((tmp['H_lag'].to_numpy(float)-statH['mean'])/8.0)
    B=Braw-float(Braw[:nref].mean())
    GB=G*B
    GB=GB-float(GB[:nref].mean())
    raw={"T":T,"H":H,"TH":T*H,
         "T2":T*T-float(np.mean(T[:nref]**2)),
         "trend":ztrend,"G":G,"B":B,"GB":GB}
    X=np.column_stack([raw[f] for f in spec.features]) if spec.features else np.zeros((len(dates),0))
    meta={'T':statT,'H':statH,'trend':statt,
          'feature_names':list(spec.features),'lag_weeks':spec.lag}
    return X,meta


def beta_from_parameters(par: np.ndarray, design: np.ndarray,
                         spec: ModelSpec) -> np.ndarray:
    """Calculer beta(t)=exp(log beta0 + X theta) avec contrôle des extrêmes."""
    par=np.asarray(par,float);design=np.asarray(design,float)
    if len(par)!=design.shape[1]+1:
        raise ValueError('Le vecteur de paramètres ne correspond pas au modèle.')
    exponent=par[0]+design@par[1:]
    if not np.isfinite(exponent).all() or np.max(np.abs(exponent))>30:
        raise ValueError('Extrapolation trop extrême ou paramètres non finis.')
    beta=np.exp(exponent)
    # Barrière numérique contre des essais instables à beta énorme.
    # Ce seuil est une précaution ALGORITHMIQUE explicite (pas une constante
    # biologique prouvée) ; les modèles refusés sont tracés dans le CSV.
    if float(np.max(beta)) > 8.0:
        raise ValueError("Beta > 8 jour^-1 : extrapolation hors du domaine numérique admissible")
    if spec.max_beta is not None:
        # Variante de robustesse purement algorithmique ; non une valeur
        # démontrée par la littérature biologique. Ne pas la présenter comme
        # solution physique définitive.
        beta=np.minimum(beta,spec.max_beta)
    return beta


def _score_rmse(obs: Sequence[float], pred: Sequence[float]) -> float:
    a,b=np.asarray(obs,float),np.asarray(pred,float)
    if len(a)==0 or a.shape!=b.shape:
        raise ValueError('Observations/prédictions incompatibles.')
    return float(np.sqrt(np.mean((a-b)**2)))


def metrics(obs: Sequence[float],pred: Sequence[float]) -> dict:
    """Métriques sur les mêmes semaines, sans notion implicite de causalité."""
    obs=np.asarray(obs,float); pred=np.asarray(pred,float)
    if obs.ndim!=1 or obs.shape!=pred.shape or len(obs)==0:
        raise ValueError('Dimensions de scores incorrectes.')
    if not np.isfinite(pred).all():
        raise ValueError('Prédictions non finies.')
    return {
        'RMSE':float(np.sqrt(np.mean((obs-pred)**2))),
        'MAE':float(np.mean(np.abs(obs-pred))),
        'bias':float(np.mean(pred-obs)),
        'peak_date_error_weeks':int(np.argmax(pred)-np.argmax(obs)),
        'peak_height_error_pct':float(100*(pred.max()-obs.max())/max(1,obs.max())),
        'observed_total':float(obs.sum()),
        'predicted_total':float(pred.sum()),
        'total_error_pct':float(100*(pred.sum()-obs.sum())/max(1,obs.sum())),
    }


def fit_seir(obs: Sequence[float],X: np.ndarray,spec: ModelSpec,
             pars: BiologicalAssumptions=BiologicalAssumptions(),
             max_nfev: int=100) -> dict:
    """Calibrer uniquement sur les semaines passées à la fonction.

    L'objectif utilise les écarts sur racine carrée des nombres de cas (moins
    sensible à la domination du grand pic) et ajoute une pénalité Ridge
    aux coefficients météo, sans pénaliser log(beta0).

    Un coefficient climat n'est PAS interprétable causalement. Les bornes sont
    des choix de régularisation heuristiques et doivent être testées.
    """
    obs=np.asarray(obs,float); X=np.asarray(X,float)
    if len(obs)!=X.shape[0] or len(obs)<5 or np.any(obs<0):
        raise ValueError('Série de calibration invalide.')
    nfeat=X.shape[1]
    if nfeat!=len(spec.features):
        raise ValueError('Variables explicatives incorrectes.')
    lb=np.r_[np.log(.01),np.full(nfeat,-spec.coefficient_bound)]
    ub=np.r_[np.log(3.),np.full(nfeat,spec.coefficient_bound)]
    # Positivité de theta_G pour conserver un optimum thermique (si G utilisé).
    for i,feature in enumerate(spec.features):
        if feature == 'G':
            lb[i+1]=0.0
    # Garantir que la pénalisation ne dépend pas de la météo de validation.
    factor=float(np.sqrt(spec.ridge*len(obs))) if spec.ridge else 0.

    def fun(z):
        try:
            beta=beta_from_parameters(z,X,spec)
            pred=simulate_seir(beta,obs[0],pars)['weekly_cases']
            res=np.sqrt(np.maximum(0,pred)+1)-np.sqrt(obs+1)
            if factor and nfeat:
                res=np.r_[res,factor*z[1:]]
            return res
        except (ValueError,RuntimeError,ArithmeticError,OverflowError, FloatingPointError):
            return np.full(len(obs)+(nfeat if factor else 0),1e4)

    solutions=[]
    for start_beta in (.30,.70):
        start=np.r_[np.log(start_beta),np.zeros(nfeat)]
        for i,feature in enumerate(spec.features):
            if feature == 'G':
                start[i+1]=min(0.01,0.1*spec.coefficient_bound)
        result=least_squares(fun,start,bounds=(lb,ub),max_nfev=max_nfev,
                             ftol=2e-5,xtol=2e-5,gtol=2e-5)
        solutions.append(result)
    best=min(solutions,key=lambda sol:float(np.dot(sol.fun,sol.fun)))
    yfit=simulate_seir(beta_from_parameters(best.x,X,spec),obs[0],pars)['weekly_cases']
    return {'params':best.x,'success':bool(best.success),
            'objective':float(np.dot(best.fun,best.fun)),
            'prediction_train':yfit,'train_metrics':metrics(obs,yfit),
            'message':str(best.message)}


def candidate_specs(quick: bool=False) -> list[ModelSpec]:
    """Grille préspécifiée pour la sélection **interne à 2024**.

    Elle comprend des modèles simples et quelques variantes régularisées.
    Les résultats 2025 ne sont PAS utilisés pour choisir les retards ni Ridge.
    """
    lags=(0,4) if quick else (0,2,4)
    specs=[ModelSpec('SEIR constant',()),ModelSpec('SEIR tendance',('trend',),0,5.)]
    families={
        'SEIR température':('T',),
        'SEIR humidité':('H',),
        'SEIR T+H':('T','H'),
        'SEIR T+H+interaction':('T','H','TH'),
        'SEIR T+H+température²':('T','H','T2'),
    }
    for name,features in families.items():
        for lag in lags:
            specs.append(ModelSpec(name,features,lag,0.0,.45))
    for lag in lags:
        for lam in ((25.,) if quick else (10.,50.)):
            specs.append(ModelSpec('SEIR interaction régularisée',('T','H','TH'),
                                   lag,lam,.30))
    # Extensions de scénario inspirées de la revue Consensus ; post-hoc 2025.
    for lag in lags:
        specs.append(ModelSpec('SEIR réponse thermique unimodale',('G',),
                               lag,10.,.45))
        specs.append(ModelSpec('SEIR T_opt+humidité bornée',('G','B'),
                               lag,25.,.45))
        specs.append(ModelSpec('SEIR T_opt+H interaction bornée',('G','B','GB'),
                               lag,50.,.30))
    return specs


def chronological_inner_validation(full: pd.DataFrame,train_2024: pd.DataFrame,
                                   specs: Sequence[ModelSpec],
                                   pars: BiologicalAssumptions) -> tuple[pd.DataFrame,list]:
    """Optimiser les choix de modèles avec 22 semaines 2024 -> 12 semaines 2024.

    Aucune semaine 2025 n'entre ici. Le bloc interne de 12 semaines a été vu
    lors de l'exploration initiale du projet ; il ne constitue donc plus un
    véritable jeu de test indépendant. C'est uniquement un réglage prudent.
    """
    first=train_2024.iloc[:INNER_TRAIN_WEEKS].copy().reset_index(drop=True)
    hold=train_2024.iloc[INNER_TRAIN_WEEKS:].copy().reset_index(drop=True)
    results=[]
    successful=[]
    for idx,spec in enumerate(specs,1):
        try:
            x,meta=make_covariates(full,first,hold,spec)
            fit=fit_seir(first.cases,x[:len(first)],spec,pars,max_nfev=70)
            full_pred=simulate_seir(beta_from_parameters(fit['params'],x,spec),
                                    train_2024.cases.iloc[0],pars)['weekly_cases']
            val=metrics(hold.cases,full_pred[len(first):])
            rec={'family':spec.name,'lag':spec.lag,'ridge':spec.ridge,
                 'n_parameters':spec.nparameters,'CV_RMSE_2024':val['RMSE'],
                 'CV_MAE_2024':val['MAE'],
                 'CV_peak_weeks_2024':np.nan,  # Le pic de février est hors de ce holdout !
                 'fit_converged':fit['success'],
                 'training_RMSE_2024':fit['train_metrics']['RMSE']}
            results.append(rec)
            successful.append((spec,rec))
        except Exception as exc:
            results.append({'family':spec.name,'lag':spec.lag,
                            'ridge':spec.ridge,'n_parameters':spec.nparameters,
                            'CV_RMSE_2024':np.nan,'CV_MAE_2024':np.nan,
                            'CV_peak_weeks_2024':np.nan,
                            'fit_converged':False,'error':str(exc)})
    table=pd.DataFrame(results).sort_values('CV_RMSE_2024',na_position='last')
    if not successful:
        raise RuntimeError('Aucune configuration ne peut être calibrée.')
    # Choisir au plus un candidat par famille, toujours d'après CV 2024.
    picks=[];already=set()
    for spec,rec in sorted(successful,key=lambda v:v[1]['CV_RMSE_2024']):
        if spec.name in already:
            continue
        already.add(spec.name)
        picks.append(spec)
    return table.reset_index(drop=True),picks


def evaluate_cross_year(full: pd.DataFrame,train: pd.DataFrame,test: pd.DataFrame,
                        selected: Sequence[ModelSpec],pars:BiologicalAssumptions):
    """Recalibrer sur 34 semaines 2024, appliquer les coefficients à 2025.

    Tout classement en 2025 est post-hoc au regard de notre historique de
    recherches : nous avons déjà consulté les 2025 avant cette nouvelle grille.
    """
    rows=[];models={}
    for spec in selected:
        try:
            x,scale=make_covariates(full,train,test,spec)
            x_2024=x[:len(train)]; x_2025=x[len(train):]
            fit=fit_seir(train.cases,x_2024,spec,pars,max_nfev=115)
            beta_train=beta_from_parameters(fit['params'],x_2024,spec)
            beta_test=beta_from_parameters(fit['params'],x_2025,spec)
            sim_train=simulate_seir(beta_train,train.cases.iloc[0],pars)
            sim_test=simulate_seir(beta_test,test.cases.iloc[0],pars)
            score=metrics(test.cases.iloc[1:],sim_test['weekly_cases'][1:])
            max_beta=float(np.max(beta_test))
            extreme_beta=max_beta>3.
            extreme_peak=float(np.max(sim_test['weekly_cases']))>10*float(test.cases.max())
            rec={'model':spec.name,'lag':spec.lag,'ridge':spec.ridge,
                 'n_parameters':spec.nparameters,
                 '2024_RMSE':metrics(train.cases,sim_train['weekly_cases'])['RMSE'],
                 'max_beta_2025_day_inverse':max_beta,
                 'flag_extreme_beta_gt3':extreme_beta,
                 'flag_peak_gt10x_observed':extreme_peak,
                 **score}
            rows.append(rec)
            models[spec.name]={'spec':spec,'parameters':fit['params'].tolist(),
                               'normalizer':scale,'train_prediction':sim_train['weekly_cases'],
                               'test_prediction':sim_test['weekly_cases'],
                               'beta_2025':beta_test,'states_2025':sim_test['states'],
                               'cv_selected':True,'converged':fit['success']}
        except Exception as exc:
            rows.append({'model':spec.name,'lag':spec.lag,'ridge':spec.ridge,
                         'n_parameters':spec.nparameters,'error':str(exc),
                         'RMSE':np.nan})
    table=pd.DataFrame(rows).sort_values('RMSE',na_position='last').reset_index(drop=True)
    return table,models


def audit_first_attempt(data:pd.DataFrame, first_path:Path,
                        old_preds_path:Path) -> dict:
    """Recalculer les erreurs du fichier transmis sans en changer les valeurs."""
    recorded=json.loads(first_path.read_text(encoding='utf-8'))
    pred=pd.read_csv(old_preds_path,parse_dates=['date'])
    train,test=split_years(data)
    if not pred.date.reset_index(drop=True).equals(test.date.reset_index(drop=True)):
        raise AssertionError('Les anciennes prédictions ne correspondent pas aux semaines 2025.')
    observed=pred['observed_2025'].to_numpy(float)
    original_metrics={}
    for key in ('constant_SEIR','temperature_humidity_interaction_SEIR'):
        observed_score=metrics(observed[1:],pred[key].to_numpy(float)[1:])
        reported=recorded['models'][key]['conditional_transfer_2025']
        for metric in ('RMSE','MAE','bias','peak_date_error_weeks','peak_height_error_pct'):
            if not np.isclose(observed_score[metric],reported[metric],rtol=1e-6,atol=1e-5):
                raise AssertionError(f'Erreur de reproduction audit précédent : {key} {metric}')
        original_metrics[key]=observed_score
    # Reconstruction du taux beta climatique donné par les paramètres figés
    # du premier essai, pour expliquer la crise du 16 mars 2025.
    means=recorded['normalizer_training_2024']['means']
    scales=recorded['normalizer_training_2024']['stds']
    p=recorded['models']['temperature_humidity_interaction_SEIR']['parameters']
    # IMPORTANT : le retard 4 semaines s'applique AVANT la normalisation.
    full_d=data.set_index('date')
    weather=full_d[['temperature_c','humidity_pct']].shift(recorded['lag_weeks']).reindex(test.date)
    T=(weather.temperature_c.to_numpy()-means[0])/scales[0]
    H=(weather.humidity_pct.to_numpy()-means[1])/scales[1]
    beta=np.exp(p[0]+p[1]*T+p[2]*H+p[3]*T*H)
    idx=int(np.argmax(beta))
    return {'recorded':recorded,'prediction':pred,'metrics':original_metrics,
            'original_beta_2025':beta,'original_max_beta_date':str(test.date.iloc[idx].date()),
            'original_max_beta_value':float(beta[idx]),
            'original_peak':float(pred['temperature_humidity_interaction_SEIR'].max()),
            'original_peak_date':str(pred.date.iloc[int(pred['temperature_humidity_interaction_SEIR'].argmax())].date())}


def seasonal_naive_2024_shape(train:pd.DataFrame,test:pd.DataFrame) -> np.ndarray:
    """Contrôle descriptif, utilisant les cas 2024 et 1re semaine 2025.

    Ce contrôle n'est PAS un SEIR et ne doit pas être interprété causalement.
    """
    scale=float(test.cases.iloc[0])/max(1.,float(train.cases.iloc[0]))
    return train.cases.to_numpy(float)*scale


def sensitivity_fixed_2025(test:pd.DataFrame,model_obj:dict,
                           assumptions:BiologicalAssumptions)->pd.DataFrame:
    """Analyse locale d'hypothèses, sans recalibration : impact sur RMSE 2025."""
    beta=np.asarray(model_obj['beta_2025'],float)
    scenarios=[]
    tests={'sigma':(0.8,1.2),'gamma':(0.8,1.2),
           'rho':(0.8,1.2),'susceptible_fraction':(0.75,1.25)}
    for name,mults in tests.items():
        for mult in mults:
            changed=getattr(assumptions,name)*mult
            if name in ('rho','susceptible_fraction') and not (0<changed<=1):
                continue
            config=replace(assumptions,**{name:changed})
            try:
                pred=simulate_seir(beta,test.cases.iloc[0],config)['weekly_cases']
                sm=metrics(test.cases.iloc[1:],pred[1:])
                scenarios.append({'assumption':name,'factor':mult,
                                  'changed_value':changed,'RMSE':sm['RMSE'],
                                  'peak_error_weeks':sm['peak_date_error_weeks']})
            except Exception as exc:
                scenarios.append({'assumption':name,'factor':mult,
                                  'changed_value':changed,'error':str(exc)})
    return pd.DataFrame(scenarios)


def run_consensus_diagnostics(out: Path, train: pd.DataFrame,
                              test: pd.DataFrame, model_obj: dict,
                              pars: BiologicalAssumptions,
                              make_plots: bool = True) -> dict:
    """Trois essais d'après Consensus, sans réajuster beta en 2025.

    DIAGNOSTICS POST-HOC et non validation. S0/N et rho ne sont pas estimés.
    Aucun kernel de notification ci-dessous ne provient de la surveillance Rio.
    """
    out=Path(out)
    beta=np.asarray(model_obj['beta_2025'],float)
    observations=test.cases.to_numpy(float)
    source_seed=float(observations[0])
    variation=[]
    for susceptible in (0.05,0.10,0.20,0.30,0.40):
        for rho in (0.20,0.40,0.60):
            scenario=replace(pars,susceptible_fraction=susceptible,rho=rho)
            pred=simulate_seir(beta,source_seed,scenario)['weekly_cases']
            m=metrics(observations[1:],pred[1:])
            variation.append({'susceptible_fraction_2025':susceptible,
                             'reporting_fraction_2025':rho,
                             'RMSE':m['RMSE'],'MAE':m['MAE'],
                             'peak_error_weeks':m['peak_date_error_weeks'],
                             'predicted_total_33':m['predicted_total'],
                             'observed_total_33':m['observed_total']})
    variation=pd.DataFrame(variation)
    variation.to_csv(out/'20_scenarios_susceptibilite_declaration.csv',index=False)

    onset=simulate_seir(beta,source_seed,pars)['weekly_cases']
    # Les retards ci-dessous ne sont pas des distributions observées à Rio.
    kernels={
        'Aucun retard':(1.0,),
        'Retard court (35% en semaine suivante)':(0.65,0.35),
        'Retard réparti sur 2 semaines':(0.40,0.40,0.20),
    }
    delays=[]
    for label,w in kernels.items():
        observed_scen=reported_cases_with_delay(onset,w)
        m=metrics(observations[2:],observed_scen[2:])
        delays.append({'kernel':label,'weights':repr(w),
                       'RMSE_32_comparable':m['RMSE'],
                       'peak_error_weeks_32':m['peak_date_error_weeks'],
                       'source':'scénario illustratif non mesuré à Rio'})
    delays=pd.DataFrame(delays)
    delays.to_csv(out/'21_scenarios_delai_notification.csv',index=False)

    made=[]
    if make_plots:
        t=np.linspace(18,38,201)
        fig,ax=plt.subplots(figsize=(8,4))
        ax.plot(t,thermal_suitability(t),label='G(T), optimum fixé à 28 °C')
        ax.axvspan(float(train.temperature_c.min()),float(train.temperature_c.max()),
                   alpha=.12,label='Températures 2024')
        ax.axvspan(float(test.temperature_c.min()),float(test.temperature_c.max()),
                   alpha=.12,label='Températures 2025')
        ax.set(xlabel='Température moyenne (°C)',ylabel='Aptitude relative (0–1)',
               title='Réponse thermique unimodale hypothétique, non calibrée à Rio')
        ax.legend(loc='lower center');ax.grid(alpha=.2)
        fig.tight_layout();name='20_reponse_thermique_unimodale.png'
        fig.savefig(out/name,dpi=150);plt.close(fig);made.append(name)

        fig,ax=plt.subplots(figsize=(9,4.7))
        mat=variation.pivot(index='susceptible_fraction_2025',
                            columns='reporting_fraction_2025',values='RMSE')
        im=ax.imshow(mat.to_numpy(),aspect='auto',origin='lower')
        ax.set_xticks(np.arange(len(mat.columns)),labels=[f'{v:.2f}' for v in mat.columns])
        ax.set_yticks(np.arange(len(mat.index)),labels=[f'{v:.2f}' for v in mat.index])
        ax.set(xlabel='Fraction notifiée rho (scénario 2025)',
               ylabel='Fraction susceptible S0/N (scénario 2025)',
               title='RMSE 2025 : scénarios post-hoc, beta 2024 gelé')
        fig.colorbar(im,ax=ax,label='RMSE 2025 (cas/semaine)')
        fig.tight_layout();name='21_susceptibilite_et_declaration.png'
        fig.savefig(out/name,dpi=150);plt.close(fig);made.append(name)

        fig,ax=plt.subplots(figsize=(11,4.3))
        ax.plot(test.date,observations,color='black',lw=2,label='Observations 2025')
        for label,w in kernels.items():
            ax.plot(test.date,reported_cases_with_delay(onset,w),label=label)
        ax.set(xlabel='Semaine 2025',ylabel='Cas/semaine',
               title='Hypothèses de délai de notification (non estimées)')
        ax.legend(fontsize=8);fig.autofmt_xdate();fig.tight_layout()
        name='22_delais_de_notification.png'
        fig.savefig(out/name,dpi=150);plt.close(fig);made.append(name)

    info={
        'statut':'EXPLORATOIRE/POST-HOC ; pas une validation externe indépendante',
        'observation':'les retards sont des kernels illustratifs, pas du nowcasting',
        'susceptibility_identifiability':'S0/N, rho et beta sont confondus sur cas seuls',
        'thermal_optimum_c_scenario':28.0,
        'thermal_width_c_scenario':6.0,
        'rainfall':'exclue : anciennes précipitations incertaines',
        'susceptibility_scenarios':int(len(variation)),
        'reporting_delay_scenarios':int(len(delays)),
        'figure_files':made,
    }
    (out/'23_consensus_diagnostics.json').write_text(
        json.dumps(info,ensure_ascii=False,indent=2),encoding='utf-8')
    return {'scenarios_S0_rho':variation,'scenarios_delays':delays,
            'metadata':info,'figures':made}


def _figure(out:Path,filename:str):
    plt.tight_layout()
    path=out/filename
    plt.savefig(path,dpi=145,bbox_inches='tight')
    plt.close()
    return filename


def generate_figures(out:Path,data:pd.DataFrame,train:pd.DataFrame,test:pd.DataFrame,
                     archived:dict,cv_table:pd.DataFrame,scores:pd.DataFrame,
                     fitted:dict, sensitivity:pd.DataFrame) -> list[str]:
    """Figures autonomes avec titres, périodes et axes unitaires.

    Les modèles qui divergent sont montrés sur axes logarithmiques séparés :
    ne jamais masquer leurs erreurs par une échelle linéaire peu lisible.
    """
    out.mkdir(parents=True,exist_ok=True)
    made=[]
    original=archived['prediction']
    time=test.date
    ref=original['temperature_humidity_interaction_SEIR'].to_numpy(float)
    last=test.cases.to_numpy(float)
    def save(name):made.append(_figure(out,name))
    # 01. Chronologie et différences de taille de l'épidémie.
    fig,ax=plt.subplots(figsize=(11,4.6))
    ax.plot(np.arange(34),train.cases.to_numpy(float),marker='.',label='2024 observé')
    ax.plot(np.arange(34),test.cases.to_numpy(float),marker='.',label='2025 observé')
    ax.set(title='Dengue à Rio : épidémies très différentes en 2024 et 2025',
           xlabel='Semaines après le début de janvier',ylabel='Cas rapportés/semaine')
    ax.legend();ax.grid(alpha=.22);save('01_observations_2024_vs_2025.png')
    # 02. Météo 2024/25, 2 graphiques individuels.
    for col,label,name in [('temperature_c','Température moyenne (°C)','02_temperature'),
                            ('humidity_pct','Humidité relative (%)','03_humidite')]:
        fig,ax=plt.subplots(figsize=(10.5,4))
        ax.plot(np.arange(34),train[col],label='2024')
        ax.plot(np.arange(34),test[col],label='2025')
        ax.set(title='Rio : '+label, xlabel='Semaine depuis janvier',ylabel=label)
        ax.legend();ax.grid(alpha=.2);save(name+'.png')
    # 04. Spectaculaire divergence sur axe log (une figure nécessaire).
    fig,ax=plt.subplots(figsize=(11,4.8))
    ax.plot(time,last,label='Cas observés',linewidth=2)
    ax.plot(time,original['constant_SEIR'],label='Ancien SEIR constant',ls='--')
    ax.plot(time,ref,label='Ancien SEIR T×H : échec',ls=':')
    ax.set_yscale('symlog',linthresh=20)
    ax.set(title='Validation conditionnelle 2025 : l’ancien modèle climatique diverge',
           xlabel='Semaines 2025',ylabel='Cas rapportés/semaine (échelle symlog)')
    ax.legend();ax.grid(alpha=.18);fig.autofmt_xdate();save('04_echec_ancien_modele_symlog.png')
    # 05. Exemple de la semaine du 16 mars ; beta(t) extrême.
    fig,ax=plt.subplots(figsize=(11,4.6))
    ax.plot(time,archived['original_beta_2025'],marker='o',ms=2,label='β du modèle climatique initial')
    ax.axhline(3.,ls='--',label='Seuil d’alerte exploratoire : β > 3 j⁻¹')
    ax.set_yscale('log')
    ax.set(title='Taux de transmission climatique extrapolé en 2025',
           xlabel='Semaines 2025',ylabel='β effectif (jour⁻¹, log)')
    ax.legend();ax.grid(alpha=.18);fig.autofmt_xdate();save('05_beta_excessif_ancien_modele.png')
    # 06. Distributions des variables (pas de fuite dans la normalisation).
    fig,ax=plt.subplots(figsize=(8,5))
    ax.scatter(train.temperature_c,train.humidity_pct,marker='o',label='2024 calibration')
    ax.scatter(test.temperature_c,test.humidity_pct,marker='x',label='2025 évaluation')
    ax.set(title='Couples température–humidité : décalage entre années',
           xlabel='Température moyenne (°C)',ylabel='Humidité relative (%)')
    ax.legend();ax.grid(alpha=.2);save('06_espace_meteo_2024_2025.png')
    # 07. 2024 inner CV only (no 2025 used).
    valid=cv_table.dropna(subset=['CV_RMSE_2024']).head(17).copy().iloc[::-1]
    labels=[f"{r.family} | retard {r.lag} sem. | ridge {r.ridge:g}" for r in valid.itertuples()]
    fig,ax=plt.subplots(figsize=(12,7))
    ax.barh(labels,valid['CV_RMSE_2024'])
    ax.set(title='Choix des modèles : validation interne exclusivement en 2024 (22/12 semaines)',
           xlabel='RMSE interne 2024 (cas/semaine)')
    ax.grid(axis='x',alpha=.2);save('07_classement_interne_2024.png')
    # 08. Ensembles de scores 2025 en échelle logarithmique.
    good=scores.dropna(subset=['RMSE']).sort_values('RMSE').copy()
    show=good.iloc[::-1]
    fig,ax=plt.subplots(figsize=(10,5.5))
    ax.barh(show['model'],show['RMSE'])
    ax.set_xscale('log')
    ax.set(title='Évaluation conditionnelle 2025 : nouveau classement exploratoire',
           xlabel='RMSE (cas/semaine ; axe logarithmique)')
    ax.grid(axis='x',alpha=.2);save('08_classement_rmse_2025.png')
    # 09. Vue détaillée des modèles dont le pic n'explose pas 10x.
    stable=[name for name,md in fitted.items()
            if not bool(scores.loc[scores.model==name,'flag_peak_gt10x_observed'].iloc[0])]
    stable=stable[:5]
    fig,ax=plt.subplots(figsize=(11.5,4.8))
    ax.plot(time,last,label='Observé',linewidth=2)
    for name in stable:
        ax.plot(time,fitted[name]['test_prediction'],label=name,alpha=.86)
    ax.set(title='2025 : prédictions non extrêmes (affichage, pas sélection)',
           xlabel='Semaines 2025',ylabel='Cas rapportés/semaine')
    ax.legend(fontsize=8);ax.grid(alpha=.18);fig.autofmt_xdate();save('09_previsions_conditionnelles_non_extremes.png')
    # 10. Tous les modèles : log pour rendre visibles les catastrophes.
    fig,ax=plt.subplots(figsize=(11,5))
    ax.plot(time,last,label='Observé',linewidth=2)
    for name,md in fitted.items():
        ax.plot(time,md['test_prediction'],label=name,alpha=.64)
    ax.set_yscale('symlog',linthresh=20)
    ax.set(title='2025 : toutes les reconstructions (échelle symlog)',
           xlabel='Semaines 2025',ylabel='Cas/semaine')
    ax.legend(fontsize=7,ncol=2);ax.grid(alpha=.15);fig.autofmt_xdate();save('10_tous_modeles_2025_symlog.png')
    # 11. Comparaison des courbes cumulées.
    fig,ax=plt.subplots(figsize=(11,4.6))
    ax.plot(time,np.cumsum(last),label='Cumul observé',linewidth=2)
    for name in stable[:4]:
        ax.plot(time,np.cumsum(fitted[name]['test_prediction']),label=name)
    ax.set(title='Cumul des cas durant la saison 2025',xlabel='Semaines 2025',
           ylabel='Cas cumulés (somme hebdomadaire)')
    ax.legend(fontsize=8);ax.grid(alpha=.15);fig.autofmt_xdate();save('11_cumul_2025.png')
    # 12. Résidus modèle de référence et 1 ou 2 autres.
    fig,ax=plt.subplots(figsize=(11,4.2))
    ax.axhline(0,linewidth=1)
    for name in stable[:4]:
        ax.plot(time[1:],fitted[name]['test_prediction'][1:]-last[1:],label=name)
    ax.set(title='Résidus 2025, première semaine (amorçage) exclue',
           xlabel='Semaines notées',ylabel='Prédit − observé (cas/semaine)')
    ax.legend(fontsize=8);ax.grid(alpha=.2);fig.autofmt_xdate();save('12_residus_2025.png')
    # 13. Corrélation observé vs prédit (non nécessairement bonne prédiction).
    fig,ax=plt.subplots(figsize=(6.8,5.8))
    obs=last[1:]
    for name in stable[:4]:
        ax.scatter(obs,fitted[name]['test_prediction'][1:],s=25,label=name,alpha=.7)
    lim=max(float(obs.max()),max((float(fitted[name]['test_prediction'][1:].max()) for name in stable[:4]),default=0))
    ax.plot([0,lim],[0,lim],ls='--',label='1:1 parfait')
    ax.set(title='Comparaison observé–simulé en 2025',
           xlabel='Observé (cas/semaine)',ylabel='Prédit (cas/semaine)')
    ax.legend(fontsize=7);ax.grid(alpha=.17);save('13_dispersion_pred_vs_obs.png')
    # 14. Taux beta des nouveaux modèles : valeurs à surveiller.
    fig,ax=plt.subplots(figsize=(11,4.5))
    for name,md in fitted.items():
        ax.plot(time,md['beta_2025'],label=name,alpha=.78)
    ax.axhline(3,ls='--',label='Seuil alerte exploratoire (3 j⁻¹)')
    ax.set_yscale('log')
    ax.set(title='β(t) effectif : variantes réajustées sur 2024',
           xlabel='Semaines 2025',ylabel='β effectif (jour⁻¹, log)')
    ax.legend(fontsize=7,ncol=2);ax.grid(alpha=.17);fig.autofmt_xdate();save('14_beta_nouveaux_modeles.png')
    # 15. Erreurs de timing et hauteur des pics.
    valid=scores.dropna(subset=['peak_date_error_weeks']).copy()
    fig,ax=plt.subplots(figsize=(10,5.6))
    for row in valid.itertuples():
        ax.scatter(row.peak_date_error_weeks,row.peak_height_error_pct,label=row.model,s=45)
    ax.axvline(0,ls='--');ax.axhline(0,ls='--')
    ax.set_yscale('symlog',linthresh=15)
    ax.set(title='Deux objectifs distincts : date et hauteur du pic 2025',
           xlabel='Décalage de date du pic (semaines)',
           ylabel='Erreur relative de hauteur (%) — symlog')
    ax.legend(fontsize=7,ncol=2);ax.grid(alpha=.18);save('15_pics_date_et_hauteur.png')
    # 16. Test de sensibilité (hypothèses, pas preuve causale).
    if len(sensitivity) and 'RMSE' in sensitivity:
        s=sensitivity.dropna(subset=['RMSE']).copy()
        labels=[f"{r.assumption} × {r.factor:.2f}" for r in s.itertuples()]
        fig,ax=plt.subplots(figsize=(10,5))
        ax.barh(labels,s['RMSE']);ax.set(title='Sensibilité de la RMSE 2025 aux hypothèses fixées',
                                        xlabel='RMSE (cas/semaine)')
        ax.grid(axis='x',alpha=.2);save('16_sensibilite_hypotheses.png')
    # 17. SEIR states of constant model; population conservation.
    const=fitted.get('SEIR constant')
    if const is not None:
        state=const['states_2025']; t=np.arange(len(state))
        fig,ax=plt.subplots(figsize=(11,4.5))
        for i,k in enumerate(['S','E','I','R']):
            ax.plot(t,state[:,i],label=k)
        ax.set(title='SEIR : stocks humains du modèle constant en 2025',
               xlabel='Borne hebdomadaire',ylabel='Personnes (effectifs)')
        ax.legend();ax.grid(alpha=.2);save('17_stocks_seir_2025.png')
        fig,ax=plt.subplots(figsize=(10,4))
        conservation=state[:,:4].sum(axis=1)-N_POP
        ax.plot(t,conservation)
        ax.set(title='Contrôle numérique : conservation S + E + I + R = N',
               xlabel='Borne hebdomadaire',ylabel='Erreur de conservation (personnes)')
        ax.grid(alpha=.2);save('18_conservation_population.png')
    # 19. Comparaison de simple baseline à 1 pas (plus d’information).
    naive=np.r_[np.nan,last[:-1]]
    fig,ax=plt.subplots(figsize=(11,4.4))
    ax.plot(time,last,label='Observations',linewidth=2)
    ax.plot(time,naive,label='Persistance y(t-1) ; utilise les cas 2025 précédents',ls='--')
    ax.set(title='Contrôle statistique un pas (horizon différent des SEIR)',
           xlabel='Semaines 2025',ylabel='Cas hebdomadaires')
    ax.legend();ax.grid(alpha=.2);fig.autofmt_xdate();save('19_persistance_un_pas.png')
    return made


def run_analysis(data_path:Path|str=PROJECT_ROOT/'data'/'rio_2023_2025_weekly.csv',
                 out_dir:Path|str=PROJECT_ROOT/'outputs'/'ANALYSE_2024_2025',
                 quick:bool=False,do_plots:bool=True)->dict:
    """Pipeline principal ; même source pour notebook et script.

    Ce pipeline est intentionnellement **sans réseau**, afin de fonctionner
    directement dans VS Code/Mac avec le CSV de Rio versionné dans le projet.
    """
    out=Path(out_dir);out.mkdir(parents=True,exist_ok=True)
    data_path=Path(data_path)
    data=load_data(data_path)
    train,test=split_years(data)
    archive_path=PROJECT_ROOT/'data'/'validation_2025_premier_essai.json'
    old_pred_path=PROJECT_ROOT/'data'/'validation_2025_premieres_predictions.csv'
    archived=audit_first_attempt(data,archive_path,old_pred_path)
    assumptions=BiologicalAssumptions()
    grid=candidate_specs(quick=quick)
    inner,picks=chronological_inner_validation(data,train,grid,assumptions)
    comparison,fit_models=evaluate_cross_year(data,train,test,picks,assumptions)
    if not fit_models:
        raise RuntimeError('Aucun modèle final valide.')
    # Sensibilité sur le modèle constant pour éviter d'attribuer une
    # interprétation biologique à des coefficients climatiques instables.
    sens=sensitivity_fixed_2025(test,fit_models['SEIR constant'],assumptions)
    inner.to_csv(out/'2024_selection_interne.csv',index=False)
    comparison.to_csv(out/'2025_modele_comparaison.csv',index=False)
    sens.to_csv(out/'2025_sensibilite_hypotheses.csv',index=False)
    timeline=pd.DataFrame({'date':test.date,'observed_2025':test.cases})
    for name,md in fit_models.items():
        timeline[name]=md['test_prediction']
    timeline.to_csv(out/'2025_predictions_comparison.csv',index=False)
    pd.DataFrame({'date':train.date,'observed_2024':train.cases}).to_csv(
        out/'2024_observations.csv',index=False)
    seen_hash=hashlib.sha256(data_path.read_bytes()).hexdigest()
    chosen_by_internal=inner.iloc[0]['family']
    archive_metrics={name:score for name,score in archived['metrics'].items()}
    naive_persistence=metrics(test.cases.iloc[1:],test.cases.iloc[:-1])
    note=(
        'Les nouvelles spécifications sont choisies par validation interne 2024, '
        'mais ont été étudiées après connaissance des résultats 2025 : '
        'comparaison 2025 EXPLORATOIRE/POST-HOC et conditionnelle, '
        'PAS une validation externe prospective indépendante.'
    )
    result={
        'project':'LBRTI2102 — dengue Rio de Janeiro 2024–2025',
        'data_provenance':{'source':'ZIP de résultats 2025 fourni par les étudiants ; '
                                  'casos, temp_med et rel_humid_med, Rio 3304557',
                           'file':str(data_path),'sha256':seen_hash,
                           'rows':len(data),
                           'first_date':str(data.date.min().date()),
                           'last_date':str(data.date.max().date()),
                           'rainfall_excluded':'historical rain quality uncertain'},
        'original_2025_audit':{
            'models':archive_metrics,
            'climate_peak_cases':archived['original_peak'],
            'climate_peak_date':archived['original_peak_date'],
            'max_climate_beta_day_inverse':archived['original_max_beta_value'],
            'max_climate_beta_date':archived['original_max_beta_date'],
            'stored_assumptions':archived['recorded']['fixed_assumptions'],
        },
        'year_comparison':{
            '2024_total':float(train.cases.sum()),'2025_total':float(test.cases.sum()),
            '2024_peak':float(train.cases.max()),'2025_peak':float(test.cases.max()),
            '2024_peak_date':str(train.date.iloc[int(train.cases.argmax())].date()),
            '2025_peak_date':str(test.date.iloc[int(test.cases.argmax())].date())},
        'model_protocol':{
            'calibration_window_2024':list(WINDOW_2024),
            'internal_selection_2024':'22 semaines calibration + 12 semaines validation',
            '2025_evaluation_window':list(WINDOW_2025),
            'validation_2025_weeks_scored':len(test)-1,
            'initialization':'Première semaine de chaque saison observée ; '
                             'non notée pour 2025',
            'weather':'rétrospective observée, non prédite',
            'lag_selection':'exclusivement 2024, après exploration antérieure',
            'assumptions':asdict(assumptions),
            'selection_family':str(chosen_by_internal),
            'number_of_internally_tested_specs':len(grid),
            'non_independence_notice':note},
        'conditional_models_2025':{},
        'persistence_one_step_not_comparable':naive_persistence,
        'recommendations':[
            'Ne pas utiliser les coefficients climatiques 2024 comme prévision 2025.',
            'Comparer les modèles sur une nouvelle période 2026 non encore utilisée.',
            'Contrôler sérotypes, immunité, fraction sensible initiale, déclaration et intervention.',
            'Tester précipitations corrigées de source vérifiable dans une analyse séparée.',
            'Envisager un modèle vectoriel SEIR-SEI si des données entomologiques existent.',
            'Signaler explicitement les échecs et les performances post-hoc.'
        ]}
    for name,obj in fit_models.items():
        row=comparison.loc[comparison.model==name].iloc[0]
        result['conditional_models_2025'][name]={
            'spec':asdict(obj['spec']),'fitted_2024_parameters':obj['parameters'],
            'normalization_2024':obj['normalizer'],
            'training_2024_rmse':float(row['2024_RMSE']),
            'conditional_2025':{key:float(row[key]) if not key.startswith('peak_date')
                                else int(row[key]) for key in (
                                    'RMSE','MAE','bias','peak_date_error_weeks',
                                    'peak_height_error_pct','total_error_pct',
                                    'predicted_total','observed_total')},
            'max_beta_2025':float(row['max_beta_2025_day_inverse']),
            'flag_extreme_beta_gt3':bool(row['flag_extreme_beta_gt3']),
            'flag_peak_gt10x_observed':bool(row['flag_peak_gt10x_observed']),
        }
    fig_files=[]
    if do_plots:
        fig_files=generate_figures(out,data,train,test,archived,inner,
                                   comparison,fit_models,sens)
    # Diagnostics post-hoc : varier S0 et rho, illustrer des retards ;
    # jamais de recalibration beta sur les observations 2025.
    diagnostics=run_consensus_diagnostics(out,train,test,
                                         fit_models['SEIR constant'],assumptions,
                                         make_plots=do_plots)
    fig_files.extend(diagnostics['figures'])
    result['consensus_diagnostics']=diagnostics['metadata']
    result['figure_files']=fig_files
    summary=out/'resultats_2024_2025.json'
    summary.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    (out/'README_RESULTATS.txt').write_text(
        'LBRTI2102 — Analyse de Rio 2024 et 2025\n'
        'Source : CSV filtré Rio extrait du ZIP fourni, sans météo simulée.\n'
        'IMPORTANT : '+note+'\n'
        'Pluie historique exclue. Les paramètres biologiques sont des scénarios.\n'
        'Scores 2025 sur 33 semaines, amorçage par première semaine 2025.\n'
        'En cas d’échec climatique, ne pas masquer les prévisions extrêmes.\n'
        'Les figures et tous les paramètres sont dans ce dossier.\n',
        encoding='utf-8')
    return {'summary':result,'selection_2024':inner,
            'comparison_2025':comparison,'sensitivity':sens,
            'models':fit_models,'archived':archived,
            'consensus_diagnostics':diagnostics,
            'train':train,'test':test,'figures':fig_files,'output_dir':out}


def main(argv: list[str]|None=None) -> int:
    p=argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--data',default=str(PROJECT_ROOT/'data'/'rio_2023_2025_weekly.csv'),
                   help='CSV hebdomadaire réel, Rio uniquement')
    p.add_argument('--out',default=str(PROJECT_ROOT/'outputs'/'ANALYSE_2024_2025'),
                   help='Dossier de sortie')
    p.add_argument('--quick',action='store_true',help='Grille rapide pour vérification')
    p.add_argument('--no-plots',action='store_true',help='Ne pas générer les figures')
    args=p.parse_args(argv)
    z=run_analysis(args.data,args.out,quick=args.quick,do_plots=not args.no_plots)
    print('\n== Résultats transmis et vérifiés ==')
    print('SEIR constant RMSE 2025 :',round(z['archived']['metrics']['constant_SEIR']['RMSE'],1))
    print('SEIR T×H RMSE 2025 :',round(z['archived']['metrics']['temperature_humidity_interaction_SEIR']['RMSE'],1))
    print('Pic ancien modèle climat :',round(z['archived']['original_peak']))
    print('β maximum ancien modèle :',round(z['archived']['original_max_beta_value'],2),'jour^-1')
    print('\n== Nouveaux modèles (post-hoc) ==')
    print(z['comparison_2025'][['model','lag','ridge','RMSE','peak_date_error_weeks']].to_string(index=False))
    print('\nFigures :',len(z['figures']))
    print('Dossier :',z['output_dir'])
    print('Conclusions : validation 2025 conditionnelle, résultats 2025 déjà consultés.')
    return 0

if __name__ == '__main__':
    raise SystemExit(main())