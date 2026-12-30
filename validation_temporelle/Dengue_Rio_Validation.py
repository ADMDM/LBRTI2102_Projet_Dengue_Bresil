"""LBRTI2102, dengue à Rio. Validation temporelle de 2010 à 2021, compléments 2022–2023 et développement 2024–2025.

Python 3.11+ avec numpy, scipy, pandas et matplotlib. Aucun accès au réseau.
Exécuter « python Dengue_Rio_Validation.py » pour tout recalculer.
--validation-only réutilise les paramètres gelés. --archive permet de contrôler le ZIP initial.
Le même code est réparti en cellules dans le notebook. Les fichiers de sortie
ne servent jamais d'entrées à la calibration. Les anciens essais sur les pluies
restent distincts des analyses à deux saisons.
"""
# %% setup
from __future__ import annotations

import argparse
import hashlib
import io
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace, asdict
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter

# Un instantané lisible permet aussi d'exécuter le fichier isolé hors connexion.
# Le CSV local doit reproduire les données intégrées. Un autre jeu exige --data et un --out séparé.
CSV_NAME = 'rio_2023_2025_weekly.csv'
SNAPSHOT = """epiweek,date,cases,temperature_c,humidity_pct
202338,2023-09-17,221,25.23474285714286,70.25174285714286
202339,2023-09-24,207,25.014914285714287,71.28325714285714
202340,2023-10-01,193,24.39737142857143,82.54388571428571
202341,2023-10-08,172,24.02615714285714,83.01981428571428
202342,2023-10-15,212,22.595971428571428,81.04838571428571
202343,2023-10-22,214,23.383914285714287,81.94152857142856
202344,2023-10-29,270,25.719014285714284,79.92967142857142
202345,2023-11-05,385,23.62277142857143,70.22704285714285
202346,2023-11-12,331,30.56425714285714,68.45221428571429
202347,2023-11-19,527,25.909742857142856,78.91355714285714
202348,2023-11-26,570,25.26831428571429,77.60625714285713
202349,2023-12-03,726,27.1073,79.29771428571429
202350,2023-12-10,974,24.894814285714286,76.11854285714286
202351,2023-12-17,922,26.296557142857143,74.32088571428572
202352,2023-12-24,994,27.067985714285715,71.21814285714285
202401,2023-12-31,1501,24.60238571428572,79.39187142857143
202402,2024-01-07,1767,27.9452,73.73595714285715
202403,2024-01-14,2267,28.914214285714284,76.02101428571429
202404,2024-01-21,3156,23.70865714285714,85.91151428571428
202405,2024-01-28,5196,25.682628571428573,82.2012
202406,2024-02-04,8046,26.66485714285714,78.88199999999999
202407,2024-02-11,12358,26.911771428571427,76.57447142857143
202408,2024-02-18,15067,26.2614,81.78032857142857
202409,2024-02-25,13305,26.96342857142857,80.61582857142857
202410,2024-03-03,11136,25.960757142857144,79.98467142857143
202411,2024-03-10,9430,26.50922857142857,79.31748571428571
202412,2024-03-17,7048,27.69235714285714,78.32951428571428
202413,2024-03-24,3830,23.586757142857145,88.3357
202414,2024-03-31,4033,24.40857142857143,82.94847142857144
202415,2024-04-07,3099,24.69147142857143,83.27947142857144
202416,2024-04-14,2336,24.146871428571423,75.86574285714286
202417,2024-04-21,1851,23.892714285714284,74.37358571428571
202418,2024-04-28,1843,26.42684285714285,72.29405714285714
202419,2024-05-05,1738,25.60868571428572,69.5772
202420,2024-05-12,1482,24.970971428571428,73.24275714285714
202421,2024-05-19,1152,23.74332857142857,77.83655714285715
202422,2024-05-26,695,20.35012857142857,80.38044285714285
202423,2024-06-02,781,20.8782,80.83392857142857
202424,2024-06-09,719,21.912485714285715,69.75977142857143
202425,2024-06-16,603,22.155414285714283,64.6792
202426,2024-06-23,481,23.122657142857143,72.04728571428572
202427,2024-06-30,410,20.574971428571427,78.66282857142858
202428,2024-07-07,309,20.90782857142857,87.11352857142857
202429,2024-07-14,293,19.95724285714285,83.72008571428572
202430,2024-07-21,231,19.883914285714287,75.50454285714285
202431,2024-07-28,261,20.621642857142856,77.2713857142857
202432,2024-08-04,198,22.44575714285714,70.64489999999999
202433,2024-08-11,171,19.004342857142856,70.94251428571428
202434,2024-08-18,189,23.050471428571427,68.61337142857143
202435,2024-08-25,153,18.82505714285714,74.85011428571428
202436,2024-09-01,144,22.41247142857143,79.84824285714285
202437,2024-09-08,172,26.026642857142857,58.90642857142858
202438,2024-09-15,164,22.771271428571428,73.94352857142857
202439,2024-09-22,171,26.023157142857144,65.70657142857144
202440,2024-09-29,149,23.7494,70.04725714285713
202441,2024-10-06,163,22.490042857142857,75.12932857142857
202442,2024-10-13,156,22.59018571428572,75.95581428571428
202443,2024-10-20,174,25.231557142857145,79.2517142857143
202444,2024-10-27,190,22.638214285714287,78.28911428571428
202445,2024-11-03,209,24.94348571428572,76.64108571428571
202446,2024-11-10,130,22.460414285714283,81.31790000000001
202447,2024-11-17,156,23.42218571428572,83.15957142857143
202448,2024-11-24,196,24.950714285714287,72.82481428571428
202449,2024-12-01,180,25.732542857142857,80.57924285714286
202450,2024-12-08,178,24.645685714285715,81.15325714285714
202451,2024-12-15,148,25.614957142857143,77.77091428571428
202452,2024-12-22,134,25.307685714285714,83.82282857142857
202501,2024-12-29,200,25.683742857142857,80.8134
202502,2025-01-05,245,24.445857142857143,81.06755714285714
202503,2025-01-12,234,24.71408571428572,77.86401428571428
202504,2025-01-19,314,29.046342857142857,70.77951428571428
202505,2025-01-26,429,26.234114285714288,84.62432857142858
202506,2025-02-02,500,28.135414285714287,72.19821428571429
202507,2025-02-09,628,27.978085714285715,68.74657142857143
202508,2025-02-16,586,29.34624285714285,63.0015
202509,2025-02-23,398,28.04891428571429,66.04157142857143
202510,2025-03-02,359,27.11427142857143,68.76632857142857
202511,2025-03-09,414,27.016528571428573,74.5026
202512,2025-03-16,436,24.8333,79.04641428571429
202513,2025-03-23,346,25.662000000000003,76.86364285714285
202514,2025-03-30,325,26.169271428571427,77.39328571428571
202515,2025-04-06,327,22.78652857142857,79.51971428571429
202516,2025-04-13,257,23.73048571428572,82.81338571428572
202517,2025-04-20,308,22.50034285714285,83.84870000000001
202518,2025-04-27,314,21.91344285714285,78.9442142857143
202519,2025-05-04,392,22.68658571428572,76.5441
202520,2025-05-11,343,20.867014285714284,79.42605714285715
202521,2025-05-18,334,21.68447142857143,76.7427857142857
202522,2025-05-25,296,21.28294285714286,76.04212857142856
202523,2025-06-01,252,21.68472857142857,79.83087142857143
202524,2025-06-08,175,18.82422857142857,78.76727142857143
202525,2025-06-15,145,20.05057142857143,70.82627142857143
202526,2025-06-22,140,20.414114285714284,75.2513857142857
202527,2025-06-29,114,19.2532,81.63872857142857
202528,2025-07-06,119,18.196428571428573,79.72542857142857
202529,2025-07-13,104,18.70047142857143,76.44777142857143
202530,2025-07-20,95,19.362285714285715,81.13994285714286
202531,2025-07-27,70,18.828214285714285,68.47195714285714
202532,2025-08-03,85,19.75687142857143,77.30145714285713
202533,2025-08-10,91,17.78747142857143,76.4672
202534,2025-08-17,90,21.82832857142857,67.66988571428571
202535,2025-08-24,68,21.91341428571429,76.22251428571428
202536,2025-08-31,63,21.41752857142857,71.3188
202537,2025-09-07,92,21.0204,74.98388571428572
202538,2025-09-14,75,22.08394285714286,73.90092857142858
202539,2025-09-21,68,21.93632857142857,67.33919999999999
"""
BASE = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
WINDOWS = [('2024-01-07', '2024-08-25'), ('2025-01-05', '2025-08-24')]
CUT = 22

# %% data
def load_data(path=None):
    """Lire les 106 dimanches et vérifier aussi les identifiants de semaines."""
    path = Path(path) if path is not None else None
    content = path.read_text(encoding='utf-8-sig') if path is not None else SNAPSHOT
    d = pd.read_csv(io.StringIO(content), parse_dates=['date'])
    numeric = ['epiweek', 'cases', 'temperature_c', 'humidity_pct']
    d = d[['date', *numeric]].sort_values('date').reset_index(drop=True)
    dates = pd.date_range('2023-09-17', '2025-09-21', freq='W-SUN')
    if not d.date.equals(pd.Series(dates)):
        raise ValueError('Dates non conformes, doublon ou semaine manquante.')
    if not np.isfinite(d[numeric].to_numpy(dtype=float)).all():
        raise ValueError('Valeur non finie ou manquante.')
    if not d.humidity_pct.between(0, 100).all() or (d.cases < 0).any() or (d.cases % 1 != 0).any():
        raise ValueError('Cas ou humidité hors domaine.')
    # La semaine brésilienne débute le dimanche.
    # Le mercredi (jour 4) fixe son année. Le 4 janvier appartient à la semaine 1.
    year = (d.date + pd.Timedelta(days=3)).dt.year
    jan4 = pd.to_datetime(year.astype(str) + '-01-04')
    sunday = jan4 - pd.to_timedelta((jan4.dt.weekday + 1) % 7, unit='D')
    expected = year * 100 + (d.date - sunday).dt.days // 7 + 1
    if not np.array_equal(expected, d.epiweek):
        raise ValueError('Une date ne correspond pas au code épidémiologique.')
    d.attrs['sha256'] = hashlib.sha256(content.rstrip().encode()).hexdigest()
    d.attrs['source'] = path.name if path else 'snapshot'
    return d


def reference_data():
    """Un CSV local modifié doit être demandé explicitement, hors du test historique."""
    path = BASE/'data'/CSV_NAME
    ref = load_data()
    if not path.is_file():
        return ref
    local = load_data(path)
    if not local.equals(ref):
        raise ValueError('Le CSV local diffère de la référence. Utiliser --data et un autre --out pour une exploration.')
    return local


def split(d):
    """Les deux fenêtres commencent en semaine épidémiologique 02, pas 01."""
    a, b = [d.loc[d.date.between(lo, hi)].reset_index(drop=True) for lo, hi in WINDOWS]
    if len(a) != 34 or len(b) != 34:
        raise ValueError('Il faut 34 semaines par année.')
    return a, b


# %% model
@dataclass(frozen=True)
class Assumptions:
    """N en personnes, sigma et gamma par jour. rho et s0 sans unité."""
    N: float = 6_729_894.
    sigma: float = .2
    gamma: float = .2
    rho: float = .40
    s0: float = .20

    def initial(self, first):
        """État au début de la première semaine de la fenêtre, reconstruit avec son total observé."""
        if not (0 < self.rho <= 1 and 0 < self.s0 <= 1 and min(self.N, self.sigma, self.gamma) > 0):
            raise ValueError('Hypothèses invalides.')
        if not np.isfinite(first) or first < 0:
            raise ValueError('Valeur initiale invalide.')
        seed = max(10., first / self.rho)
        s = self.s0 * self.N
        state = np.array([s, seed, seed, self.N-s-2*seed, 0.])
        if not np.isfinite(state).all() or state.min() < 0:
            raise ValueError('Compartiments initiaux incompatibles.')
        return state


def rhs(t, state, beta, a):
    """Entrées moins sorties en personnes par jour. C compte les passages E vers I."""
    s, e, i, r, c = state
    infection = beta*s*i/a.N
    progression = a.sigma*e
    removal = a.gamma*i
    return [-infection, infection-progression, progression-removal, removal, progression]


def simulate(beta, first, a=Assumptions(), *, tight=False, legacy=False):
    """Résoudre chaque semaine avec un taux fixe et redémarrer à sa frontière.

    Les états ont n+1 lignes, les incidences n lignes. Un deuxième calcul plus
    précis sert à vérifier les trajectoires à paramètres strictement identiques.
    """
    beta = np.asarray(beta, float)
    if beta.ndim != 1 or not beta.size or not np.isfinite(beta).all() or min(beta) <= 0:
        raise ValueError('Taux invalides.')
    x = np.empty((len(beta)+1, 5))
    x[0] = a.initial(first)
    rtol, atol = (1e-7, 1e-7) if legacy else (2e-7, 1e-6)
    if tight:
        rtol, atol = 1e-10, 1e-9
    for k, rate in enumerate(beta):
        sol = solve_ivp(rhs, (0., 7.), x[k], args=(float(rate), a), method='RK45',
                        rtol=rtol, atol=atol, max_step=.25 if tight else 1., t_eval=[7.])
        if not sol.success:
            raise RuntimeError(sol.message)
        x[k+1] = sol.y[:, -1]
    obs = a.rho*np.diff(x[:, 4])
    mass_error = np.max(abs(x[:, :4].sum(axis=1)-a.N))
    if (not np.isfinite(x).all() or mass_error > 1e-3 or x.min() < -1e-5
            or obs.min() < -1e-5):
        raise ArithmeticError('Bilan, compteur ou positivité hors tolérance.')
    return obs, x


# %% features
@dataclass(frozen=True)
class Model:
    name: str
    terms: tuple[str, ...] = ()
    lag: int = 0
    ridge: float = 0.
    bound: float = .45


def grid(quick=False):
    """Deux grilles historiques distinctes. Elles partagent 18 configurations."""
    lags = (0, 4) if quick else (0, 2, 4)
    out = [Model('Constant'), Model('Trend', ('time',), ridge=5.)]
    for lag in lags:
        for name, terms in [('T', ('T',)), ('H', ('H',)), ('T+H', ('T','H')),
                            ('Interaction', ('T','H','TH')), ('Quadratic', ('T','H','T2'))]:
            out.append(Model(name, terms, lag))
        for penalty in ((25.,) if quick else (10., 50.)):
            out.append(Model('Ridge', ('T','H','TH'), lag, penalty, .30))
        out += [Model('G', ('G',), lag, 10.),
                Model('G+B', ('G','B'), lag, 25.),
                Model('G+B+GB', ('G','B','GB'), lag, 50., .30)]
    return out


def design(d, ref, target, model, optimum=28., width=6., span=8.):
    """Construire X pour la référence puis la cible, avec moments de référence seuls.

    Décaler AVANT le découpage permet d'utiliser la météo de décembre. G est
    une courbe en cloche et B une fonction saturante de l'humidité. La tendance
    repart de zéro pour une nouvelle saison. La standardisation utilise ddof=0.
    """
    if model.lag < 0 or width <= 0 or span <= 0:
        raise ValueError('Retard négatif ou échelle non positive.')
    dates = pd.concat([ref.date, target.date], ignore_index=True)
    w = d.set_index('date')[['temperature_c','humidity_pct']].shift(model.lag).reindex(dates)
    if w.isna().any().any():
        raise ValueError('Historique météo incomplet.')
    t, h = w.to_numpy(float).T
    n = len(ref)
    start = n if ref.date.iloc[0].year == target.date.iloc[0].year else 0
    time = np.r_[np.arange(n), np.arange(start, start+len(target))].astype(float)
    moments = {}
    def z(x, name):
        mean, sd = float(x[:n].mean()), float(x[:n].std())
        if sd < 1e-9:
            raise ValueError('Variation insuffisante de '+name)
        moments[name] = [mean, sd]
        return (x-mean)/sd

    def center(x, name):
        moments[name] = float(x[:n].mean())
        return x-moments[name]

    zt, zh = z(t, 'T'), z(h, 'H')
    g = center(np.exp(-.5*((t-optimum)/width)**2), 'mean_G')
    b = center(np.tanh((h-moments['H'][0])/span), 'mean_B')
    terms = {'T':zt, 'H':zh, 'TH':zt*zh, 'T2':center(zt**2, 'mean_T2'),
             'time':z(time, 'time'), 'G':g, 'B':b, 'GB':center(g*b, 'mean_GB')}
    x = np.column_stack([terms[k] for k in model.terms]) if model.terms else np.empty((len(w),0))
    return x, moments


class Extrapolation(ValueError):
    """Arrêt explicite du protocole principal. La valeur n'est jamais écrêtée."""


def transmission(p, x, legacy=False):
    """p[0] = log(beta de base). Le seuil de 8 est une règle numérique du projet."""
    eta = x @ p[1:]
    if legacy:
        if np.max(abs(eta)) > 18:
            raise Extrapolation('Exposant historique hors plage.')
        return np.exp(p[0])*np.exp(eta)
    total = p[0]+eta
    if not np.isfinite(total).all() or np.max(abs(total)) > 30:
        raise Extrapolation('Exposant hors plage.')
    beta = np.exp(total)
    if beta.max() > 8.:
        raise Extrapolation(f'max beta = {beta.max():.6f} > 8 par jour')
    return beta


# %% evaluation
def scores(y, pred):
    """Unités des trois premières mesures en cas/semaine. Biais = simulé moins observé."""
    y, pred = np.asarray(y,float), np.asarray(pred,float)
    if y.ndim != 1 or y.shape != pred.shape or not len(y) or not np.isfinite([y,pred]).all():
        raise ValueError('Séries incompatibles ou incomplètes.')
    diff = pred-y
    plateau = np.count_nonzero(pred == pred.max()) > 1
    return dict(n=len(y), RMSE=float(np.sqrt(np.mean(diff**2))), MAE=float(np.mean(abs(diff))),
                bias=float(diff.mean()), total_obs=float(y.sum()), total_sim=float(pred.sum()),
                total_pct=float(100*diff.sum()/y.sum()) if y.sum() else np.nan,
                maximum=float(pred.max()), peak_shift=np.nan if plateau or np.count_nonzero(y == y.max()) != 1 else int(pred.argmax()-y.argmax()),
                edge=bool(not plateau and pred.argmax() in (0,len(y)-1)))


def fit(y, x, model, a, *, legacy=False, exclude_seed=False):
    """Estimer les paramètres sur le seul bloc reçu, par moindres carrés bornés.

    La pénalité vaut n*lambda*||theta||². Le paramètre de base n'est pas pénalisé.
    Une approche par plusieurs départs réduit la dépendance au point de départ.
    """
    y = np.asarray(y,float)
    if x.shape != (len(y),len(model.terms)):
        raise ValueError('Matrice incompatible avec le modèle.')
    k = x.shape[1]
    low = np.r_[np.log(.01), [0. if f=='G' else -model.bound for f in model.terms]]
    high = np.r_[np.log(3.), np.full(k,model.bound)]
    first_resid = int(exclude_seed)
    n = len(y)-first_resid
    def residual(p):
        try:
            mu, _ = simulate(transmission(p,x,legacy),y[0],a,legacy=legacy)
        except (Extrapolation, ArithmeticError, RuntimeError):
            return np.full(n+(k if model.ridge else 0),1e4)
        res = (np.sqrt(np.maximum(mu,0)+1)-np.sqrt(y+1))[first_resid:]
        if model.ridge:
            res = np.r_[res, np.sqrt(n*model.ridge)*p[1:]]
        return res

    starts = (.25,.60,1.) if legacy else (.30,.70)
    opts = dict(max_nfev=150) if legacy else dict(max_nfev=70 if len(y)==CUT else 115,
                                                  ftol=2e-5,xtol=2e-5,gtol=2e-5)
    solutions = []
    for initial in starts:
        p0 = np.r_[np.log(initial), [.01 if f=='G' else 0. for f in model.terms]]
        result = least_squares(residual,p0,bounds=(low,high),**opts)
        if result.success and np.isfinite(result.cost) and result.cost < 1e7:
            solutions.append(result)
    if not solutions:
        raise RuntimeError('Aucun ajustement convergé.')
    best = min(solutions,key=lambda sol:sol.cost)
    return best.x, float(2*best.cost)


def experiment(task):
    """Une calibration et sa simulation. 2024 continue au jour 154, 2025 redémarre."""
    d, m, stage, a = task
    train, test = split(d)
    inner, old = stage == 'inner', stage == 'legacy'
    ref, target = (train.iloc[:CUT],train.iloc[CUT:]) if inner else (train,test)
    n = len(ref)
    x, moments = design(d,ref,target,m)
    row = dict(model=m.name,lag=m.lag,ridge=m.ridge,bound=m.bound,k=len(m.terms)+1,
               stage=stage,status='ok')
    info = {'moments':moments,'terms':list(m.terms)}
    try:
        p, objective = fit(ref.cases,x[:n],m,a,legacy=old)
        rate = transmission(p,x[:n],old)
        pred, state = simulate(rate,ref.cases.iloc[0],a,legacy=old)
        info.update(params=p.tolist(), objective=objective)
        row.update(train_rmse=scores(ref.cases,pred)['RMSE'],beta0=np.exp(p[0]),
                   max_beta=float(np.exp(p[0]+x[n:]@p[1:]).max()))
        rate_target = transmission(p,x[n:],old)
        if inner:
            est, states = simulate(np.r_[rate,rate_target],ref.cases.iloc[0],a)
            val = est[n:]
            row.update(scores(target.cases,val))
        else:
            val, states = simulate(rate_target,target.cases.iloc[0],a,legacy=old)
            row.update(scores(target.cases.iloc[1:],val[1:]))
        return row,info,(pred,val,rate,rate_target,states)
    except (Extrapolation,RuntimeError,ArithmeticError) as err:
        row['status'] = str(err)
        row['RMSE'] = np.nan
        return row,info,None


def evaluate(d, a=Assumptions(), jobs=1):
    """Rejouer les deux grilles sans recalibrer deux fois une option commune."""
    options = {'quick':grid(True),'full':grid(False)}
    candidates = list(dict.fromkeys(options['quick']+options['full']))
    pool = ProcessPoolExecutor(max_workers=jobs) if jobs > 1 else None
    def batch(models,stage):
        tasks = [(d,m,stage,a) for m in models]
        return dict(zip(models,pool.map(experiment,tasks) if pool else map(experiment,tasks)))
    try:
        inner = batch(candidates,'inner')
        picks = {}
        for tag,group in options.items():
            ordered = sorted([m for m in group if inner[m][0]['status']=='ok'],
                             key=lambda m:inner[m][0]['RMSE'])
            choices = {}
            for m in ordered:
                choices.setdefault(m.name,m)
            picks[tag] = list(choices.values())
        transfer = batch(list(dict.fromkeys(picks['quick']+picks['full'])),'transfer')
        legacy = batch([Model('Old constant',bound=1.2),
                        Model('Old interaction',('T','H','TH'),4,0.,1.2)],'legacy')
    finally:
        if pool is not None:
            pool.shutdown()
    tables = {}
    for key, source, sets in [('selection',inner,options),('transfer',transfer,picks)]:
        for tag, specs in sets.items():
            rows = [dict(source[m][0],selected=m in picks[tag]) for m in specs]
            tables[key+'_'+tag] = pd.DataFrame(rows).sort_values('RMSE').reset_index(drop=True)
    tables['legacy_transfer'] = pd.DataFrame([x[0] for x in legacy.values()])
    selected = {m.name:(m,transfer[m]) for m in picks['full'] if transfer[m][2] is not None}
    return tables,inner,transfer,legacy,selected


# %% diagnostics
def diagnostics(d, result, a=Assumptions()):
    """Comparer les horizons, décrire les résidus et tester les hypothèses du cours."""
    tables, inner, transfer, legacy, selected = result
    train, test = split(d)
    y = test.cases.to_numpy(float)
    ref = train.cases.to_numpy(float)
    n = len(y)
    p24 = train[['date','epiweek','cases']].copy()
    p25 = test[['date','epiweek','cases']].copy()
    p25['scored'] = np.arange(n) > 0
    p24['late'] = np.arange(n) >= CUT
    all_final = {**selected, **{m.name:(m,v) for m,v in legacy.items()}}
    for name,(m,entry) in all_final.items():
        fit24, pred, rate24, rate25, states = entry[2]
        p24[name] = fit24
        p25[name] = pred
        if name in ('Constant','G+B','Old interaction'):
            p25['beta_'+name] = rate25
    for m,(row,_,paths) in inner.items():
        if paths is not None and m in grid(False) and row['model'] in ('Interaction','G+B','Constant'):
            p24[f'from22_{m.name}_lag{m.lag}'] = np.r_[paths[0],paths[1]]

    # Changer uniquement la séquence météo de 2025 sans toucher aux paramètres.
    m, entry = selected['G+B']
    p = np.array(entry[1]['params'])
    pred, bounded, beta24, beta25, states = entry[2]
    base = selected['Constant'][1][2][1]
    controls = {
        'Constant':base[1:],
        'G+B':bounded[1:],
        'Frozen first count':np.full(n-1,y[0]),
        'Scaled 2024 cases':ref[1:] * y[0] / ref[0],
        '2024 weather replay':simulate(beta24,y[0],a)[0][1:],
        'Zero centred effects':simulate(np.full(n,np.exp(p[0])),y[0],a)[0][1:],
        'One week persistence':y[:-1],
    }
    bench = []
    for key, arr in controls.items():
        if key not in ('Constant','G+B'):
            p25[key] = np.r_[np.nan,arr]
        bench.append(dict(model=key,updates=key=='One week persistence',**scores(y[1:],arr)))
    tables['benchmarks'] = pd.DataFrame(bench)
    tables['weekly_2024'], tables['weekly_2025'] = p24,p25
    tables['bounded_states'] = pd.DataFrame(states,columns=['S','E','I','R','C'])
    tables['bounded_states'].insert(0,'day',7*np.arange(n+1))

    # Différencier un décalage calendaire d'une sous-estimation de l'amplitude.
    by_period = []
    for section,sl in [('12 Jan – 30 Mar',slice(1,13)),('6 Apr – 24 Aug',slice(13,None))]:
        for name,arr in [('Constant',base),('G+B',bounded)]:
            by_period.append(dict(window=section,model=name,**scores(y[sl],arr[sl])))
    tables['periods'] = pd.DataFrame(by_period)
    tests, grid_s, delay, checks = [],[],[],[]
    for name in ['Constant','G+B']:
        _, val = selected[name]
        rate = val[2][3]
        for field,values in {'sigma':(.16,.24),'gamma':(.16,.24),
                             'rho':(.32,.48),'s0':(.15,.20,.25)}.items():
            for value in values:
                changed = replace(a,**{field:value})
                est = simulate(rate,y[0],changed)[0]
                tests.append(dict(model=name,parameter=field,value=value,**scores(y[1:],est[1:])))
        for s in (.05,.10,.20,.30,.40):
            for rho in (.2,.4,.6):
                est = simulate(rate,y[0],replace(a,s0=s,rho=rho))[0]
                grid_s.append(dict(model=name,s0=s,rho=rho,**scores(y[1:],est[1:])))
        for weights in [(1.,),(.65,.35),(.4,.4,.2)]:
            # Toutes les convolutions ont besoin d'au plus deux semaines d'historique.
            lagged = np.convolve(val[2][1],weights)[:n]
            delay.append(dict(model=name,weights=str(weights),**scores(y[2:],lagged[2:])))
        for year,case,ind in [(2024,ref,0),(2025,y,1)]:
            rates = val[2][ind+2]
            original, xx = simulate(rates,case[0],a)
            precise = simulate(rates,case[0],a,tight=True)[0]
            checks.append(dict(model=name,year=year,
                               mass_error=np.max(abs(xx[:,:4].sum(axis=1)-a.N)),
                               min_SEIR=xx[:,:4].min(),min_delta_C=np.diff(xx[:,4]).min(),
                               max_case_change=np.max(abs(precise-original))))
    tables['sensitivity'],tables['s0_rho'] = pd.DataFrame(tests),pd.DataFrame(grid_s)
    tables['delay'],tables['numerics'] = pd.DataFrame(delay),pd.DataFrame(checks)
    # Sensibilité de la forme choisie et de la semaine utilisée comme amorce.
    options = [('Main',.45,False,28.,6.,8.), ('Bound 0.30',.30,False,28.,6.,8.),
               ('Bound 0.60',.60,False,28.,6.,8.),('Omit first residual',.45,True,28.,6.,8.),
               ('Centre 27',.45,False,27.,6.,8.),('Centre 29',.45,False,29.,6.,8.),
               ('Width 5',.45,False,28.,5.,8.),('Width 7',.45,False,28.,7.,8.),
               ('RH scale 6',.45,False,28.,6.,6.),('RH scale 10',.45,False,28.,6.,10.)]
    alt = []
    for label,bound,omit,opt,width,span in options:
        other = replace(m,bound=bound)
        x, _ = design(d,train,test,other,opt,width,span)
        coeff = p if label=='Main' else fit(ref,x[:n],other,a,exclude_seed=omit)[0]
        if label == 'Main':
            np.testing.assert_allclose(x[n:]@coeff[1:]+coeff[0],np.log(beta25))
        rate = transmission(coeff,x[n:])
        mu = simulate(rate,y[0],a)[0]
        alt.append(dict(scenario=label,bound=bound,centre=opt,width=width,rh_scale=span,
                        omit_first=omit,beta0=np.exp(coeff[0]),theta_G=coeff[1],
                        theta_B=coeff[2],**scores(y[1:],mu[1:])))
    tables['functional_sensitivity'] = pd.DataFrame(alt)

    # Une invariance exacte en effectifs. Si le plancher 10 est inactif, doubler
    # rho et diviser S0,E0,I0 et C par deux en doublant beta laisse rho*dC inchangé.
    twin = replace(a,s0=a.s0/2,rho=2*a.rho)
    if twin.rho <= 1 and min(y[0],ref[0])/twin.rho >= 10:
        records = []
        for yr,b,counts,mu in [(2024,beta24,ref,pred),(2025,beta25,y,bounded)]:
            yy, _ = simulate(2*b,counts[0],twin,tight=True)
            correct = simulate(b,counts[0],a,tight=True)[0]
            records.append(dict(year=yr,base_s0=a.s0,twin_s0=twin.s0,base_rho=a.rho,
                                twin_rho=twin.rho,base_beta0=np.exp(p[0]),twin_beta0=2*np.exp(p[0]),
                                max_abs_delta=np.max(np.abs(correct-yy))))
        tables['invariance'] = pd.DataFrame(records)
    return tables


# %% figures
INK, TEAL, ORANGE, GRAY = '#112F44','#007B72','#BB5128','#51697A'


def figures(d,tables,out):
    """Tracer des données agrégées, sans courbes lissées ni axes doubles."""
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.left':False,'axes.edgecolor':'#C3CED5',
                         'text.color':INK,'axes.labelcolor':INK,'xtick.color':GRAY,
                         'ytick.color':GRAY,'legend.frameon':False,'axes.titleweight':'bold',
                         'axes.titlelocation':'left','axes.labelsize':10,'axes.titlesize':11,
                         'axes.axisbelow':True,'figure.facecolor':'white','pdf.fonttype':42})
    train,test = split(d)
    p24,p25 = tables['weekly_2024'],tables['weekly_2025']
    def format_axis(ax):
        ax.grid(axis='y',color='#DBE5EB',lw=.7)
        ax.tick_params(length=0,pad=5)
        ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    def weeks(ax,first=2):
        format_axis(ax)
        ax.set_xticks([first,6,10,14,18,22,26,30,35])
        ax.set_xlim(first,35)
        ax.set_xlabel('Epidemiological week')
        ax.set_ylim(bottom=0)
    def save(fig,name):
        fig.savefig(out/(name+'.png'),dpi=185,bbox_inches='tight',pad_inches=.08)
        fig.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.08,
                    metadata={'CreationDate':None,'ModDate':None})
        plt.close(fig)
    x = np.arange(2,36)
    fig,axes = plt.subplots(1,2,figsize=(10,2.95),layout='constrained')
    for ax,year,df,c in zip(axes,[2024,2025],[train,test],[INK,TEAL]):
        ax.plot(x,df.cases,color=c,lw=2.3)
        idx = df.cases.argmax()
        ax.scatter(x[idx],df.cases.max(),s=35,color=c)
        ax.annotate(f'{df.cases.max():,}   {df.date.iloc[idx]:%d %b}',(x[idx],df.cases.max()),
                    xytext=(12,-3),textcoords='offset points',color=c,weight='bold')
        ax.set_title(f'{year}    {df.cases.sum():,} cases in 34 weeks',color=INK)
        ax.set_ylabel('Probable cases / week')
        ax.set_ylim(0,df.cases.max()*1.16)
        weeks(ax)
    save(fig,'01_observations')

    fig,ax = plt.subplots(figsize=(9.5,3.55),layout='constrained')
    ax.axvspan(23.5,35,color='#EDF4F7')
    ax.plot(x,p24.cases,'o-',color=INK,ms=3.9,lw=2,label='Observed')
    for col,name,color,style in [('from22_Interaction_lag4','Interaction, lag 4',TEAL,'-'),
                                ('from22_G+B_lag0','Bounded weather',ORANGE,'--'),
                                ('from22_Constant_lag0','Constant rate',GRAY,':')]:
        ax.plot(x,p24[col],style,lw=2.1,label=name,color=color)
    ax.text(24.2,11000,'12 weeks for\ncomparison',color=GRAY,fontsize=11)
    ax.set_ylabel('Cases / week')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=4,fontsize=9.5)
    weeks(ax)
    save(fig,'02_selection')

    fig,ax = plt.subplots(figsize=(9.5,3.75),layout='constrained')
    for col,label,c,ls in [('cases','Observed',INK,'-'),('G+B','Bounded weather',TEAL,'-'),
                           ('Constant','Constant rate',ORANGE,'--'),
                           ('Frozen first count','Fixed at 245',GRAY,':')]:
        ax.plot(x[1:],p25[col].iloc[1:],ls,color=c,lw=2.1,marker='o' if col=='cases' else None,
                markersize=4,label=label)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=4)
    ax.set_ylim(0,715)
    ax.annotate('628 on 9 Feb',(7,628),xytext=(12,3),textcoords='offset points',weight='bold')
    ax.set_ylabel('Cases / week')
    weeks(ax,3)
    save(fig,'03_transfer')

    fig,axes = plt.subplots(1,2,figsize=(10,3.25),layout='constrained')
    for ax,name,ttl,c in zip(axes,['Constant','G+B'],['Constant rate','Bounded weather'],[ORANGE,TEAL]):
        frame = tables['sensitivity']
        f = frame[(frame.model==name)&(frame.parameter=='s0')]
        heights = f.RMSE.to_numpy()
        ax.scatter([0,1,2],heights,color=c,s=62,zorder=3)
        ax.set_xticks([0,1,2],['15%','20%','25%'])
        ax.set_xlim(-.48,2.48)
        ax.set_yscale('log')
        ax.set_ylim(50,5e4)
        ax.set_yticks([100,1000,10000])
        ax.set_xlabel('Initial susceptible fraction')
        ax.set_title(ttl)
        ax.set_ylabel('RMSE (cases/week, log scale)')
        format_axis(ax)
        for i,h in enumerate(heights):
            ax.text(i,h*1.25,f'{h:,.1f}',ha='center',weight='bold')
    save(fig,'04_sensitivity')

    fig,ax = plt.subplots(figsize=(9.5,3.15),layout='constrained')
    for name,txt,c,ls in [('G+B','Bounded weather',TEAL,'-'),
                          ('Old interaction','Earlier interaction',ORANGE,'--')]:
        ax.semilogy(x,p25['beta_'+name],ls,color=c,lw=2,label=txt)
    ax.set_ylim(.04,120)
    ax.set_xticks([2,6,10,14,18,22,26,30,35])
    ax.set_yticks([.1,1,10,100],['0.1','1','10','100'])
    ax.grid(axis='y',color='#DBE5EB',lw=.7)
    ax.set_ylabel('Effective rate (1/day, log scale)')
    ax.set_xlabel('Epidemiological week of 2025')
    ax.annotate('61.26 on 16 Mar',(12,61.26),xytext=(12,-4),textcoords='offset points',
                weight='bold',color=ORANGE)
    ax.legend(loc='upper right',ncol=1)
    save(fig,'05_extrapolation')

    fig,axes = plt.subplots(1,2,figsize=(10,3),layout='constrained')
    for ax,col,unit,title in zip(axes,['temperature_c','humidity_pct'],['°C','%'],
                                ['Mean temperature','Mean relative humidity']):
        for yr,v,c,ls in [('2024',train,INK,'-'),('2025',test,TEAL,'--')]:
            ax.plot(x,v[col],ls,color=c,lw=1.8,label=yr)
        ax.set_title(title+' ('+unit+')')
        ax.set_xticks([2,6,10,14,18,22,26,30,35])
        ax.set_xlabel('Epidemiological week')
        ax.legend(ncol=2,fontsize=9,loc='lower left')
        ax.margins(y=.29)
        format_axis(ax)
    save(fig,'06_weather')


# %% run
def run(data=None, out='outputs', jobs=1):
    """Relancer sans cache et exporter toutes les séries utiles à la vérification."""
    d = reference_data() if data is None else load_data(data)
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    a = Assumptions()
    result = evaluate(d,a,jobs)
    tables = diagnostics(d,result,a)
    for name,frame in tables.items():
        frame.to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
    log = dict(data=d.attrs, rows=len(d), windows=WINDOWS, assumptions=asdict(a),
               cut=CUT, python=platform.python_version(), numpy=np.__version__,
               scipy=scipy.__version__, pandas=pd.__version__, matplotlib=matplotlib.__version__,
               fits=[])
    for objects in result[1:4]:
        for m,(row,info,paths) in objects.items():
            log['fits'].append(dict(stage=row['stage'],model=asdict(m),status=row['status'],**info))
    (out/'fits.json').write_text(json.dumps(log,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    figures(d,tables,out/'figures')
    return tables


def check(tables=None):
    """Contrôles explicites, y compris normalisation sans fuite et résultats de référence."""
    d = load_data()
    a,b = split(d)
    checks = []
    def verify(condition,label):
        if not condition:
            raise AssertionError(label)
        checks.append(label)
    verify(len(d)==106 and len(a)==len(b)==34,'coverage')
    verify((a.cases.sum(),b.cases.sum(),b.cases[1:].sum())==(115634,9333,9088),'totals')
    verify((a.cases.max(),b.cases.max())==(15067,628),'maxima')
    verify(len(grid(True))==20 and len(grid())==32 and len(set(grid()+grid(True)))==34,'grids')
    cfg = Assumptions()
    verify(np.allclose(cfg.initial(245)[1:3],612.5),'seed')
    verify(abs(sum(rhs(0,cfg.initial(245),1.,cfg)[:4]))<1e-10,'mass derivative')
    mu,x = simulate([1.0]*6,245)
    verify(np.allclose(x[:,:4].sum(axis=1),cfg.N,atol=1e-4,rtol=0),'mass')
    verify((x>=0).all() and (mu>=0).all(),'positivity')
    verify(np.allclose(mu,cfg.rho*np.diff(x[:,4])),'observation')
    verify(np.isclose(scores([1,4],[1,2])['RMSE'],np.sqrt(2.)),'rmse')
    verify(np.isnan(scores([1,4],[2,2])['peak_shift']),'flat')
    verify(np.isnan(scores([4,4],[1,2])['peak_shift']),'observed tie')
    verify(scores([2,4,0],[1,0,5])['peak_shift']==1,'signed peak shift')
    mod = Model('G+B',('G','B'),4)
    xx,stats = design(d,a,b,mod)
    d2 = d.copy()
    d2.loc[d2.date>=b.date.iloc[0],'temperature_c'] += 3
    xx2,stats2 = design(d2,a,b,mod)
    verify(stats==stats2 and np.allclose(xx[:34],xx2[:34]),'training normalization')
    verify(not np.allclose(xx[34:],xx2[34:]),'response')
    verify(np.allclose(xx[:34].mean(axis=0),0,atol=1e-10),'centering')
    rejected = False
    try:
        transmission(np.array([0.,1.]),np.array([[3.]]))
    except Extrapolation:
        rejected = True
    verify(rejected,'guard')
    if tables is not None:
        full = tables['transfer_full'].set_index('model')
        verify((full.status=='ok').sum()==9,'accepted families')
        verify(np.isclose(full.at['G+B','RMSE'],106.,atol=.2),'bounded RMSE')
        verify(np.isclose(full.at['Constant','RMSE'],263.71,atol=.2),'constant RMSE')
        verify((full.n.dropna()==33).all(),'test size')
        verify(tables['numerics'].max_case_change.max()<.05,'tighter solver')
        verify(tables['invariance'].max_abs_delta.max()<.01,'equivalent trajectories')
        verify(np.isclose(tables['benchmarks'].iloc[2].RMSE,153.623,atol=.001),'frozen comparator')
        verify((tables['selection_full'].status=='ok').sum()==30,'internal checks')
    return checks


# %% locked
# Copie des données et paramètres arrêtés avant le calcul des scores historiques.
# Les deux fichiers externes du dossier data sont fournis pour faciliter la lecture.
# La validation utilise toujours les mêmes copies intégrées.
LOCK = json.loads(r'''{
  "code": "c057eeca366a8a1dc49cfcb888c62e38525af0c0",
  "protocol": "c758b27cade174131ef185fe787dd3040a6f7706",
  "assumptions": {
    "N": 6729894.0,
    "sigma": 0.2,
    "gamma": 0.2,
    "rho": 0.4,
    "s0": 0.2
  },
  "models": {
    "G+B": {
      "model": {
        "name": "G+B",
        "terms": [
          "G",
          "B"
        ],
        "lag": 0,
        "ridge": 25.0,
        "bound": 0.45
      },
      "moments": {
        "T": [
          23.77590672268908,
          2.750136768888024
        ],
        "H": [
          77.23915966386555,
          5.5168852247121025
        ],
        "mean_G": 0.7421073476296641,
        "mean_B": 0.003293389707880781,
        "mean_T2": 1.0,
        "time": [
          16.5,
          9.810708435174291
        ],
        "mean_GB": 0.007990719713763575
      },
      "params": [
        -0.050805320567853626,
        0.4499999998696164,
        0.28707062320566945
      ]
    },
    "Constant": {
      "model": {
        "name": "Constant",
        "terms": [],
        "lag": 0,
        "ridge": 0.0,
        "bound": 0.45
      },
      "moments": {
        "T": [
          23.77590672268908,
          2.750136768888024
        ],
        "H": [
          77.23915966386555,
          5.5168852247121025
        ],
        "mean_G": 0.7421073476296641,
        "mean_B": 0.003293389707880781,
        "mean_T2": 1.0,
        "time": [
          16.5,
          9.810708435174291
        ],
        "mean_GB": 0.007990719713763575
      },
      "params": [
        0.030728953622018416
      ]
    }
  }
}
''')
HISTORY = """date,epiweek,geocode,cases,temperature_c,humidity_pct
2010-01-10,201002,3304557,32,27.92765714285714,78.31767142857143
2010-01-17,201003,3304557,35,27.8666,77.36291428571428
2010-01-24,201004,3304557,39,26.72627142857143,79.99254285714287
2010-01-31,201005,3304557,50,28.765285714285717,70.38861428571428
2010-02-07,201006,3304557,40,29.0467,67.17038571428571
2010-02-14,201007,3304557,59,27.882757142857145,72.99891428571428
2010-02-21,201008,3304557,63,27.01302857142857,75.14804285714285
2010-02-28,201009,3304557,73,23.283157142857146,84.84360000000001
2010-03-07,201010,3304557,66,26.79188571428572,80.59431428571429
2010-03-14,201011,3304557,64,25.428328571428573,84.16690000000001
2010-03-21,201012,3304557,87,27.038,79.4755142857143
2010-03-28,201013,3304557,71,25.569485714285715,82.70834285714285
2010-04-04,201014,3304557,63,21.622742857142857,85.94668571428572
2010-04-11,201015,3304557,70,21.948085714285718,82.66892857142857
2010-04-18,201016,3304557,83,24.670014285714284,78.62231428571428
2010-04-25,201017,3304557,110,23.383957142857145,81.88802857142856
2010-05-02,201018,3304557,122,23.14924285714286,78.9165
2010-05-09,201019,3304557,94,20.316728571428573,82.9172
2010-05-16,201020,3304557,99,20.84135714285714,83.59774285714286
2010-05-23,201021,3304557,88,20.911885714285717,84.63305714285714
2010-05-30,201022,3304557,76,19.40638571428571,81.67598571428572
2010-06-06,201023,3304557,46,17.529614285714285,81.87957142857144
2010-06-13,201024,3304557,77,18.74148571428572,74.85289999999999
2010-06-20,201025,3304557,64,19.674757142857143,82.37938571428572
2010-06-27,201026,3304557,71,19.045157142857143,81.47232857142856
2010-07-04,201027,3304557,82,19.89502857142857,78.39275714285714
2010-07-11,201028,3304557,74,20.78977142857143,85.25802857142857
2010-07-18,201029,3304557,63,20.39492857142857,81.0159
2010-07-25,201030,3304557,102,20.35627142857143,77.95312857142858
2010-08-01,201031,3304557,97,19.6638,82.05600000000001
2010-08-08,201032,3304557,84,19.5079,74.34985714285713
2010-08-15,201033,3304557,55,17.1919,70.23417142857143
2010-08-22,201034,3304557,68,21.84267142857143,66.2845
2010-08-29,201035,3304557,39,23.11175714285714,68.52461428571429
2011-01-09,201102,3304557,360,26.00152857142857,83.19860000000001
2011-01-16,201103,3304557,367,27.00811428571429,82.98347142857143
2011-01-23,201104,3304557,605,27.50264285714286,73.09778571428572
2011-01-30,201105,3304557,988,27.571514285714283,76.10008571428571
2011-02-06,201106,3304557,1602,28.707885714285712,65.38601428571428
2011-02-13,201107,3304557,1958,27.653614285714287,69.66012857142857
2011-02-20,201108,3304557,2017,26.6129,77.59722857142857
2011-02-27,201109,3304557,1898,23.964042857142857,86.31802857142858
2011-03-06,201110,3304557,1956,23.44214285714286,88.13208571428572
2011-03-13,201111,3304557,3421,24.314742857142853,85.91008571428571
2011-03-20,201112,3304557,5403,24.34237142857143,84.19451428571428
2011-03-27,201113,3304557,6013,24.991414285714285,85.53108571428571
2011-04-03,201114,3304557,7305,23.396600000000003,84.85904285714285
2011-04-10,201115,3304557,6171,25.480785714285712,81.22581428571428
2011-04-17,201116,3304557,5270,24.86174285714285,78.56672857142858
2011-04-24,201117,3304557,5851,22.454714285714285,84.88992857142857
2011-05-01,201118,3304557,4782,22.63047142857143,81.76790000000001
2011-05-08,201119,3304557,4411,21.3725,84.59804285714286
2011-05-15,201120,3304557,3519,19.15588571428572,82.79841428571429
2011-05-22,201121,3304557,2640,19.78185714285714,79.13734285714285
2011-05-29,201122,3304557,2213,18.94064285714285,82.56075714285714
2011-06-05,201123,3304557,1376,18.19552857142857,77.126
2011-06-12,201124,3304557,1029,18.3279,78.26258571428572
2011-06-19,201125,3304557,638,20.120257142857145,84.11975714285714
2011-06-26,201126,3304557,515,19.10835714285714,81.32262857142858
2011-07-03,201127,3304557,359,17.357014285714286,80.98464285714286
2011-07-10,201128,3304557,297,19.148300000000003,76.04445714285714
2011-07-17,201129,3304557,221,20.841085714285715,80.54291428571428
2011-07-24,201130,3304557,201,19.819914285714283,72.53275714285715
2011-07-31,201131,3304557,144,19.822857142857146,75.64288571428571
2011-08-07,201132,3304557,148,21.23342857142857,80.21822857142857
2011-08-14,201133,3304557,151,21.77047142857143,71.51622857142857
2011-08-21,201134,3304557,107,19.607142857142858,82.01697142857142
2011-08-28,201135,3304557,102,20.461214285714284,65.67932857142857
2012-01-08,201202,3304557,1108,24.80727142857143,81.34928571428573
2012-01-15,201203,3304557,1473,25.895185714285716,79.6738
2012-01-22,201204,3304557,1661,25.30392857142857,77.2476
2012-01-29,201205,3304557,1894,23.798114285714284,81.69841428571429
2012-02-05,201206,3304557,2301,26.6208,76.54842857142856
2012-02-12,201207,3304557,2771,25.129042857142856,81.29807142857143
2012-02-19,201208,3304557,3294,26.668971428571428,71.56648571428572
2012-02-26,201209,3304557,4804,27.742771428571427,68.04854285714285
2012-03-04,201210,3304557,5759,25.296814285714284,76.41568571428571
2012-03-11,201211,3304557,5593,25.3116,78.28265714285715
2012-03-18,201212,3304557,6837,24.688314285714284,78.7803
2012-03-25,201213,3304557,7244,24.35872857142857,83.7355857142857
2012-04-01,201214,3304557,7529,24.62898571428571,82.25708571428572
2012-04-08,201215,3304557,9203,24.794714285714285,81.92605714285715
2012-04-15,201216,3304557,10743,23.393285714285717,80.98444285714287
2012-04-22,201217,3304557,10233,23.269085714285715,82.3702
2012-04-29,201218,3304557,8755,20.745957142857144,82.26842857142857
2012-05-06,201219,3304557,8082,21.44977142857143,82.43925714285714
2012-05-13,201220,3304557,7149,19.38314285714286,87.3206
2012-05-20,201221,3304557,6303,20.043757142857142,79.69455714285714
2012-05-27,201222,3304557,4988,22.32765714285714,83.07975714285715
2012-06-03,201223,3304557,3799,21.752771428571428,85.2834142857143
2012-06-10,201224,3304557,3219,20.837357142857144,84.7307
2012-06-17,201225,3304557,2268,21.492042857142856,83.77517142857143
2012-06-24,201226,3304557,1646,20.20372857142857,81.081
2012-07-01,201227,3304557,1231,21.19134285714286,73.7705
2012-07-08,201228,3304557,813,19.122442857142858,78.19177142857143
2012-07-15,201229,3304557,621,18.11037142857143,83.24332857142858
2012-07-22,201230,3304557,460,21.605942857142857,75.35422857142858
2012-07-29,201231,3304557,512,21.12472857142857,78.10038571428572
2012-08-05,201232,3304557,442,19.65918571428572,75.91125714285714
2012-08-12,201233,3304557,457,20.751757142857144,76.3391
2012-08-19,201234,3304557,374,20.9025,70.84968571428571
2012-08-26,201235,3304557,256,20.111728571428568,75.89784285714286
2013-01-06,201302,3304557,795,25.9332,80.36527142857143
2013-01-13,201303,3304557,849,24.9096,85.24281428571429
2013-01-20,201304,3304557,1084,24.33497142857143,82.03168571428571
2013-01-27,201305,3304557,1277,24.179885714285717,83.47715714285714
2013-02-03,201306,3304557,1278,24.729985714285714,84.4792
2013-02-10,201307,3304557,1681,27.79005714285714,78.01651428571428
2013-02-17,201308,3304557,3125,27.7201,74.8261
2013-02-24,201309,3304557,3725,25.24922857142857,79.38980000000001
2013-03-03,201310,3304557,3892,26.71774285714286,81.65461428571429
2013-03-10,201311,3304557,5235,26.33825714285714,83.31002857142857
2013-03-17,201312,3304557,5241,23.44354285714286,83.27558571428573
2013-03-24,201313,3304557,5121,23.21822857142857,85.19871428571427
2013-03-31,201314,3304557,6431,24.50012857142857,84.03687142857143
2013-04-07,201315,3304557,6372,24.052214285714285,81.2903
2013-04-14,201316,3304557,5395,21.214385714285715,79.8342
2013-04-21,201317,3304557,3838,20.549542857142857,80.07942857142858
2013-04-28,201318,3304557,2691,22.355657142857144,80.06060000000001
2013-05-05,201319,3304557,2193,20.1782,75.92385714285714
2013-05-12,201320,3304557,1579,22.0544,77.1141
2013-05-19,201321,3304557,1181,20.35057142857143,83.93541428571429
2013-05-26,201322,3304557,725,20.987528571428573,82.17075714285714
2013-06-02,201323,3304557,542,20.953614285714284,85.54697142857142
2013-06-09,201324,3304557,458,20.75637142857143,85.6522142857143
2013-06-16,201325,3304557,366,21.007057142857143,82.38298571428572
2013-06-23,201326,3304557,252,21.0857,82.42698571428572
2013-06-30,201327,3304557,201,19.7537,82.64332857142857
2013-07-07,201328,3304557,172,18.96557142857143,78.88092857142858
2013-07-14,201329,3304557,144,21.16587142857143,80.10415714285715
2013-07-21,201330,3304557,76,18.587514285714285,81.82402857142857
2013-07-28,201331,3304557,88,18.4454,80.0753
2013-08-04,201332,3304557,60,21.043385714285712,76.50665714285715
2013-08-11,201333,3304557,48,18.842814285714287,77.5942
2013-08-18,201334,3304557,57,20.33592857142857,77.5420857142857
2013-08-25,201335,3304557,46,19.314714285714285,79.54202857142857
2014-01-05,201402,3304557,112,27.455114285714284,68.1933
2014-01-12,201403,3304557,100,27.854914285714283,70.42162857142857
2014-01-19,201404,3304557,109,27.79765714285714,69.85668571428572
2014-01-26,201405,3304557,92,29.39327142857143,59.15197142857143
2014-02-02,201406,3304557,88,30.118457142857142,57.58808571428572
2014-02-09,201407,3304557,83,29.503885714285712,54.70631428571429
2014-02-16,201408,3304557,84,24.587342857142858,80.31707142857144
2014-02-23,201409,3304557,50,28.218171428571427,66.5303
2014-03-02,201410,3304557,61,25.59155714285714,80.16605714285716
2014-03-09,201411,3304557,58,27.0237,74.43492857142857
2014-03-16,201412,3304557,66,28.314642857142854,63.91930000000001
2014-03-23,201413,3304557,61,23.46357142857143,79.9703
2014-03-30,201414,3304557,64,24.75547142857143,83.14004285714284
2014-04-06,201415,3304557,67,24.870114285714287,77.69902857142857
2014-04-13,201416,3304557,58,23.384085714285717,85.56907142857143
2014-04-20,201417,3304557,53,22.802714285714284,84.88898571428571
2014-04-27,201418,3304557,68,20.34512857142857,75.31814285714286
2014-05-04,201419,3304557,63,22.47874285714286,82.77759999999999
2014-05-11,201420,3304557,69,20.165014285714285,77.4883
2014-05-18,201421,3304557,58,22.15242857142857,79.95182857142858
2014-05-25,201422,3304557,38,20.257671428571427,82.71765714285713
2014-06-01,201423,3304557,49,20.62194285714286,78.58975714285714
2014-06-08,201424,3304557,44,21.76442857142857,81.15927142857143
2014-06-15,201425,3304557,41,20.244314285714285,85.3981
2014-06-22,201426,3304557,35,20.5895,77.11569999999999
2014-06-29,201427,3304557,39,21.76102857142857,82.15798571428572
2014-07-06,201428,3304557,30,20.39734285714286,82.40595714285713
2014-07-13,201429,3304557,32,19.3389,75.73385714285715
2014-07-20,201430,3304557,27,18.9402,75.37527142857142
2014-07-27,201431,3304557,42,18.78367142857143,80.24722857142856
2014-08-03,201432,3304557,34,19.71645714285714,74.24398571428571
2014-08-10,201433,3304557,35,19.406357142857143,76.27068571428572
2014-08-17,201434,3304557,38,20.501742857142855,80.08529999999999
2014-08-24,201435,3304557,42,20.49007142857143,73.80581428571429
2015-01-11,201502,3304557,32,30.335214285714283,60.98735714285714
2015-01-18,201503,3304557,38,28.1573,69.63877142857143
2015-01-25,201504,3304557,30,27.486185714285718,75.65735714285714
2015-02-01,201505,3304557,55,25.395271428571423,82.84058571428571
2015-02-08,201506,3304557,41,27.48382857142857,77.81092857142858
2015-02-15,201507,3304557,62,26.69221428571428,79.26707142857143
2015-02-22,201508,3304557,95,26.81448571428572,76.54855714285713
2015-03-01,201509,3304557,124,25.25284285714286,78.67150000000001
2015-03-08,201510,3304557,182,25.4561,87.33439999999999
2015-03-15,201511,3304557,240,25.206685714285715,84.1077142857143
2015-03-22,201512,3304557,262,23.974957142857143,84.22791428571429
2015-03-29,201513,3304557,400,24.403,81.49807142857142
2015-04-05,201514,3304557,640,22.992557142857144,77.62771428571429
2015-04-12,201515,3304557,792,24.015114285714283,79.47732857142857
2015-04-19,201516,3304557,940,24.557514285714287,81.81887142857143
2015-04-26,201517,3304557,1182,21.357642857142856,82.75402857142856
2015-05-03,201518,3304557,1168,21.72027142857143,78.602
2015-05-10,201519,3304557,1329,20.66857142857143,81.23437142857142
2015-05-17,201520,3304557,1361,20.93902857142857,82.64748571428572
2015-05-24,201521,3304557,1061,22.30361428571429,79.9275142857143
2015-05-31,201522,3304557,947,20.894614285714287,83.69142857142857
2015-06-07,201523,3304557,824,22.08417142857143,73.57747142857144
2015-06-14,201524,3304557,828,21.091471428571428,80.32358571428571
2015-06-21,201525,3304557,508,19.17307142857143,79.95384285714286
2015-06-28,201526,3304557,405,20.467914285714283,78.65887142857143
2015-07-05,201527,3304557,372,20.210157142857145,80.06028571428571
2015-07-12,201528,3304557,283,22.216842857142854,74.68867142857142
2015-07-19,201529,3304557,286,20.8942,76.68207142857143
2015-07-26,201530,3304557,229,21.280400000000004,84.39092857142857
2015-08-02,201531,3304557,221,22.182871428571428,69.0497
2015-08-09,201532,3304557,245,20.973542857142856,71.28564285714286
2015-08-16,201533,3304557,149,21.99578571428572,69.12194285714286
2015-08-23,201534,3304557,142,21.064642857142854,81.09181428571428
2015-08-30,201535,3304557,104,21.2865,77.2949
2016-01-10,201602,3304557,396,26.4187,84.67154285714285
2016-01-17,201603,3304557,424,22.508657142857142,86.7526
2016-01-24,201604,3304557,430,26.506071428571428,81.02272857142857
2016-01-31,201605,3304557,434,27.542328571428573,75.57641428571428
2016-02-07,201606,3304557,555,27.0813,74.1489
2016-02-14,201607,3304557,757,27.316885714285718,79.50375714285714
2016-02-21,201608,3304557,738,27.825657142857143,77.8136
2016-02-28,201609,3304557,879,25.952642857142852,81.51314285714285
2016-03-06,201610,3304557,1063,26.806214285714283,79.79822857142857
2016-03-13,201611,3304557,1218,24.794,83.596
2016-03-20,201612,3304557,1600,25.761571428571425,82.04342857142856
2016-03-27,201613,3304557,2560,26.38832857142857,82.86044285714286
2016-04-03,201614,3304557,2307,25.47728571428572,80.98964285714285
2016-04-10,201615,3304557,2262,26.625542857142857,77.64291428571428
2016-04-17,201616,3304557,1847,27.147214285714288,69.26674285714286
2016-04-24,201617,3304557,1785,23.874485714285715,71.11794285714286
2016-05-01,201618,3304557,1107,20.841685714285717,79.98562857142858
2016-05-08,201619,3304557,1009,22.25177142857143,86.12282857142857
2016-05-15,201620,3304557,613,21.783742857142855,82.09705714285714
2016-05-22,201621,3304557,419,20.4913,79.39065714285714
2016-05-29,201622,3304557,427,21.682085714285712,84.66797142857142
2016-06-05,201623,3304557,367,19.500585714285712,80.81275714285714
2016-06-12,201624,3304557,214,16.890714285714285,76.48757142857143
2016-06-19,201625,3304557,181,18.42385714285714,85.92004285714286
2016-06-26,201626,3304557,146,19.62784285714286,83.74080000000001
2016-07-03,201627,3304557,132,20.048242857142856,73.92795714285714
2016-07-10,201628,3304557,119,22.59382857142857,69.38337142857144
2016-07-17,201629,3304557,94,17.4066,75.25308571428572
2016-07-24,201630,3304557,95,20.06245714285714,75.81754285714285
2016-07-31,201631,3304557,61,20.522185714285715,74.57885714285715
2016-08-07,201632,3304557,45,19.72642857142857,76.82045714285714
2016-08-14,201633,3304557,57,22.786128571428574,73.46591428571428
2016-08-21,201634,3304557,38,19.287728571428573,74.4025857142857
2016-08-28,201635,3304557,47,22.96205714285714,72.76570000000001
2017-01-08,201702,3304557,181,27.00547142857143,80.82180000000001
2017-01-15,201703,3304557,172,26.969057142857142,76.98440000000001
2017-01-22,201704,3304557,223,27.880985714285718,74.56809999999999
2017-01-29,201705,3304557,195,27.42762857142857,72.45392857142858
2017-02-05,201706,3304557,181,26.542371428571432,76.49421428571429
2017-02-12,201707,3304557,186,28.272,64.74159999999999
2017-02-19,201708,3304557,95,28.543157142857144,65.54485714285714
2017-02-26,201709,3304557,117,27.62804285714285,73.10518571428572
2017-03-05,201710,3304557,118,26.6729,80.88348571428571
2017-03-12,201711,3304557,144,25.9034,80.31941428571429
2017-03-19,201712,3304557,113,22.74694285714286,82.3681
2017-03-26,201713,3304557,108,22.25124285714286,82.34328571428571
2017-04-02,201714,3304557,118,24.07931428571429,81.64395714285715
2017-04-09,201715,3304557,82,24.04415714285714,85.30097142857143
2017-04-16,201716,3304557,81,23.059842857142858,78.72365714285715
2017-04-23,201717,3304557,79,22.21371428571429,82.43124285714285
2017-04-30,201718,3304557,90,21.454085714285718,81.05677142857144
2017-05-07,201719,3304557,79,21.10364285714286,83.34437142857143
2017-05-14,201720,3304557,46,20.770828571428574,81.51018571428573
2017-05-21,201721,3304557,33,21.5468,84.43524285714285
2017-05-28,201722,3304557,47,21.211342857142856,84.87085714285715
2017-06-04,201723,3304557,40,22.6379,78.27778571428573
2017-06-11,201724,3304557,28,20.150614285714283,84.09137142857142
2017-06-18,201725,3304557,30,20.33545714285714,83.30812857142857
2017-06-25,201726,3304557,21,19.842971428571428,81.8423
2017-07-02,201727,3304557,30,17.80242857142857,79.77170000000001
2017-07-09,201728,3304557,27,19.79881428571429,81.09304285714286
2017-07-16,201729,3304557,31,19.2571,77.71180000000001
2017-07-23,201730,3304557,26,19.635242857142856,76.88182857142858
2017-07-30,201731,3304557,30,19.586442857142856,70.49707142857143
2017-08-06,201732,3304557,21,19.765442857142855,72.3193
2017-08-13,201733,3304557,22,20.29602857142857,83.0325142857143
2017-08-20,201734,3304557,32,18.99534285714285,77.93727142857142
2017-08-27,201735,3304557,25,20.14127142857143,77.02372857142858
2018-01-07,201802,3304557,83,25.101542857142856,83.70575714285714
2018-01-14,201803,3304557,106,27.60342857142857,76.17091428571429
2018-01-21,201804,3304557,74,26.630342857142857,81.95095714285715
2018-01-28,201805,3304557,94,24.344942857142858,83.39635714285714
2018-02-04,201806,3304557,59,24.182985714285717,82.39142857142858
2018-02-11,201807,3304557,61,25.73754285714286,81.22904285714286
2018-02-18,201808,3304557,91,25.47922857142857,83.40005714285714
2018-02-25,201809,3304557,94,25.371671428571428,84.38562857142857
2018-03-04,201810,3304557,154,25.234857142857145,86.18057142857143
2018-03-11,201811,3304557,135,26.42248571428572,82.43552857142858
2018-03-18,201812,3304557,155,25.799342857142857,83.92822857142856
2018-03-25,201813,3304557,194,25.662542857142856,78.32047142857142
2018-04-01,201814,3304557,238,25.147014285714285,82.14302857142857
2018-04-08,201815,3304557,221,24.097257142857146,82.09335714285714
2018-04-15,201816,3304557,203,21.81777142857143,82.98855714285715
2018-04-22,201817,3304557,208,23.36352857142857,83.026
2018-04-29,201818,3304557,240,23.296957142857146,81.56567142857143
2018-05-06,201819,3304557,251,21.963328571428573,82.582
2018-05-13,201820,3304557,239,22.496457142857142,83.4252857142857
2018-05-20,201821,3304557,142,19.696242857142856,81.27284285714286
2018-05-27,201822,3304557,142,20.39951428571429,80.86215714285716
2018-06-03,201823,3304557,138,20.0956,85.81192857142857
2018-06-10,201824,3304557,136,21.50142857142857,83.29862857142858
2018-06-17,201825,3304557,124,20.59007142857143,82.20528571428572
2018-06-24,201826,3304557,142,21.8709,77.03947142857143
2018-07-01,201827,3304557,158,21.66471428571429,82.56892857142857
2018-07-08,201828,3304557,108,19.14945714285714,79.70955714285715
2018-07-15,201829,3304557,104,21.567542857142858,75.73907142857142
2018-07-22,201830,3304557,93,20.979857142857146,81.71667142857143
2018-07-29,201831,3304557,67,20.364585714285717,82.33027142857144
2018-08-05,201832,3304557,85,19.72581428571429,85.05557142857143
2018-08-12,201833,3304557,54,18.55802857142857,85.38217142857143
2018-08-19,201834,3304557,48,21.68111428571429,76.69067142857143
2018-08-26,201835,3304557,43,20.648985714285715,77.76132857142856
2019-01-06,201902,3304557,136,28.7113,69.14829999999999
2019-01-13,201903,3304557,162,29.41825714285714,66.68765714285715
2019-01-20,201904,3304557,160,28.08517142857143,76.95891428571429
2019-01-27,201905,3304557,135,29.571328571428573,66.55812857142857
2019-02-03,201906,3304557,123,24.949257142857142,80.50424285714287
2019-02-10,201907,3304557,148,25.928685714285717,78.67494285714285
2019-02-17,201908,3304557,152,27.156914285714286,80.47718571428572
2019-02-24,201909,3304557,128,27.520342857142857,80.25714285714285
2019-03-03,201910,3304557,217,27.096485714285716,79.56022857142857
2019-03-10,201911,3304557,352,26.436957142857143,84.90152857142857
2019-03-17,201912,3304557,513,25.4437,82.44669999999999
2019-03-24,201913,3304557,644,24.24947142857143,81.87374285714284
2019-03-31,201914,3304557,911,25.1105,78.64708571428572
2019-04-07,201915,3304557,1011,25.020385714285712,84.96075714285715
2019-04-14,201916,3304557,1063,24.162757142857146,84.36775714285714
2019-04-21,201917,3304557,1209,25.424642857142857,81.23345714285713
2019-04-28,201918,3304557,1368,24.9691,78.99577142857143
2019-05-05,201919,3304557,1641,24.10737142857143,78.50674285714285
2019-05-12,201920,3304557,1262,23.117271428571428,86.89418571428571
2019-05-19,201921,3304557,1229,22.72645714285714,83.38340000000001
2019-05-26,201922,3304557,971,22.6901,80.8661
2019-06-02,201923,3304557,762,20.753942857142857,79.01225714285715
2019-06-09,201924,3304557,595,21.96494285714286,79.3792
2019-06-16,201925,3304557,431,21.726614285714284,79.01201428571429
2019-06-23,201926,3304557,385,22.520614285714284,76.97585714285715
2019-06-30,201927,3304557,362,21.9246,74.66958571428572
2019-07-07,201928,3304557,213,17.8744,72.69057142857143
2019-07-14,201929,3304557,166,19.1031,76.17368571428571
2019-07-21,201930,3304557,115,20.802171428571427,74.28582857142858
2019-07-28,201931,3304557,118,21.12522857142857,78.08247142857144
2019-08-04,201932,3304557,107,20.0767,78.96555714285715
2019-08-11,201933,3304557,96,20.130314285714288,74.02265714285714
2019-08-18,201934,3304557,52,19.55347142857143,80.83292857142858
2019-08-25,201935,3304557,51,20.169642857142858,74.5249857142857
2020-01-05,202002,3304557,91,27.850014285714284,79.12408571428571
2020-01-12,202003,3304557,82,25.394685714285718,81.8628142857143
2020-01-19,202004,3304557,65,23.44262857142857,81.06272857142858
2020-01-26,202005,3304557,69,26.954814285714285,80.02250000000001
2020-02-02,202006,3304557,50,25.53984285714285,86.24955714285714
2020-02-09,202007,3304557,58,24.4035,83.29544285714285
2020-02-16,202008,3304557,50,26.73057142857143,81.97691428571429
2020-02-23,202009,3304557,42,24.0976,82.80402857142857
2020-03-01,202010,3304557,54,22.4851,85.48928571428571
2020-03-08,202011,3304557,49,24.13308571428572,81.95635714285716
2020-03-15,202012,3304557,32,25.806371428571428,82.98622857142857
2020-03-22,202013,3304557,35,22.513957142857144,79.36937142857143
2020-03-29,202014,3304557,29,24.370842857142858,83.02597142857142
2020-04-05,202015,3304557,18,22.2743,81.15591428571429
2020-04-12,202016,3304557,24,22.338042857142856,79.73415714285714
2020-04-19,202017,3304557,18,21.67742857142857,81.21257142857144
2020-04-26,202018,3304557,19,22.546414285714285,76.79091428571428
2020-05-03,202019,3304557,18,20.40622857142857,79.86707142857142
2020-05-10,202020,3304557,8,20.677142857142854,76.57238571428572
2020-05-17,202021,3304557,8,21.658557142857145,79.27149999999999
2020-05-24,202022,3304557,7,19.070028571428573,78.3008
2020-05-31,202023,3304557,7,20.84522857142857,79.0331
2020-06-07,202024,3304557,10,23.61414285714286,78.04024285714286
2020-06-14,202025,3304557,9,20.632942857142854,77.82657142857144
2020-06-21,202026,3304557,8,21.806142857142856,72.31622857142857
2020-06-28,202027,3304557,9,19.76158571428571,77.31068571428571
2020-07-05,202028,3304557,10,20.98144285714286,74.71748571428573
2020-07-12,202029,3304557,11,20.4554,77.28371428571428
2020-07-19,202030,3304557,11,21.4336,71.19028571428571
2020-07-26,202031,3304557,8,20.64851428571429,78.48601428571429
2020-08-02,202032,3304557,8,19.046914285714283,74.38267142857144
2020-08-09,202033,3304557,10,22.510328571428573,67.16760000000001
2020-08-16,202034,3304557,5,21.08327142857143,82.34034285714286
2020-08-23,202035,3304557,7,19.266257142857143,74.84242857142858
2021-01-10,202102,3304557,6,26.651514285714285,81.43404285714287
2021-01-17,202103,3304557,9,27.300585714285717,68.56997142857144
2021-01-24,202104,3304557,20,28.751742857142855,58.98627142857144
2021-01-31,202105,3304557,18,27.89577142857143,68.45214285714286
2021-02-07,202106,3304557,12,23.946142857142856,81.40568571428571
2021-02-14,202107,3304557,11,26.19531428571429,79.75104285714285
2021-02-21,202108,3304557,21,25.01842857142857,82.16332857142856
2021-02-28,202109,3304557,13,26.616957142857142,71.99378571428572
2021-03-07,202110,3304557,20,24.66764285714285,84.04407142857143
2021-03-14,202111,3304557,26,26.18832857142857,78.92842857142857
2021-03-21,202112,3304557,28,26.65134285714285,73.26998571428571
2021-03-28,202113,3304557,32,25.19794285714286,76.53378571428571
2021-04-04,202114,3304557,45,23.088685714285717,75.83807142857142
2021-04-11,202115,3304557,40,23.032385714285716,70.9701
2021-04-18,202116,3304557,19,21.7543,82.3193
2021-04-25,202117,3304557,32,21.50832857142857,81.48084285714286
2021-05-02,202118,3304557,18,21.963014285714287,78.68021428571429
2021-05-09,202119,3304557,28,20.50385714285714,77.97082857142857
2021-05-16,202120,3304557,45,21.136614285714284,80.96822857142857
2021-05-23,202121,3304557,34,22.197642857142856,74.69855714285714
2021-05-30,202122,3304557,33,22.165342857142857,83.55347142857143
2021-06-06,202123,3304557,25,21.51227142857143,82.50144285714285
2021-06-13,202124,3304557,25,18.751857142857144,78.81595714285716
2021-06-20,202125,3304557,15,19.6658,79.66172857142858
2021-06-27,202126,3304557,25,18.237342857142856,75.34417142857144
2021-07-04,202127,3304557,21,18.213585714285717,83.16334285714287
2021-07-11,202128,3304557,14,20.353014285714288,75.77655714285713
2021-07-18,202129,3304557,16,18.3009,73.93342857142856
2021-07-25,202130,3304557,6,17.877585714285715,67.10232857142857
2021-08-01,202131,3304557,10,17.891771428571428,77.20758571428571
2021-08-08,202132,3304557,7,19.803785714285716,76.36682857142857
2021-08-15,202133,3304557,7,21.89988571428572,72.48122857142857
2021-08-22,202134,3304557,12,23.455757142857145,63.03878571428572
2021-08-29,202135,3304557,11,21.052671428571426,79.20252857142857
2022-01-09,202202,3304557,7,24.22042857142857,87.0941
2022-01-16,202203,3304557,11,26.784814285714283,78.50325714285714
2022-01-23,202204,3304557,7,27.168442857142857,71.59681428571429
2022-01-30,202205,3304557,25,25.70424285714285,85.00174285714286
2022-02-06,202206,3304557,23,24.075071428571427,82.93867142857142
2022-02-13,202207,3304557,25,24.648185714285717,82.97479999999999
2022-02-20,202208,3304557,36,25.70222857142857,82.01751428571428
2022-02-27,202209,3304557,36,27.178071428571428,72.26715714285714
2022-03-06,202210,3304557,68,27.662657142857142,67.56085714285715
2022-03-13,202211,3304557,74,27.621242857142857,72.38314285714286
2022-03-20,202212,3304557,123,24.51912857142857,75.02297142857142
2022-03-27,202213,3304557,98,24.615114285714288,86.15138571428572
2022-04-03,202214,3304557,155,24.337071428571427,85.21687142857142
2022-04-10,202215,3304557,142,23.521185714285718,81.13867142857143
2022-04-17,202216,3304557,173,21.7552,80.35311428571428
2022-04-24,202217,3304557,233,23.90725714285714,79.01414285714286
2022-05-01,202218,3304557,343,23.658057142857142,78.40252857142856
2022-05-08,202219,3304557,369,20.854000000000003,81.75784285714285
2022-05-15,202220,3304557,290,19.080071428571426,75.38325714285715
2022-05-22,202221,3304557,293,19.640142857142852,75.26662857142857
2022-05-29,202222,3304557,236,21.200757142857142,81.40591428571429
2022-06-05,202223,3304557,194,19.867557142857144,81.89362857142858
2022-06-12,202224,3304557,118,18.051728571428573,77.24235714285714
2022-06-19,202225,3304557,140,20.115685714285718,77.75415714285714
2022-06-26,202226,3304557,106,18.838228571428573,78.72815714285714
2022-07-03,202227,3304557,99,20.571214285714287,69.58698571428572
2022-07-10,202228,3304557,91,21.340914285714288,71.77305714285714
2022-07-17,202229,3304557,118,21.54431428571429,78.90457142857143
2022-07-24,202230,3304557,87,20.89492857142857,72.09507142857143
2022-07-31,202231,3304557,76,20.6393,76.8496
2022-08-07,202232,3304557,68,19.81928571428572,79.91561428571428
2022-08-14,202233,3304557,56,20.306657142857144,69.96552857142856
2022-08-21,202234,3304557,50,19.32672857142857,75.79935714285715
2022-08-28,202235,3304557,53,19.089885714285717,68.71165714285715
2023-01-08,202302,3304557,92,24.54747142857143,85.31735714285715
2023-01-15,202303,3304557,125,26.36508571428572,79.59438571428572
2023-01-22,202304,3304557,144,25.2119,81.49928571428572
2023-01-29,202305,3304557,203,27.21307142857143,78.66801428571429
2023-02-05,202306,3304557,295,25.7778,84.94237142857142
2023-02-12,202307,3304557,176,26.69332857142857,82.26559999999999
2023-02-19,202308,3304557,237,26.26154285714286,79.06018571428571
2023-02-26,202309,3304557,443,27.19561428571429,78.42622857142858
2023-03-05,202310,3304557,455,27.13104285714286,76.89380000000001
2023-03-12,202311,3304557,543,24.78394285714285,81.38367142857143
2023-03-19,202312,3304557,767,25.932314285714288,78.39955714285715
2023-03-26,202313,3304557,823,25.814342857142854,80.28775714285715
2023-04-02,202314,3304557,787,23.543885714285715,79.18412857142857
2023-04-09,202315,3304557,964,23.336557142857146,82.05418571428572
2023-04-16,202316,3304557,816,23.1351,78.1836
2023-04-23,202317,3304557,895,22.27802857142857,81.50361428571429
2023-04-30,202318,3304557,1058,22.77702857142857,84.31767142857143
2023-05-07,202319,3304557,1075,21.804871428571428,83.91475714285714
2023-05-14,202320,3304557,993,19.728785714285717,75.22075714285714
2023-05-21,202321,3304557,807,20.985942857142856,78.21778571428571
2023-05-28,202322,3304557,795,20.08568571428572,84.0737857142857
2023-06-04,202323,3304557,737,19.844285714285714,77.59304285714286
2023-06-11,202324,3304557,782,21.5182,80.5371142857143
2023-06-18,202325,3304557,702,18.87152857142857,74.32255714285715
2023-06-25,202326,3304557,497,20.5677,74.66644285714287
2023-07-02,202327,3304557,415,18.35842857142857,70.30012857142857
2023-07-09,202328,3304557,394,21.3162,74.702
2023-07-16,202329,3304557,318,19.65587142857143,79.9855
2023-07-23,202330,3304557,248,21.432685714285714,77.0538142857143
2023-07-30,202331,3304557,281,19.90792857142857,79.90272857142857
2023-08-06,202332,3304557,250,22.158971428571427,74.82444285714287
2023-08-13,202333,3304557,227,21.997357142857144,76.90255714285715
2023-08-20,202334,3304557,201,23.19391428571429,72.351
2023-08-27,202335,3304557,180,19.4278,83.88921428571429
"""
LABELS = {'Constant':'Constant SEIR', 'G+B':'Weather SEIR', 'Flat':'Week 02 held fixed'}


def historical_inputs():
    """Contrôler la série jointe, sans imputation. Construire les seules fenêtres admissibles."""
    d = pd.read_csv(io.StringIO(HISTORY), parse_dates=['date'])
    if len(d) != 14*34 or not d.geocode.eq(3304557).all():
        raise ValueError('Série municipale incomplète ou mauvais code géographique.')
    if d.epiweek.duplicated().any() or d.date.duplicated().any() or d.isna().any().any():
        raise ValueError('Doublon ou donnée historique manquante.')
    if (not np.isfinite(d.drop(columns='date')).all().all() or
            not d.humidity_pct.between(0,100).all() or (d.cases < 0).any() or (d.cases % 1 != 0).any()):
        raise ValueError('Mesure hors domaine.')
    train, seen = split(load_data())
    groups = {y:d.loc[d.epiweek//100==y].reset_index(drop=True) for y in range(2010,2024)}
    # La série 2025 conserve la version utilisée au cours du développement.
    groups[2025] = seen
    for yr, frame in {**groups, 2024:train}.items():
        jan4 = pd.Timestamp(yr, 1, 4)
        start = jan4+pd.Timedelta(days=7-(jan4.weekday()+1)%7)
        if (not np.array_equal(frame.epiweek, yr*100+np.arange(2,36)) or
                not np.array_equal(frame.date, pd.date_range(start,periods=34,freq='W-SUN'))):
            raise ValueError(f'Calendrier invalide pour {yr}.')
    # Reconstituer uniquement les trois centrages de 2024 pour les vérifier.
    mom = LOCK['models']['G+B']['moments']
    h = train.humidity_pct.mean()
    g = np.exp(-.5*((train.temperature_c-28)/6)**2).mean()
    b = np.tanh((train.humidity_pct-h)/8).mean()
    np.testing.assert_allclose([h,g,b], [mom['H'][0],mom['mean_G'],mom['mean_B']], atol=1e-12,rtol=0)
    return groups


def audit_archive(path):
    """Optionnel. Refaire la jointure à partir du ZIP Sprint 2025 original sans l'extraire."""
    import gzip, zipfile
    with Path(path).open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != '38020df4680f63c7caac929cd30632da199ae7582e6d5465477111f7069c6558':
            raise ValueError('Le millésime ne correspond pas au protocole.')
    keys = ['date','epiweek','geocode']
    with zipfile.ZipFile(path) as z:
        def rio(filename, columns):
            with gzip.open(z.open('data_sprint_2025/'+filename+'.csv.gz'),'rb') as src:
                # Archives de plusieurs centaines de Mo. Ne garder que la commune de Rio.
                raw = src.readline()+b''.join(line for line in src if b',3304557,' in line)
            x = pd.read_csv(io.BytesIO(raw),usecols=keys+columns,parse_dates=['date'])
            return x.loc[x.geocode.eq(3304557)]
        cases = rio('dengue', ['casos'])
        meteo = rio('climate', ['temp_med','rel_humid_med'])
    joined = cases.merge(meteo,on=keys,validate='1:1').sort_values('epiweek')
    joined = joined.rename(columns=dict(casos='cases',temp_med='temperature_c',rel_humid_med='humidity_pct'))
    groups = historical_inputs()
    groups[2024] = split(load_data())[0]
    for year in range(2010,2025):
        d = joined.loc[joined.epiweek.between(year*100+2,year*100+35)].reset_index(drop=True)
        for k in ('date','epiweek','cases'):
            np.testing.assert_array_equal(d[k],groups[year][k])
        for k in ('temperature_c','humidity_pct'):
            np.testing.assert_allclose(d[k],groups[year][k],atol=1e-12,rtol=0)
    return {'cases':len(cases), 'weather':len(meteo), 'joined':len(joined), 'verified':15*34}


# %% validation
def frozen_rates(weather, name):
    """Les entrées de cette fonction excluent les observations de cas."""
    spec = LOCK['models'][name]
    if spec['model']['lag'] != 0:
        raise ValueError('Le protocole impose un retard nul.')
    if name == 'Constant':
        x = np.empty((len(weather),0))
    else:
        mom = spec['moments']
        t, h = weather[['temperature_c','humidity_pct']].to_numpy().T
        g = np.exp(-.5*((t-28.)/6.)**2)-mom['mean_G']
        b = np.tanh((h-mom['H'][0])/8.)-mom['mean_B']
        x = np.column_stack((g,b))
    return transmission(np.asarray(spec['params']),x)


def independent_solver(rates, initial_count):
    """Vérification en fractions avec DOP853. R est redondant, le compteur redémarre chaque semaine."""
    a = Assumptions(**LOCK['assumptions'])
    start = max(10., initial_count/a.rho)/a.N
    state = [a.s0,start,start]
    pred = []
    for beta in rates:
        def fun(t, z):
            s,e,i,_ = z
            return [-beta*s*i,beta*s*i-a.sigma*e,a.sigma*e-a.gamma*i,a.sigma*e]
        sol = solve_ivp(fun,(0.,7.),[*state,0.],method='DOP853',rtol=1e-12,atol=1e-15,max_step=.5)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:3,-1]
        pred.append(a.rho*a.N*sol.y[3,-1])
    return np.array(pred)


def gain(value, reference):
    """Réduction de l'erreur en %. Une référence parfaite interdit le calcul."""
    if np.any(np.asarray(reference) == 0):
        raise ZeroDivisionError('Référence parfaite, gain non défini.')
    return 100*(1-value/reference)


def simulate_year(frame):
    """Simuler 34 semaines à partir du premier compte et de la météo uniquement."""
    seed = frame.cases.iloc[0]
    wx = frame[['temperature_c','humidity_pct']]
    a = Assumptions(**LOCK['assumptions'])
    output = {'Flat':np.full(len(wx),float(seed))}
    checks = []
    for name in ('Constant','G+B'):
        rates = frozen_rates(wx,name)
        pred, states = simulate(rates,seed,a)
        other = independent_solver(rates,seed)
        output[name] = pred
        output['beta_'+name] = rates
        # Les 33 observations interviennent uniquement une fois les trajectoires terminées.
        y = frame.cases.to_numpy()[1:]
        gap = abs(scores(y,pred[1:])['RMSE']-scores(y,other[1:])['RMSE'])
        if gap > .001:
            raise ArithmeticError('Les deux méthodes divergent.')
        checks.append(dict(model=name,max_beta=max(rates),min_state=states[:,:4].min(),
                           mass_error=abs(states[:,:4].sum(axis=1)-a.N).max(),
                           rmse_gap=gap,weekly_gap=max(abs(pred-other))))
    return output, checks


def influence(annual, weekly):
    """Diagnostic descriptif ajouté après le test. Aucune réestimation sur les 12 saisons.

    Chaque ligne mesure le poids de la saison dans la baisse nette de la somme des
    carrés (SCE), puis recalcule les gains sur les onze autres saisons. Les poids
    peuvent être négatifs. Les bornes des gains ne sont pas un intervalle de confiance.
    """
    w = weekly.loc[weekly.scope.eq('primary') & weekly.scored]
    a = annual.loc[annual.scope.eq('primary')].set_index('year')
    if len(a) != 12 or not w.groupby('year').size().eq(33).all() or len(w) != 396:
        raise ValueError('Fenêtre historique inattendue.')
    sse = (w[['Constant','G+B']].sub(w.cases,axis=0)**2).groupby(w.year).sum()
    change = sse.Constant-sse['G+B']
    gains = 100*(1-np.sqrt(sse['G+B']/sse.Constant))
    np.testing.assert_allclose(gains, a.loc[sse.index,'gain_vs_Constant'],atol=1e-8)
    rows = []
    for year in sse.index:
        other = sse.drop(year).sum()
        rows.append(dict(year=year,delta_sse=change.at[year],
             share_pct=100*change.at[year]/change.sum() if change.sum() else np.nan,
             median_gain_without=gains.drop(year).median(),
             pooled_gain_without=100*(1-np.sqrt(other['G+B']/other.Constant))))
    return pd.DataFrame(rows)


def validate_history(out):
    """Test fixé par PROTOCOLE.md. Les données de 2025 restent séparées des 12 tests."""
    out = Path(out)
    out.mkdir(exist_ok=True,parents=True)
    records, annual, predictions, checks = [], [], [], []
    for year, frame in historical_inputs().items():
        scope = 'primary' if year<=2021 else ('other' if year<=2023 else 'exploratory')
        weekly, controls = simulate_year(frame)
        checks.extend(dict(year=year,scope=scope,**r) for r in controls)
        weeks = frame.epiweek.to_numpy()%100
        y = frame.cases.to_numpy()
        predictions.append(frame.assign(year=year,scope=scope,geocode=3304557,scored=weeks>=3,**weekly))
        for window, mask in [('03-35',weeks>=3),('03-14',(weeks>=3)&(weeks<=14)),('15-35',weeks>=15)]:
            obs = y[mask]
            peaks = weeks[mask][obs==obs.max()]
            row = dict(year=year,scope=scope,window=window,seed=y[0],observed=obs.sum(),n=len(obs))
            for name in LABELS:
                pred = weekly[name][mask]
                metrics = scores(obs,pred)
                sim_peaks = weeks[mask][pred==pred.max()]
                # En cas d'ex aequo, indiquer les semaines et éviter un décalage arbitraire.
                if len(peaks)!=1 or len(sim_peaks)!=1:
                    metrics['peak_shift'] = np.nan
                records.append(dict(year=year,scope=scope,window=window,model=name,
                                    obs_max=obs.max(),obs_peaks='|'.join(map(str,peaks)),
                                    sim_peaks='|'.join(map(str,sim_peaks)) if name!='Flat' else 'all',
                                    **metrics))
                row[name] = metrics['RMSE']
                row['MAE_'+name] = metrics['MAE']
                row['sum_'+name] = metrics['total_sim']
            for name in ('Constant','Flat'):
                row['gain_vs_'+name] = gain(row['G+B'],row[name])
            annual.append(row)
    comp = pd.DataFrame(annual)
    week = pd.concat(predictions,ignore_index=True)
    stats = pd.DataFrame(records)
    primary = comp.loc[comp.scope.eq('primary')]
    summary, pooled = [],[]
    for window,win in primary.groupby('window',sort=False):
        if len(win)!=12 or not np.isfinite(win[list(LABELS)].values).all():
            raise ArithmeticError('12 paires valides sont requises.')
        rec = dict(window=window,seasons=len(win),weeks=win.n.sum())
        for name in ('Constant','Flat'):
            delta = win['gain_vs_'+name]
            rec['wins_vs_'+name] = int((delta>0).sum())
            rec['median_gain_vs_'+name] = delta.median()
        # Les deux mesures qui suivent complètent la médiane fixée par le protocole.
        # La moyenne des pourcentages est une description ajoutée après lecture des résultats.
        rec['mean_gain_vs_Constant_posthoc'] = win.gain_vs_Constant.mean()
        rec['pooled_gain_vs_Constant'] = gain(np.linalg.norm(win['G+B']),np.linalg.norm(win.Constant))
        rec['wins_both'] = int(((win['G+B']<win.Constant)&(win['G+B']<win.Flat)).sum())
        rec['wins_MAE'] = int((win['MAE_G+B']<win.MAE_Constant).sum())
        rec['wins_total'] = int((abs(win['sum_G+B']-win.observed)<abs(win.sum_Constant-win.observed)).sum())
        summary.append(rec)
        lo,hi = map(int,window.split('-'))
        w = week.loc[week.scope.eq('primary')&(week.epiweek%100).between(lo,hi)]
        for name in LABELS:
            sc = scores(w.cases,w[name])
            np.testing.assert_allclose(sc['RMSE'], np.sqrt((win[name]**2).mean()),rtol=1e-11)
            pooled.append(dict(window=window,model=name,**{k:sc[k] for k in
                           ('n','RMSE','MAE','bias','total_obs','total_sim','total_pct')}))
    full = comp[comp.window=='03-35'].reset_index(drop=True)
    # Contrôle des résultats antérieurs qui ont motivé cette nouvelle évaluation.
    np.testing.assert_allclose(full.loc[full.year==2025,list(LABELS)].values[0],
                               [263.710425564,106.002055416,153.623013585],rtol=1e-7)
    tables = {'annual':full,'periods':comp,'scores':stats,'weekly':week,
              'summary':pd.DataFrame(summary),'pooled':pd.DataFrame(pooled),
              'precision':pd.DataFrame(checks)}
    tables['influence'] = influence(full,week)
    for key,table in tables.items():
        table.to_csv(out/(key+'.csv'),index=False,float_format='%.12g')
    (out/"frozen_2024.json").write_text(json.dumps(LOCK,indent=2,ensure_ascii=False)+chr(10),encoding="utf-8")
    historical_figures(tables,out)
    return tables


# %% historyplots
def historical_figures(tables, out):
    """Afficher les douze années. Une échelle de rapports rend la perte de 2018 visible sans écraser les autres années."""
    navy, green, rust, muted = '#112F44','#007269','#BB4B24','#435D6E'
    a = tables['annual'].query("scope=='primary'")
    def save(fig,name):
        for fmt in ('pdf','png'):
            meta={'CreationDate':None,'ModDate':None} if fmt=='pdf' else {}
            fig.savefig(out/(name+'.'+fmt),dpi=185,bbox_inches='tight',pad_inches=.1,metadata=meta)
        plt.close(fig)
    with plt.rc_context({**plt.rcParamsDefault,'backend':plt.get_backend(),'font.size':10,'font.family':'DejaVu Sans','axes.labelcolor':navy,
                         'xtick.color':muted,'ytick.color':navy,'text.color':navy}):
        f,ax=plt.subplots(figsize=(8,4.35))
        x = a['G+B']/a.Constant
        ax.set_xscale('log')
        ax.set_xlim(.096,7.5)
        ax.set_ylim(11.65,-1.15)
        ax.axvline(1,lw=1.3,color=navy)
        for i,(r,pct) in enumerate(zip(x,a.gain_vs_Constant)):
            c=green if r < 1 else rust
            ax.plot([1,r],[i,i],lw=2.3,color=c,solid_capstyle='round')
            ax.scatter(r,i,s=38,color=c,zorder=3)
            ax.text(1.118,i,f'{pct:+.1f}%',color=c,ha='right',va='center',transform=ax.get_yaxis_transform())
        ax.set_yticks(range(12),a.year.astype(str))
        ax.text(.19,-.68,'Lower error with weather',ha='center',color=green,weight='bold',transform=ax.get_yaxis_transform())
        ax.text(.745,-.68,'Higher error',ha='center',color=rust,weight='bold',transform=ax.get_yaxis_transform())
        ax.text(1.118,-.68,'Gain',ha='right',weight='bold',transform=ax.get_yaxis_transform())
        ax.set_xticks([.1,.2,.5,1,2,5],['0.1','0.2','0.5','1','2','5'])
        ax.minorticks_off()
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#DDE6EB',lw=.6)
        ax.tick_params(length=0,pad=6)
        for spine in ax.spines.values():spine.set_visible(False)
        ax.set_xlabel('Weather RMSE / constant RMSE  (log scale, equal errors at 1)',labelpad=9)
        save(f,'07_seasons')
        f,axes=plt.subplots(1,3,figsize=(10,3.3),sharex=True)
        w=tables['weekly'].query('scored')
        for ax,yr in zip(axes,(2013,2018,2021)):
            v=w[w.year==yr]
            for col,colour,linestyle,caption in [('cases',navy,'-','Observed'),('G+B',green,'-','Weather SEIR'),('Constant',rust,'--','Constant SEIR')]:
                ax.plot(v.epiweek%100,v[col],label=caption,color=colour,ls=linestyle,lw=1.9)
            ax.set_title(str(yr),loc='left',color=navy,fontweight='bold')
            ax.set_ylim(bottom=0)
            ax.set_xticks([3,10,20,30,35])
            ax.grid(axis='y',color='#DDE6EB',lw=.6)
            ax.spines[['top','right','left']].set_visible(False)
            ax.tick_params(length=0)
        axes[0].set_ylabel('Probable cases per week')
        f.subplots_adjust(wspace=.24,top=.76,bottom=.22)
        f.legend(*axes[0].get_legend_handles_labels(),loc='upper center',frameon=False,ncol=3)
        f.supxlabel('Epidemiological week',fontsize=10,y=.045,color=navy)
        save(f,'08_examples')

        # Le rapport distingue l'écart hebdomadaire, l'amplitude et le cumul.
        # Les mesures suivantes servent à décrire les scores déjà calculés.
        def clean(ax):
            ax.grid(axis='y',color='#DDE6EB',lw=.65)
            ax.set_axisbelow(True)
            ax.spines[['top','right','left']].set_visible(False)
            ax.spines['bottom'].set_color('#A9B9C1')
            ax.tick_params(length=0,pad=5)
            ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        def labels(fig,ax,y=.97):
            fig.legend(*ax.get_legend_handles_labels(),loc='upper center',
                       bbox_to_anchor=(.5,y),frameon=False,ncol=3,fontsize=10)
        pair=[('G+B',green,'-','Weather SEIR'),('Constant',rust,'--','Constant SEIR')]
        h=w.query("scope=='primary'")
        z=w.loc[w.year.eq(2025)]
        f,axes=plt.subplots(1,2,figsize=(10,3.15))
        for ax,kind in zip(axes,('error','cumulative')):
            clean(ax)
            ax.axhline(0,color=navy,lw=.9)
            for col,color,ls,cap in pair:
                err=z[col]-z.cases
                ax.plot(z.epiweek%100,err if kind=='error' else err.cumsum(),
                        color=color,ls=ls,lw=2.1,label=cap)
            ax.set_title('Weekly error (cases)' if kind=='error' else 'Cumulative error (cases)',
                         loc='left',color=navy,fontsize=11,weight='bold',pad=8)
            ax.set_xticks([3,8,14,20,26,32,35])
            ax.set_xlabel('Epidemiological week of 2025')
            ax.set_xlim(3,35)
        f.subplots_adjust(top=.74,bottom=.18,wspace=.31)
        labels(f,axes[0],1.04)
        save(f,'09_residuals')

        # Les deux axes ont la même échelle dans chaque panneau.
        f,axes=plt.subplots(1,2,figsize=(9.2,4.55))
        for ax,metric,title in zip(axes,('sum','max'),('Seasonal total','Weekly maximum')):
            t=h.groupby('year')[['cases','G+B']].agg(metric)
            lo,hi=(100,220000) if metric=='sum' else (7,18000)
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xlim(lo,hi)
            ax.set_ylim(lo,hi)
            ax.set_aspect('equal',adjustable='box')
            ax.set_axisbelow(True)
            ax.grid(color='#DDE6EB',lw=.6)
            ax.tick_params(which='both',length=0,pad=4)
            ax.spines[:].set_visible(False)
            ax.plot([lo,hi],[lo,hi],color=muted,ls='--',lw=1)
            ax.scatter(t.cases,t['G+B'],s=42,color=green,zorder=3)
            for yr,dx,dy in [(2012,-5,9),(2013,-6,9),(2015,5,4),(2018,5,4),(2020,5,4),(2021,5,4)]:
                if metric=='sum' and yr==2012: dx,dy=-3,-14
                if metric=='max' and yr==2012: dx,dy=6,1
                ax.annotate(str(yr),(t.cases.at[yr],t.at[yr,'G+B']),xytext=(dx,dy),
                            ha='right' if dx<0 else 'left',textcoords='offset points',fontsize=9)
            ax.set_title(title,loc='left',color=navy,fontsize=11,weight='bold',pad=8)
            ticks=[100,1000,10000,100000] if metric=='sum' else [10,100,1000,10000]
            ax.set_xticks(ticks,[f'{t:,}' for t in ticks])
            ax.set_yticks(ticks,[f'{t:,}' for t in ticks])
            ax.set_xlabel('Observed cases')
            ax.set_ylabel('Weather SEIR cases')
        f.subplots_adjust(top=.92,bottom=.14,wspace=.34,left=.10,right=.965)
        save(f,'10_magnitude')

        # Les ordonnées sont propres à chaque saison. La vue conserve les valeurs brutes.
        f,axes=plt.subplots(4,3,figsize=(10.5,9.3),sharex=True)
        for ax,(yr,z) in zip(axes.flat,h.groupby('year')):
            clean(ax)
            for col,color,ls,cap in [('cases',navy,'-','Observed')]+pair:
                ax.plot(z.epiweek%100,z[col],color=color,lw=1.65,ls=ls,label=cap)
            ax.set_ylim(bottom=0)
            ax.set_xticks([3,10,20,30,35])
            ax.set_title(str(yr),loc='left',color=navy,fontsize=12,weight='bold')
            ax.tick_params(labelsize=9)
        f.subplots_adjust(left=.095,right=.99,bottom=.076,top=.925,hspace=.41,wspace=.27)
        labels(f,axes[0,0],.999)
        f.supxlabel('Epidemiological week',fontsize=11,y=.017,color=navy)
        f.supylabel('Probable cases per week',fontsize=11,x=.003,color=navy)
        save(f,'11_allseasons')

        # Apport signé à la réduction totale des sommes des carrés, sans aucun réajustement.
        u=tables['influence']
        f,ax=plt.subplots(figsize=(9.8,2.85))
        clean(ax)
        ax.axhline(0,color=navy,lw=.9)
        ax.bar(u.year,u.share_pct,color=[green if v>0 else rust for v in u.share_pct],width=.62)
        ax.set_xticks(u.year)
        ax.set_ylim(-6,46)
        ax.set_ylabel('Share of net reduction (%)')
        for row in u.itertuples():
            if abs(row.share_pct)>=1:
                ax.text(row.year,row.share_pct+(1.0 if row.share_pct>0 else -1.0),
                        f'{row.share_pct:.1f}%',ha='center',va='bottom' if row.share_pct>0 else 'top',
                        color=navy,fontsize=9)
        f.subplots_adjust(bottom=.15,top=.94)
        save(f,'12_contributions')


# %% cli
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,help='CSV externe, format identique aux données fournies')
    parser.add_argument('--out',type=Path,default=BASE/'outputs')
    parser.add_argument('--jobs',type=int,default=1,help='Nombre de processus, par exemple 4')
    parser.add_argument('--check',action='store_true',help='Tests rapides sans calibration')
    parser.add_argument('--validation-only',action='store_true',help='Test historique seul, sans réajustement')
    parser.add_argument('--archive',type=Path,help='Contrôle optionnel du ZIP data_sprint_2025.zip')
    args = parser.parse_args()
    if args.archive is not None:
        print('Données sources',audit_archive(args.archive))
    if args.data is not None and args.validation_only:
        parser.error('La validation gelée emploie exclusivement les copies intégrées.')
    if args.data is None and not args.validation_only:
        reference_data()
    if args.data is not None and (args.out/'validation').exists():
        parser.error('Choisir un nouveau répertoire --out pour les données personnalisées.')
    if args.data is None and not args.check:
        vt = validate_history(args.out/'validation')
        print(vt['summary'].round(3).to_string(index=False))
        if args.validation_only:
            return
    elif args.data is not None:
        print('CSV personnalisé, calcul exploratoire 2024–25 seulement.')
    if args.check:
        print(len(check()),'contrôles rapides réussis.')
        return
    if not 1 <= args.jobs <= 32:
        parser.error('Choisir entre 1 et 32 processus.')
    tab = run(args.data,args.out,args.jobs)
    print(tab['benchmarks'][['model','RMSE','MAE','total_sim']].round(2).to_string(index=False))
    if args.data is None:
        print(len(check(tab)),'contrôles réussis.')
    print('Résultats enregistrés dans',args.out)


if __name__ == '__main__':
    main()
