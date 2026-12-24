"""LBRTI2102, dengue à Rio. Reproduction et examen des simulations 2024–2025.

Python 3.11+ avec numpy, scipy, pandas et matplotlib. Aucun accès au réseau.
Exécuter « python Dengue_Rio.py » ou passer --out, --data, --jobs ou --check.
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
# Le fichier CSV externe est prioritaire s'il est présent. --data exige le chemin indiqué.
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
                maximum=float(pred.max()), peak_shift=np.nan if plateau else int(pred.argmax()-y.argmax()),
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
    if data is None and (BASE/'data'/CSV_NAME).is_file():
        data = BASE/'data'/CSV_NAME
    d = load_data(data)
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


# %% cli
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,help='CSV externe, format identique aux données fournies')
    parser.add_argument('--out',type=Path,default=BASE/'outputs')
    parser.add_argument('--jobs',type=int,default=1,help='Nombre de processus, par exemple 4')
    parser.add_argument('--check',action='store_true',help='Tests rapides sans calibration')
    args = parser.parse_args()
    if args.check:
        print(len(check()),'contrôles rapides réussis.')
        return
    if not 1 <= args.jobs <= 32:
        parser.error('Choisir entre 1 et 32 processus.')
    tab = run(args.data,args.out,args.jobs)
    print(tab['benchmarks'][['model','RMSE','MAE','total_sim']].round(2).to_string(index=False))
    if args.data is None and load_data().attrs['sha256']==json.loads((args.out/'fits.json').read_text(encoding='utf-8'))['data']['sha256']:
        print(len(check(tab)),'contrôles réussis.')
    print('Résultats enregistrés dans',args.out)


if __name__ == '__main__':
    main()
