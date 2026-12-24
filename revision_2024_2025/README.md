# Dengue à Rio de Janeiro en 2024 et 2025

**LBRTI2102 · Modélisation des processus · UCLouvain**

Peut-on mieux reproduire les cas hebdomadaires de 2025 avec la température et l’humidité relative qu’avec un taux de transmission constant, en conservant les coefficients ajustés en 2024 ?

Entre les semaines du 12 janvier et du 24 août 2025, la racine de l’erreur quadratique moyenne (RMSE) passe de **263,7 à 106,0 cas par semaine**. Le modèle météo suit mieux la baisse à partir d’avril. Pendant les douze premières semaines évaluées, le SEIR constant reste plus précis. Le modèle météo atteint son maximum une semaine trop tôt et sous-estime le cumul de 24,8 %. Le choix de sa forme a bénéficié d’un premier examen des résultats de 2025. Les simulations utilisent la météo observée. La comparaison est donc rétrospective et exploratoire.

## Démarrer dans VS Code

Ouvrir le dossier qui contient ce fichier. Prévoir Python 3.12 et un environnement virtuel. Une fois les dépendances installées, les calculs fonctionnent hors ligne. Les deux formats de code intègrent l’extrait hebdomadaire et peuvent s’exécuter séparément.

Sous macOS ou Linux, exécuter dans le terminal du dossier.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python Dengue_Rio.py --check
python Dengue_Rio.py --jobs 4 --out outputs_recalcul
```

Sous Windows, exécuter dans PowerShell. Ces commandes sélectionnent directement l’interpréteur de l’environnement.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe Dengue_Rio.py --check
.\.venv\Scripts\python.exe Dengue_Rio.py --jobs 4 --out outputs_recalcul
```

**Notebook.** Avec les extensions Python et Jupyter de VS Code, ouvrir [Dengue_Rio.ipynb](Dengue_Rio.ipynb), choisir le noyau de l’environnement créé ci-dessus, redémarrer puis exécuter toutes les cellules dans l’ordre. Le calcul principal est en section 6. Il utilise un processus et écrit dans `outputs_notebook` à partir du dossier de travail. Les sections 7 à 10 interprètent les résultats.

**Script.** Le fichier [Dengue_Rio.py](Dengue_Rio.py) fonctionne indépendamment du notebook. L’option `--check` réalise 15 contrôles rapides sur les données intégrées et les fonctions. La commande complète avec les données de référence réalise 23 contrôles au total. L’option `--jobs 4` répartit les ajustements sur quatre processus. Supprimer cette option pour travailler en série. Sans `--out`, le script réécrit les fichiers de même nom dans `outputs` à côté du script. Choisir un autre dossier pour conserver les résultats de référence.

Le CSV du dossier `data` est prioritaire pour le calcul complet. À défaut, le code utilise sa copie intégrée. L’option `--data` sert à utiliser un fichier explicite au même format et avec les mêmes dates. La vérification des résultats de référence est volontairement désactivée pour ce dernier mode. Les sorties existantes ne servent jamais d’entrées à la calibration.

## Retrouver les données

L’[extrait figé](data/rio_2023_2025_weekly.csv) du projet contient 106 dimanches consécutifs du 17 septembre 2023 au 21 septembre 2025. Il concerne la municipalité de Rio de Janeiro, code IBGE 3304557. Chaque ligne donne le code épidémiologique brésilien, le dimanche de début de semaine, les cas probables par semaine de début des symptômes, la température moyenne en °C et l’humidité relative moyenne en %. Sources documentaires de l’extrait fourni dans le projet, [dictionnaire Mosqlimate IMDC](https://sprint.mosqlimate.org/data/) et [données climatiques hebdomadaires](https://api.mosqlimate.org/docs/datastore/GET/climate-weekly/). Une extraction en ligne plus récente peut contenir des révisions. La conversion de la pluie historique en cumul hebdomadaire reste incertaine, d’où son exclusion de cette comparaison.

| Bloc | Semaines | Cas observés | Usage |
|---|---:|---:|---|
| 7 janvier – 2 juin 2024 | 22 | 111 616 | Calibration interne |
| 9 juin – 25 août 2024 | 12 | 4 018 | Comparaison interne |
| 7 janvier – 25 août 2024 | 34 | 115 634 | Réajustement des familles retenues |
| 5 janvier 2025 | 1 | 245 | Initialisation |
| 12 janvier – 24 août 2025 | 33 | 9 088 | Calcul des erreurs |

Les deux fenêtres complètes couvrent les semaines épidémiologiques 02 à 35 de chaque année. La météo des semaines antérieures permet les décalages. La grille de 20 configurations et celle de 32 ont 18 éléments en commun. Le code calcule donc 34 ajustements internes distincts. Dans la grille étendue, 30 sont admissibles et une variante de chacune des 11 familles est réajustée sur 2024. En 2025, 9 sont évaluables. Les 2 rejets restent dans les tableaux avec leur motif.

## Relire le code dans l’ordre du calcul

1. **Données.** `load_data` contrôle les dates, les types, les valeurs manquantes et l’identifiant de semaine. `split` découpe les deux fenêtres.
2. **Modèle direct.** `Assumptions.initial` fixe les stocks de départ. `rhs` calcule les dérivées des quatre stocks et du compteur C. `simulate` résout le système avec RK45 semaine par semaine. La sortie observée vaut 0,40 fois la variation de C sur sept jours.
3. **Météo.** `grid` définit les familles. `design` décale les entrées, puis calcule les moyennes sur la référence seule. `transmission` transforme les entrées en taux. Pour G+B, G est une fonction en cloche de la température et B une fonction saturante de l’humidité. Les paramètres de forme sont des hypothèses.
4. **Problème inverse.** `fit` ajuste les paramètres par moindres carrés sur la racine des comptes augmentés de 1. `scores` mesure les écarts en cas sur l’échelle initiale. La pénalité intervient dans l’ajustement, jamais dans la RMSE publiée.
5. **Comparaison.** `experiment` fait un essai. `evaluate` compare les variantes, réajuste sur 2024 et conserve les coefficients pour 2025. Seule la première observation de 2025 sert à initialiser les stocks.
6. **Vérification.** `diagnostics` teste les hypothèses, les autres références et la précision numérique. `figures` construit six graphiques. `run` écrit les résultats et `check` contrôle la cohérence du calcul.

## Lire les sorties

| Fichiers dans `outputs` | Question |
|---|---|
| `selection_quick.csv`, `selection_full.csv` | Quelles variantes reproduisent la fin de 2024 après 22 semaines de calibration ? |
| `transfer_quick.csv`, `transfer_full.csv` | Quelles familles passent le contrôle numérique et avec quelle erreur sur 33 semaines ? |
| `legacy_transfer.csv` | Que donnait le premier transfert avec les anciennes bornes ? |
| `weekly_2024.csv`, `weekly_2025.csv` | Quelles valeurs alimentent les graphiques et les erreurs ? Les colonnes `from22_` distinguent l’ajustement partiel de 2024. En 2025, filtrer `scored=True`. |
| `bounded_states.csv` | Quels sont les 35 états aux frontières des 34 semaines de 2025 pour G+B ? |
| `benchmarks.csv`, `periods.csv` | Le classement dépend-il de la référence ou des dates ? La persistance à une semaine reçoit de nouvelles observations. |
| `sensitivity.csv`, `s0_rho.csv` | Comment le résultat varie-t-il à coefficients fixés ? |
| `functional_sensitivity.csv` | Que change une autre forme après réajustement sur les données de 2024 ? |
| `delay.csv` | Quel est l’effet d’un lissage décalé sur 32 semaines communes ? |
| `numerics.csv`, `invariance.csv` | La population est-elle conservée ? Un autre choix de paramètres peut-il donner les mêmes cas ? |
| `fits.json` | Quelles versions, hypothèses, moyennes et valeurs ajustées ont été utilisées ? La première composante de `params` est le logarithme du taux de base. |
| `figures/` | Le calcul régénère les six figures en PDF et PNG. |

Les champs `RMSE`, `MAE` et `bias` s’expriment en cas par semaine. Le biais est la simulation moins l’observation. Le champ `peak_shift` est le décalage du maximum en semaines. Un signe négatif signifie que le maximum simulé arrive plus tôt. Le champ `edge` signale un maximum à la limite du bloc évalué. Un champ vide pour une simulation rejetée ne vaut jamais zéro.

## Vérification à la main

Dans la table des états, C vaut 914,42654 au jour 7 puis 1 869,76207 au jour 14. Pour la semaine du 12 janvier, on retrouve donc 0,40 × (1 869,76207 − 914,42654) = 382,13 cas. Les 234 cas observés donnent une erreur signée de +148,13. Pour obtenir la RMSE, prendre la racine carrée de la moyenne des carrés des 33 erreurs signées.

Avec les versions indiquées, les exécutions du notebook et du script ont donné les mêmes 16 tableaux CSV. Les autres environnements numériques peuvent modifier les dernières décimales. Les deux variantes les plus importantes restent le SEIR constant et G+B. La comparaison de janvier à mars et d’avril à août a été choisie après lecture des courbes et sert à interpréter le résultat.
