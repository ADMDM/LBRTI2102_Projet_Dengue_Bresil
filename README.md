# LBRTI2102 — Dengue Rio de Janeiro (un seul notebook de référence)

**Adam Malila et Augustin Van Ingelgem — UCLouvain, 2026–2027**

**[Ouvrir directement dans Google Colab](https://colab.research.google.com/github/ADMDM/LBRTI2102_Projet_Dengue_Bresil/blob/main/notebooks/Dengue_Rio_Projet_Complet.ipynb)**

## Objectif

Modélisation numérique SEIR de la dengue dans la municipalité de Rio de Janeiro (IBGE 3304557), avec comparaison d'un taux de transmission constant et de plusieurs forçages météo : température, humidité et paramètres météorologiques retardés. Il s'agit d'un **modèle humain simplifié**, pas d'une simulation explicite des moustiques.

### Fichier principal unique

**`notebooks/Dengue_Rio_Projet_Complet.ipynb`** est le seul notebook de référence. **`rio_pipeline.py`** contient la même implémentation centrale que le notebook importe. Tous les autres anciens notebooks (dans le dossier historique `full_project/`) sont **obsolètes** : ne pas les utiliser.

## Lancer sans rien installer sur ton Mac

Clique sur **Ouvrir dans Google Colab** → **Exécution → Tout exécuter**. Le notebook téléchargera automatiquement :
- le script `rio_pipeline.py` ;
- le petit CSV public `data/rio_2023_2024_climate_dengue.csv` (105 semaines météo, 34 semaines de cas de 2024) ;
- et calculera les graphiques, les paramètres, les tableaux et les analyses de sensibilité.

Il **ne faut pas** télécharger les 471 Mo de l'archive Sprint dans Colab. Les deux fichiers sont ici conservés dans le dépôt GitHub afin de rendre l'exécution reproductible.

## Exécution locale (VS Code)

```bash
python3 -m pip install -r requirements.txt
python3 -m unittest discover -s tests -v
python3 rio_pipeline.py --data data/rio_2023_2024_climate_dengue.csv
```

Le notebook peut être ouvert dans VS Code, même si le dossier de travail courant est `notebooks/`.

## Sources et qualité des données

- InfoDengue/Mosqlimate Sprint 2025, `dengue.csv.gz`, champ `casos`, 34 semaines entre le **7 janvier et le 25 août 2024** ; Rio `3304557`.
- Mosqlimate Sprint 2025, `climate.csv.gz`, température et humidité hebdomadaires, avec météo préalable pour calculer les retards.
- Datasus, population 2024 de Rio : **6 729 894** habitants selon la source du projet.
- Sources documentaires : https://sprint.mosqlimate.org/data/2025/ et https://api.mosqlimate.org/docs/datastore/GET/climate/.

**Avertissement pluie :** le champ `precip_tot` (mm) n'est pas présent dans le ZIP reçu, contrairement au dictionnaire. Le champ `precip_med` est décrit en mm/h et ne doit pas être pris pour un total en mm. Les `rainy_days` sont exploratoires et dépendent du traitement des pluies. La version principale utilise **température + humidité**; il faudra reprendre **température + précipitations corrigées** avant de finaliser la question scientifique initiale.

## Résultat exploratoire

- Cas observés sur 34 semaines : **115 634**.
- Pic observé : semaine du **18 février 2024**, **15 067 cas**.
- Ancien modèle climatique dans `REAL.zip` : pic simulé cinq semaines tardif.
- Modèle alternatif **température moyenne + humidité relative moyenne**, lag météo **4 semaines**, $\beta_0$, $\theta_T$, $\theta_H$ ajustés sur **22 semaines** avec une erreur en racines carrées : pic simulé semaine du **11 février 2024**, **15 930 cas** ; erreur de date **une semaine** ; RMSE sur les **12 semaines ultérieures** : **181 cas/semaine**.

**Comparaison contrôlée à retard identique :** la température seule retardée de **4 semaines** place déjà le pic simulé exactement la semaine du 18 février, mais surestime sa hauteur (environ **16 758 cas**) et donne une RMSE de calibration plus élevée (**2 783** contre **1 987**). L'ajout d'humidité améliore l'ajustement et la hauteur, mais **ce n'est pas l'humidité seule qui corrige le décalage temporel de cinq semaines** : le choix du retard et de la fonction de coût interviennent aussi.

**Scientifiquement :** cette RMSE est **exploratoire**, car plusieurs configurations ont déjà été examinées sur la même épidémie. Le pic se situe dans l'échantillon d'ajustement, et non dans la période de validation. Les 12 dernières semaines sont une phase de déclin : prévoir très peu de cas y produit déjà une RMSE relativement basse. Les coefficients météo ne prouvent aucun lien causal.

## Contenu

- `notebooks/Dengue_Rio_Projet_Complet.ipynb` : 38 cellules en français (23 d'explication et 15 de code), exécution réelle testée de bout en bout.
- `rio_pipeline.py` : **source Python commentée** avec extraction des lags, SEIR RK45, calibration, comparaisons, sensibilité, visualisation.
- `data/rio_2023_2024_climate_dengue.csv` : observations publiques filtrées pour Rio et antécédents météo.
- `overleaf/main.tex` : rapport scientifique en anglais, avec tableaux, figures et bibliographie.
- `tests/test_rio_pipeline.py` : 8 tests sur la conservation, les variables, les retards et les métriques.
- `outputs/REAL_exploratory/` : graphiques PNG, scores, comparaison hebdomadaire, sensibilité et métadonnées.

## Ce qu'il reste avant le rapport final

1. Vérifier les valeurs de $\sigma$, $\gamma$, $\rho$, $S_0$, $E_0$, $I_0$ à partir de références biologiques, puis approfondir l'identifiabilité.
2. Obtenir les précipitations **corrigées** avec l'API Mosqlimate (`precip_fixed=true`) et comparer le modèle météo initial.
3. Fixer la stratégie de sélection sur des données d'entraînement uniquement et évaluer sur une autre vague/année, idéalement 2025/2026 si les séries sont cohérentes et complètes.
4. Ne qualifier les scénarios météo que de **simulations conditionnelles**, pas de prévisions causales.

**Échéance du rapport et du code : lundi 4 janvier 2027, 08:00.**