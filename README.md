# LBRTI2102 — Dengue Rio : analyse 2024–2025

**Adam Malila & Augustin Van Ingelgem — UCLouvain, Master bioingénieur 2026–2027**  
Cours : **LBRTI2102 — Process-based Modelling in Bioscience Engineering**, professeur Emmanuel Hanert.

## Deux exécutables, un seul calcul

Ce dossier contient **un notebook de référence** et **un script Python autonome**. Les deux utilisent les mêmes fonctions scientifiques, afin d’éviter la divergence entre versions :

- **[`notebooks/Dengue_Rio.ipynb`](notebooks/Dengue_Rio.ipynb)** — tutoriel complet en français, équations, tableaux, visualisations, interprétations, questions pour Consensus et texte pour le rapport.
- **[`rio_dengue_analysis.py`](rio_dengue_analysis.py)** — pipeline exécutable sans Jupyter, très commenté et structuré en fonctions, avec interface CLI.
- **[`data/rio_2023_2025_weekly.csv`](data/rio_2023_2025_weekly.csv)** — **106 semaines réelles** filtrées sur Rio, extraites du ZIP de validation 2025 transmis par les étudiants.
- **[`data/validation_2025_premier_essai.json`](data/validation_2025_premier_essai.json)** et [`data/validation_2025_premieres_predictions.csv`](data/validation_2025_premieres_predictions.csv) — valeurs historiques originales conservées pour audit.
- **[`tests/test_rio_dengue_analysis.py`](tests/test_rio_dengue_analysis.py)** — tests des données, équations, conservation, fuite d'information, latence et reproduction des erreurs historiques.
- **[`requirements.txt`](requirements.txt)** — dépendances Python.

Il **n'est pas nécessaire de télécharger l'archive nationale 471 Mo**, ni de configurer une API, ni d'utiliser Colab. Les seules données nécessaires sont incluses ici.

## Lancer le notebook dans VS Code (Mac)

1. Télécharger le ZIP de ce dossier et l'extraire, ou cloner le dépôt GitHub.
2. Dans VS Code, faire **File → Open Folder…** et choisir le dossier contenant `notebooks/`, `rio_dengue_analysis.py` et `data/`.
3. Dans un terminal de VS Code :

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

4. Ouvrir **`notebooks/Dengue_Rio.ipynb`**, sélectionner le noyau `.venv` via **Select Kernel**.
5. Cliquer sur **Restart → Run All**.
6. Les figures et résultats apparaissent dans **`outputs/ANALYSE_2024_2025/`**.

Le notebook contient une section **`QUICK_RUN = True`**. La valeur par défaut exécute **14 configurations**, pour un premier lancement fiable dans VS Code. Passer à `False` pour la grille complète de **23 configurations** (plus longue).

## Exécuter uniquement le script Python

Le script fonctionne **sans VS Code notebook et sans Jupyter** :

```bash
python rio_dengue_analysis.py
```

Pour préciser les chemins :

```bash
python rio_dengue_analysis.py \
  --data data/rio_2023_2025_weekly.csv \
  --out outputs/ANALYSE_2024_2025
```

Vérifier les tests :

```bash
python -m unittest discover -s tests -v
```

## Méthode et résultats

**Périodes fixes :** 34 semaines 2024 (calibration), 34 semaines 2025 (évaluation conditionnelle ; première semaine utilisée pour amorcer E et I, 33 semaines notées). Le modèle de transmission est calibré sur 2024 uniquement, avec une sélection interne de spécifications sur 22/12 semaines 2024.

Nous comparons le SEIR constant aux variantes température, humidité, température + humidité, interaction T×H, terme de température au carré, tendance temporelle et interaction régularisée (Ridge), avec retards 0, 2 et 4 semaines selon le cas.

Les résultats archivés dans le fichier transmis par les étudiants montrent :

- 2024 : **115 634 cas sur 34 semaines**, pic **15 067** le **18 février**.
- 2025 : **9 333 cas sur 34 semaines**, pic **628** le **9 février**.
- SEIR constant historique : **RMSE 263,7** cas/semaine sur 33 semaines 2025 ; maximum **28 semaines trop tard**.
- SEIR T×H historique : **RMSE 64 376,4**, maximum simulé ≈ **346 005** au 16 mars 2025 et taux effectif β ≈ **61,3 jour⁻¹** — extrapolation extrêmement instable.
- Les nouvelles variantes simples donnent parfois de meilleures erreurs **exploratoires**, notamment « humidité seule » (RMSE ≈ **198**), mais ce modèle se trompe encore sur le pic et les cumuls.

Le notebook et le script produisent **19 figures** sur les observations, la météo, le diagnostic d'explosion, la sélection interne, les nouveaux scores, les erreurs, les cumuls, les résidus, le taux de transmission, l'analyse de sensibilité, le bilan de population et une référence autorégressive.

**Précautions essentielles :** les nouveaux modèles ont été conçus **après** consultation des performances 2025 ; l'évaluation sur 2025 est donc **post-hoc/exploratoire** et utilise la météo observée de 2025 et la première semaine de cas pour l'initialisation. Ce n'est **pas** une preuve de performance prédictive prospective. Les paramètres biologiques et de surveillance sont des hypothèses scénarios, pas des estimations indépendantes. La pluie historique est exclue car sa qualité/correction n'est pas établie.

## Éviter les mauvaises interprétations

- Une petite RMSE ne garantit ni la bonne date du pic ni le bon cumul de cas.
- La conservation `S+E+I+R=N` est une vérification numérique, pas une validation épidémiologique.
- L'effet de la météo est **semi-empirique**, non causal, et les moustiques ne sont pas explicitement représentés.
- Le modèle « persistance à un pas » utilise les observations de la semaine précédente de 2025 : son horizon et ses informations ne sont **pas comparables** à la simulation SEIR de 34 semaines.
- Une variante est rejetée si elle dépasse une limite de sécurité **heuristique** sur β (>8 jour⁻¹), non une limite biologique validée.

## Prochaine phase de recherche

Rechercher les **précipitations corrigées** (`precip_fixed=true`), des données municipales de moustiques et de sérotypes, un modèle d'observation des notifications et les valeurs/priors de `S0/N`, `rho`, `sigma` et `gamma` pour Rio. Une validation plus indépendante sur 2026 sera nécessaire après avoir figé le protocole.

**Sources :** cours Hanert LBRTI2102 ; Alves et al. (2021), https://doi.org/10.3390/ijerph18189493 ; Xavier et al. (2021), https://doi.org/10.1371/journal.pone.0251403 ; Mosqlimate https://sprint.mosqlimate.org/data/.