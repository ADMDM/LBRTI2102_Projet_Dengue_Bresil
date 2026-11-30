# LBRTI2102 — Modélisation de la dengue à Rio de Janeiro

## Validation externe 2025 — notebook Colab séparé

**[Ouvrir directement la validation 2025 dans Google Colab](https://colab.research.google.com/github/ADMDM/LBRTI2102_Projet_Dengue_Bresil/blob/main/notebooks/Validation_Externe_2025_Colab.ipynb)**  
Fichier : [notebooks/Validation_Externe_2025_Colab.ipynb](notebooks/Validation_Externe_2025_Colab.ipynb).

Ce notebook est distinct du notebook principal. Il tente de récupérer les deux fichiers publics `dengue.csv.gz` et `climate.csv.gz` du FTP **IMDC 2026** (ou d'utiliser une clé API Mosqlimate configurée dans les Secrets Colab), filtre Rio (IBGE 3304557), ajuste deux modèles sur 2024, et évalue leur transfert conditionnel sur 2025. En cas d'échec FTP, passer le paramètre `SOURCE = "FICHIERS"` pour importer les deux fichiers depuis FileZilla.

Un Run All réussi crée `outputs/external_2025/cross_year_results.json`, les scores, les prédictions et six figures, puis propose un ZIP téléchargeable. **Aucun score 2025 n'a été calculé ou vérifié dans ChatGPT : il faut exécuter le notebook avec des observations réelles.** La première semaine de 2025 initialise les compartiments et n'est pas notée ; les 33 suivantes sont évaluées. La météo observée de 2025 est utilisée : validation conditionnelle rétrospective, pas prévision prospective.

---


**Adam Malila & Augustin Van Ingelgem — UCLouvain, Master bioingénieur 2026–2027**  
Cours : Process-based Modelling in Bioscience Engineering — Prof. Emmanuel Hanert.

## Notebook unique de référence

**[Ouvrir et exécuter le notebook dans Google Colab](https://colab.research.google.com/github/ADMDM/LBRTI2102_Projet_Dengue_Bresil/blob/main/notebooks/Dengue_Rio.ipynb)**

Fichier source : [`notebooks/Dengue_Rio.ipynb`](notebooks/Dengue_Rio.ipynb).

Le notebook explique et analyse :
- Les équations SEIR, le compteur cumulatif d'incidence, la conservation de la population.
- Les premiers résultats obtenus dans `REAL.zip`, y compris un pic simulé cinq semaines trop tard.
- La recherche exploratoire de **50 modèles** (température, humidité, interaction, retard, contrôles non météorologiques), avec **23 graphiques**.
- La comparaison des modèles, l'erreur sur le pic, la sensibilité et les limites d'identifiabilité.
- Une nouvelle **évaluation conditionnelle sur 2025**, uniquement lorsque les observations complètes sont disponibles.

**Pas de mode DEMO dans les analyses épidémiologiques.** L'analyse 2024 utilise uniquement les observations réelles du petit CSV Rio intégré à l'ancien notebook autonome ; le script et les données de base y sont intégrés afin de permettre l'exécution sans télécharger le ZIP national. Le nouveau module 2025 est téléchargé séparément depuis ce dépôt.

## Statut scientifique : attention

Les résultats observés en 2024 sont réels ; les performances de modèles sont des **reconstructions rétrospectives exploratoires** :

| Étape | Observation |
|---|---|
| Premier essai | Pic climatique simulé cinq semaines trop tard, RMSE finale 331,7 cas/semaine |
| Exploration de 50 spécifications | Température + humidité + interaction, retard quatre semaines |
| Résultat exploratoire 2024 | Pic dans la bonne semaine, hauteur estimée ~15 882 contre 15 067 observés |
| RMSE finale 2024 (exploratoire) | ~132,9 cas/semaine |
| **Validation 2025** | **Non encore calculée : elle demande les données complètes et une extraction contrôlée** |

Le pic 2024 faisait partie de la calibration. Les 12 dernières semaines étaient déjà connues pendant la sélection. Ni la prévision indépendante ni la causalité du climat ne sont démontrées.

## Lancer dans Google Colab

1. Ouvrir le lien ci-dessus.
2. Choisir **Exécution → Tout exécuter** pour recalculer la partie 2024 et les 23 figures.
3. Pour ajouter le test 2025, enregistrer la clé API personnelle Mosqlimate dans **Colab → Secrets → `MOSQLIMATE_API_KEY`** et autoriser l'accès du notebook.
4. Redémarrer puis exécuter toutes les cellules ; le module `rio_external_validation.py` chargera les cas de Rio et le climat hebdomadaire corrigé avec `precip_fixed=true`.
5. Si les séries 2025 sont absentes/incomplètes, la section le signale et **ne fabrique aucun score**.

La clé API est personnelle ; ne jamais l'ajouter au dépôt public.

## Alternative : travailler depuis les fichiers IMDC-2026 sur Mac

L'archive Sprint 2025 documente des observations seulement jusqu'à **2025 S17**. Pour une validation complète sur 2025, utiliser les fichiers de l'édition IMDC-2026 (par exemple téléchargés via FileZilla dans `data_imdc_2026`) :

- `dengue.csv.gz` : cas hebdomadaires
- `climate.csv.gz` : météo hebdomadaire

Le module filtre ces CSV comprimés par blocs sur Rio (`3304557`) :

```bash
python3 -m pip install pandas numpy scipy matplotlib requests
python3 rio_external_validation.py --source local \
  --cases /chemin/vers/dengue.csv.gz \
  --climate /chemin/vers/climate.csv.gz
```

**Précaution importante :** les précipitations de l'archive locale ne sont pas déclarées corrigées. Le modèle interannuel n'utilise que température et humidité. Les pluies corrigées peuvent être chargées par l'API avec `precip_fixed=true`, `precip_tot_sum` (mm/semaine).

## Conception du test 2025

- Calibration **uniquement sur 34 semaines de 2024** : modèle constant, modèle T + humidité + interaction (retard quatre semaines) et, **si la pluie corrigée de l'API est disponible**, un troisième modèle T + précipitations corrigées. Les coefficients sont ensuite figés pour 2025.
- Standardisation à partir de **2024 uniquement** ; aucun réajustement des coefficients en 2025.
- La **première semaine observée de 2025** sert à fixer l'état initial E/I de la nouvelle vague : il s'agit d'une **validation conditionnelle interannuelle**, pas d'une prévision entièrement aveugle faite en 2024.
- Indicateurs : RMSE, MAE, biais, erreur temporelle du pic, erreur sur la hauteur.
- Graphiques dans `outputs/external_2025/` (5 graphiques principaux et, si l'API est utilisée, un graphique de pluie corrigée).

**Hypothèses à documenter** : taux sigma/gamma de 0,2/j, fraction déclarée rho 0,4, susceptibilité initiale 20 %, amorçage de l'épidémie et structure immunitaire simplifiée.

## Rapport scientifique en anglais pour Overleaf

Le rapport canonique est [`overleaf/main.tex`](overleaf/main.tex). Il conserve le premier essai, la recherche élargie et les réserves méthodologiques. Une section séparée attend les vrais résultats de validation 2025. Les anciennes versions dans `full_project/` restent archivées uniquement pour la traçabilité, et ne sont **pas** le point de départ recommandé.

## Sources officielles

- [Documentation Sprint 2025](https://sprint.mosqlimate.org/data/2025/)
- [Documentation IMDC 2026](https://sprint.mosqlimate.org/data/)
- [Mosqlimate : climat hebdomadaire et précipitations corrigées](https://api.mosqlimate.org/docs/datastore/GET/climate-weekly/)
- [Mosqlimate : cas InfoDengue](https://api.mosqlimate.org/docs/datastore/GET/infodengue/)
- [Étude de Xavier et al., Rio, 2021](https://doi.org/10.1371/journal.pone.0251403)
- [Étude d'Alves et al., Brésil, 2021](https://doi.org/10.3390/ijerph18189493)

**Échéance du rapport et du code : lundi 4 janvier 2027, 08:00.**

> **Validation technique :** les analyses 2024 ont été précédemment exécutées. Le nouveau chemin API/2025 et le rapport LaTeX modifié ont été publiés mais n'ont pas pu être réexécutés ni compilés dans cet environnement ; il faut effectuer ces vérifications dans Colab/Overleaf.
