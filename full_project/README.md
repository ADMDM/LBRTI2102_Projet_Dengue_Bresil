# Projet LBRTI2102 — Dengue à Rio : notebook, Python et rapport Overleaf

**Adam Malila et Augustin Van Ingelgem — UCLouvain 2026–2027**  
Enseignant : **Emmanuel Hanert**  
Projet de **Process-based Modelling in Bioscience Engineering**, et non recherche biologique expérimentale.

## Ce qui est livré

- **[Notebook Jupyter](notebooks/01_Modelisation_Dengue_Rio.ipynb)** — 43 cellules explicatives en français, équations, analyse et graphiques.
- **[Script autonome](rio_pipeline.py)** — extraction des grandes archives ZIP, équations SEIR, RK45, calibration, sensibilité, validation, figures et rapport.
- **[Rapport LaTeX](overleaf/main.tex)** et [bibliographie](overleaf/references.bib) — canevas en anglais pour Overleaf avec résultats à compléter automatiquement après la vraie analyse.
- **[Tests](tests/test_rio_pipeline.py)** — contrôles du modèle et de l'extraction d'un ZIP fictif.
- **[Requirements](requirements.txt)** — Python 3.10+.

Le notebook démarre **par défaut sur des données de DEMONSTRATION entièrement synthétiques** afin de tester la chaîne de calcul. AUCUN résultat numérique du mode DEMO ne doit être interprété comme un résultat pour Rio.

## Quelles données faut-il garder ?

Seulement **trois fichiers**, accessibles dans le ZIP 2025 de ~471 Mo :
- **dengue.csv.gz** — cas probables, colonnes date/epiweek/geocode/casos.
- **climate.csv.gz** — météo hebdomadaire, temp_med en °C et precip_tot en mm.
- **datasus_population_2001_2024.csv.gz** — population de Rio par année.

Il faut le **code géographique 3304557**, et non les séries de l'État entier de Rio. La lecture se fait par blocs, directement dans le ZIP. Ne pas tout décompresser, ni charger tout le Brésil dans pandas.

**Attention, qualité des précipitations (édition Sprint 2025)** : l'archive `climate.csv.gz` fournie ne contient pas la colonne `precip_tot` pourtant indiquée dans la documentation. Le lecteur accepte provisoirement `precip_med` (taux moyen en mm/h) et calcule une **approximation** de pluie hebdomadaire `168 × precip_med` (mm sur sept jours), en affichant un avertissement. Cette conversion **ne corrige pas** les erreurs historiques de traitement ERA5-Land documentées par Mosqlimate. Avant toute conclusion scientifique, remplacer cette approximation par les séries de précipitations corrigées de l'API Mosqlimate (`precip_fixed=true`) et contrôler la période, la couverture et les unités. Les résultats obtenus sans cette correction sont exploratoires.

La documentation 2026 mentionne les fichiers correspondants avec **datasus_population_2001_2025.csv.gz**. Les données 2026 recensées dans le catalogue peuvent être partielles ; ne pas supposer que l'année est complète sans contrôle.

Source des archives : https://sprint.mosqlimate.org/data/2025/ et https://sprint.mosqlimate.org/data/

### Emplacement du fichier

Copier simplement **data_sprint_2025.zip** dans le dossier **full_project/data/raw/**.

Le ZIP volumineux **ne doit pas être ajouté à GitHub** : le fichier .gitignore empêche le suivi de data/raw.

## Démarrer sur Mac (VS Code ou JupyterLab)

Se placer à la racine **full_project** :

1. Installer Python 3.10+.
2. Exécuter : python -m pip install -r requirements.txt
3. Tester le code : python -m unittest discover -s tests -v
4. Simulation fictive de démonstration : python rio_pipeline.py --mode demo
5. Ouvrir le notebook : jupyter lab notebooks/01_Modelisation_Dengue_Rio.ipynb
6. En haut du notebook, passer **MODE = "REAL"** après ajout de l'archive, puis relancer toutes les cellules.

Pour la vraie analyse en ligne de commande :

    python rio_pipeline.py --mode real --source data/raw/data_sprint_2025.zip --start 2024-01-07 --end 2024-08-25 --lag-weeks 1

La fenêtre choisie est **provisoire** ; il faut visualiser la série complète pour sélectionner une vague cohérente (avec montée et descente). Le code refusera les semaines discontinues, les dates incompatibles, les doublons et les valeurs manquantes.

## Ce que le modèle calcule

Les compartiments humains S/E/I/R sont reliés par trois flux (personnes/jour) :
- Infection : β(t)SI/N
- Progression : σE
- Sortie : γI

La dérivée de C est σE ; C est un compteur auxiliaire, **pas** une population supplémentaire. Le nombre de nouveaux cas attendus dans la semaine k est approché par ρ * (C(t[k+1]) − C(t[k])).

Modèle de référence : β(t) constant.  
Modèle météo : β(t)=β0 exp(θT zT(t−τ) + θP zP(t−τ)).

La météo est standardisée **sur les seules semaines d'entraînement**.
Le script estime β0 (référence), puis β0, θT et θP (météo), grâce aux moindres carrés non linéaires. Il compare les deux modèles sur des semaines tenues à l'écart, sans réajustement.

**Hypothèses sensibles :** fraction initialement susceptible, fraction de déclaration, E0/I0, durées moyennes, délai météorologique, homogénéité des mélanges, vecteur implicite et immunité entre sérotypes. Les valeurs par défaut servent à illustrer la méthode ; elles ne sont pas des constantes biologiques établies.

## Figures et Overleaf

Chaque exécution crée :
- outputs/REAL/ pour les observations réelles ou outputs/SYNTHETIC_DEMO/ pour les tests.
- Huit figures PNG, une table légère rio_weekly_filtered.csv (Rio seulement), un CSV observations/prédictions, un CSV de sensibilité, un fichier JSON des paramètres et scores.
- generated_results.tex : en mode DEMO **aucune valeur scientifique** n'est insérée dans le rapport.
- LBRTI2102_Overleaf_Rio.zip : prêt à importer dans Overleaf.

Dans le ZIP, main.tex est le fichier principal. Les figures réelles seront insérées automatiquement si elles ont été produites.

## Limitations à défendre à l'examen oral

Il s'agit d'un système d'**équations différentielles ordinaires** (ODE), homogène dans l'espace. Le rôle du moustique est indirect. La relation météo–transmission est **semi-empirique** ; les coefficients ne démontrent pas un effet causal. La disponibilité des cas n'assure pas l'identifiabilité de tous les paramètres ; la fraction susceptible et l'ascertainment doivent faire l'objet de scénarios de sensibilité. Un modèle moins performant en validation reste un résultat exploitable si la méthodologie est justifiée.

**Deadline du rapport et code : lundi 4 janvier 2027, 08:00.**
