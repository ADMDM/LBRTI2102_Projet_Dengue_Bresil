# Dengue à Rio de Janeiro · LBRTI2102

## Test temporel de deux versions du SEIR

Le modèle à température et humidité relative (G+B) réduit l'erreur quadratique moyenne sous racine (RMSE) dans **8 saisons sur 12**. Le gain annuel médian atteint **11,3 %**. Le gain atteint 59,8 % sur 2025, une année déjà utilisée pendant le développement. Ces scores supposent la météo observée et le premier compte connus.

Les années 2010 à 2021 sont séparées de l'ajustement et de la sélection documentée de G+B. Le [protocole de comparaison](https://github.com/ADMDM/LBRTI2102_Projet_Dengue_Bresil/blob/c758b27cade174131ef185fe787dd3040a6f7706/validation_temporelle/PROTOCOLE.md) a été enregistré avant le calcul des scores historiques, après vérification de la couverture. Voir aussi la [version du modèle utilisée](https://github.com/ADMDM/LBRTI2102_Projet_Dengue_Bresil/tree/c057eeca366a8a1dc49cfcb888c62e38525af0c0/revision_2024_2025).

[Lire le guide des fonctions et des calculs](GUIDE_CODE.md) · [Consulter les vérifications](verification.json)

## Relancer dans VS Code

Utiliser Python 3.12. Depuis le répertoire contenant le script, installer les dépendances dans l'environnement voulu.

```bash
python -m pip install -r requirements.txt
python Dengue_Rio_Validation.py --validation-only
```

La seconde commande exécute uniquement le test figé et le contrôle avec un second solveur. Pour refaire aussi les deux grilles de développement 2024–2025, lancer la commande suivante.

```bash
python Dengue_Rio_Validation.py --jobs 4 --out outputs_recalcul
```

Le nombre de processus est facultatif. En l'absence de `--out`, le script réécrit `outputs`. Pour le notebook `Dengue_Rio_Validation.ipynb`, sélectionner le noyau correspondant dans VS Code et lancer toutes les cellules dans l'ordre. La section 6 effectue les ajustements sur un seul processus. Les sections 11 à 13 contiennent la validation historique et ses contrôles. Les sections 14 et 15 détaillent la sensibilité du résumé et un calcul hebdomadaire. La section 16 présente les quatre graphiques complémentaires. Le dossier de sortie du notebook est `outputs_notebook`. Un seul des deux formats suffit.

Les deux formats contiennent les données et le modèle. Le CSV local 2023–2025 est contrôlé contre la série intégrée. Une différence de valeurs interrompt le calcul standard. Les simulations historiques emploient toujours les données et les coefficients intégrés aux fichiers afin de reproduire le test fixé. Les copies lisibles figurent dans `data`. Pour explorer un CSV différent, utiliser le script avec --data et un --out distinct. Cela déclenche le calcul exploratoire 2024–2025 seul. Les fichiers `outputs` ne sont jamais utilisés pour ajuster le modèle.

## D'où viennent les mesures ?

- [Dictionnaire IMDC 2025](https://sprint.mosqlimate.org/data/2025/). Dans l'archive du projet, rapprocher `dengue.csv.gz` et `climate.csv.gz` sur `geocode`, `epiweek` et `date`. Conserver la municipalité 3304557, les cas probables par semaine de début des symptômes (`casos`), la température moyenne en °C (`temp_med`) et l'humidité relative moyenne en % (`rel_humid_med`). Les semaines commencent le dimanche. Chaque année de 2010 à 2024 fournit les semaines épidémiologiques 02 à 35. L'édition IMDC 2025 s'arrête en semaine 17 de 2025.
- Les archives fournissent 804 lignes de cas et 800 de météo à Rio, avec 799 semaines communes. Il reste 510 semaines sur les 15 fenêtres 2010–2024. Les 34 semaines de 2024 concordent avec les données de développement. Les 476 autres apparaissent dans [l'extrait historique](data/rio_2010_2023_ew02_35.csv). Pour vérifier la jointure à partir de la grande archive originale, facultative et non redistribuée, lancer `python Dengue_Rio_Validation.py --check --archive data_sprint_2025.zip`. La fonction refuse un autre millésime.
- [Extrait de développement](data/rio_2023_2025_weekly.csv). Les 106 lignes conservent les révisions d'origine du projet. Les premiers fichiers IMDC 2025 sont incomplets pour la saison 2025 et contiennent des chiffres différents. On ne raccorde pas les versions au sein d'une saison.
- La [documentation IMDC 2026](https://sprint.mosqlimate.org/data/) et le [calendrier](https://sprint.mosqlimate.org/calendar/) ne permettent pas de vérifier les deux séries municipales complètes de 2026 jusqu'en semaine 35 dans les extraits considérés. Aucune valeur n'a été interpolée.

## Lire les résultats

Une saison désigne ici une fenêtre de 34 semaines. La semaine 02 initialise les stocks. Les semaines 03 à 35 sont les 33 semaines évaluées. Les 12 saisons du groupe `primary` sont seules utilisées dans le critère annoncé. Le groupe `other` contient les années 2022 et 2023, dont les totaux annuels figuraient dans les premières diapositives. Le groupe `exploratory` désigne 2025. L'année 2024 sert à l'ajustement.

| Table dans outputs/validation | Rôle |
| --- | --- |
| [annual.csv](outputs/validation/annual.csv) | Une ligne par année. Les colonnes Constant, G+B et Flat donnent les RMSE, en cas par semaine. Les gains sont en %. |
| [weekly.csv](outputs/validation/weekly.csv) | Comptes observés et simulés, météo, taux par jour et indicateur scored. Le test utilise seulement les lignes marquées True. |
| [scores.csv](outputs/validation/scores.csv) | MAE, RMSE, biais, cumuls, valeur et semaine des maxima. En cas d'égalité, les dates sont conservées et le décalage reste vide. |
| [periods.csv](outputs/validation/periods.csv) | Résultats sur la fenêtre complète et sur les 12 et 21 semaines successives. Ces trois blocs se recoupent. |
| [summary.csv](outputs/validation/summary.csv) | Synthèse par saison. Le premier enregistrement donne le critère principal et les diagnostics complémentaires. |
| [pooled.csv](outputs/validation/pooled.csv) | Scores en réunissant les erreurs de chaque semaine du bloc principal. |
| [influence.csv](outputs/validation/influence.csv) | Retrait successif de chaque saison de la synthèse, sans recalibration. Contribution de l'année à la baisse nette de la somme des carrés. |
| [precision.csv](outputs/validation/precision.csv) | Comparaison de RK45 en effectifs et de DOP853 en fractions, bilans et positivité. |
| [07_seasons.pdf](outputs/validation/07_seasons.pdf) et [08_examples.pdf](outputs/validation/08_examples.pdf) | Comparaison des douze saisons puis trajectoires de 2013, 2018 et 2021. Seule 2021 était prévue comme illustration avant le calcul. |
| [09_residuals.pdf](outputs/validation/09_residuals.pdf) | Erreurs par semaine et cumulées pour les 33 semaines de 2025, hors initialisation. |
| [10_magnitude.pdf](outputs/validation/10_magnitude.pdf) | Cumuls et maxima simulés face aux observations de 2010 à 2021. Les deux axes sont logarithmiques. |
| [11_allseasons.pdf](outputs/validation/11_allseasons.pdf) | Les douze trajectoires sur des échelles verticales propres à chaque saison. |
| [12_contributions.pdf](outputs/validation/12_contributions.pdf) | Parts signées de la diminution nette de la somme des carrés. |

Pour une année, le gain vaut 100 × (1 − RMSE météo / RMSE constante). Une valeur positive favorise G+B. La médiane de ces douze pourcentages vaut +11,3 %. Sur les 396 semaines regroupées, la RMSE tombe de 1 552,8 à 1 329,2 cas par semaine, soit +14,4 %. La moyenne simple des pourcentages vaut −27,0 %. Ce dernier calcul, ajouté après examen des résultats, montre le poids des fortes pertes relatives, surtout en 2018. En 2021, l'erreur passe de 14,4 à 17,7. Le modèle météo fait mieux que les deux références à la fois sur 7 saisons. Flat répète le compte initial.

La validation reste rétrospective. Le modèle reçoit la météo hebdomadaire rétrospective, emploie la même fraction initiale de personnes susceptibles et garde la même population de référence au fil des années. Les 396 erreurs ne sont pas indépendantes. Les chiffres mesurent la reconstitution de ces saisons à Rio, sans démontrer de causalité ni de performance prospective. Tout réglage à partir de ces résultats demanderait de nouvelles observations pour son évaluation.


## Diagnostics complémentaires du 30 décembre 2026

Le test principal et ses paramètres restent ceux du protocole initial. Les analyses de cette section ont été ajoutées après l'examen des scores.

- Si on retire successivement chacune des 12 saisons du résumé, la médiane des 11 gains restants varie de +8,08 à +14,61 %. Ces bornes correspondent aux deux gains centraux des 12 saisons. Elles décrivent une sensibilité au retrait.
- Les saisons 2011 à 2013 expliquent 96,42 % de la diminution nette de la somme des carrés des erreurs. Les contributions signées des autres saisons se compensent en partie.
- Sur les 11 saisons à maximum observé unique, l'écart absolu médian du maximum dans la fenêtre vaut 3 semaines pour G+B et 16 pour Constant. Le maximum de Constant tombe en semaine 35 dans 8 saisons sur 12. En 2021 les deux maxima observés sont à égalité, donc l'écart de date reste indéfini.
- Le script et le notebook ont été exécutés séparément. Les 24 tableaux CSV coïncident. Le fichier verification.json contient le détail du contrôle de cette édition.
