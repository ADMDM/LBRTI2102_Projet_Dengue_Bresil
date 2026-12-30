# Comprendre le calcul dans VS Code

La question du projet est de savoir si les deux entrées météo améliorent ensemble la simulation du nombre hebdomadaire de cas probables dans la municipalité de Rio de Janeiro. Le SEIR réduit représente une population humaine agrégée. Il regroupe les effets du vecteur dans un taux effectif. Cette simplification permet de relier les exercices de bilan du cours à une série temporelle municipale.

## Comment lire les deux fichiers

Le notebook exécute les étapes une par une. Le script rassemble les mêmes fonctions et ajoute une interface de ligne de commande. Choisir l'une des deux méthodes suffit. Les données intégrées permettent de lancer le calcul hors ligne après installation. La version Git du notebook s'ouvre sans sorties, celles de la version exécutée accompagnent le dossier de défense.

| Question | Section du notebook | Fonctions Python | Résultat à lire |
| --- | --- | --- | --- |
| Les semaines sont-elles complètes ? | 1 | load_data, reference_data, split | 106 dimanches et deux fenêtres de 34 semaines |
| Que compte le SEIR ? | 2 | Assumptions.initial, rhs, simulate | 35 états aux frontières de 34 intervalles |
| Comment entre la météo ? | 3 | grid, design, transmission | Taux par jour et paramètres de centrage |
| Comment choisir les coefficients ? | 4 à 7 | fit, experiment, evaluate | selection_full.csv et fits.json |
| Que donne le transfert en 2025 ? | 8 | scores, diagnostics | transfer_full.csv et benchmarks.csv |
| Quelle part vient des hypothèses ? | 9 et 10 | diagnostics | sensitivity.csv, invariance.csv et numerics.csv |
| Quels cas sont masqués ? | 11 à 13 | historical_inputs, frozen_rates, simulate_year, validate_history | validation/weekly.csv et validation/annual.csv |
| Une année décide-t-elle du bilan ? | 14 | influence | validation/influence.csv |
| Comment refaire le premier résidu ? | 15 | simulate, scores | bounded_states.csv et weekly_2025.csv |
| Comment lire les quatre graphiques complémentaires ? | 16 | historical_figures, vue | Images 09 à 12 dans validation, après calcul des résultats |

Le script écrit les fichiers sous outputs. Le notebook écrit sous outputs_notebook. Le premier lit et vérifie le CSV de développement s'il existe, le second utilise la même vérification. Pour des données modifiées, créer un dossier de sortie distinct avec les options --data et --out. La validation figée utilise les séries intégrées. Les calculs ne lisent pas les prédictions déjà exportées.

## Un bilan par compartiment

Dans rhs, les états sont les nombres S, E, I, R et un compteur C. La somme des quatre premiers reste égale à N. Chacun des trois transferts est soustrait au stock de départ et ajouté au stock d'arrivée. C accumule les entrées dans I, sans participer au bilan de population. Le compteur commence à zéro à la date initiale.

La moyenne météo de chaque semaine fixe le taux de cette semaine entière. RK45 adapte les pas à l'intérieur des sept jours avec un maximum d’un jour. L'intégrateur redémarre avec le dernier état de la semaine précédente. Cette précaution place les discontinuités hebdomadaires aux bornes des intégrations. Un contrôle indépendant utilise DOP853 avec des fractions de population et un compteur remis à zéro chaque semaine.

Le flux cumulé E vers I est une approximation des débuts de symptômes. L'observation simulée vaut 0,40 fois la variation du compteur. Cette hypothèse ne permet pas de déduire la proportion réelle des infections déclarées. Les stocks sont des espérances continues et peuvent être non entiers.

## Exemple du dimanche 12 janvier 2025

Le 5 janvier, la première observation est de 245 cas. La règle d'initialisation donne E et I égaux à 612,5. Le 12 janvier, au début de la semaine 03, le compteur vaut 914,4265. Le 19 janvier il vaut 1 869,7621. Le nombre simulé pour la semaine du 12 janvier est donc 0,40 × (1 869,7621 − 914,4265), soit 382,13 cas. Le résidu par rapport aux 234 cas observés vaut +148,13. Le score utilise les 33 résidus, avec le signe simulé moins observé.

## Trois calculs qui répondent à trois questions

- Le TP du pensionnat divise la norme des résidus par celle des observations. Cette quantité relative vaut 0,33772 pour G+B en 2025.
- L'ajustement à 2024 minimise les écarts quadratiques après transformation par racine carrée de la valeur augmentée de un. Une pénalité limite l'amplitude des coefficients météo. La semaine 02 reste dans cette fonction objectif. Le test exploratoire qui l'enlève est dans functional_sensitivity.csv.
- Pour chaque transfert on retire la semaine d'initialisation du score, puis on calcule la racine de la moyenne des erreurs au carré en cas par semaine. La RMSE de G+B vaut 106,00 en 2025. Face à 263,71 pour la référence, la réduction est de 59,8 %.

La grille de développement comporte 32 configurations dans 11 familles. La grille courte de 20 configurations recoupe la première sur 18 choix. Le calcul mutualise les 34 configurations distinctes. Les 22 premières semaines 2024 comprennent le maximum. Les douze suivantes vérifient surtout la baisse. Les configurations dont le taux dépasse le seuil interne de 8 par jour sont signalées, sans écrêtage. Ce seuil est une règle de calcul du projet.

## Quelle validation retenir ?

Le résultat 2025 a influencé le choix de la formulation. Pour les saisons de 2010 à 2021, les paramètres, les centrages et les règles étaient fixés avant le calcul des scores. Chaque année utilise le premier compte de la semaine 02 et les valeurs météo de chaque semaine. La section 13 masque les observations suivantes pour vérifier que les trajectoires restent identiques. La comparaison porte sur des reconstitutions rétrospectives dans une même ville. Les 396 observations ne sont pas des essais indépendants.

Dans annual.csv, une réduction positive vaut 100 × (1 − RMSE météo / RMSE constante). Calculer la médiane des douze pourcentages donne 11,34505 %, soit 11,3 % à une décimale. On peut aussi réunir les 396 carrés des résidus pour mesurer l'amélioration globale, qui vaut 14,4 %. Les deux mesures ne pondèrent pas les années de la même façon.

## Vérification de l'édition du 30 décembre 2026

Le fichier verification.json donne les versions, les indicateurs calculés et les empreintes des CSV de référence. Les tests ponctuels ont aussi comparé les 24 CSV issus des deux exécutions, vérifié l'égalité des deux jeux de coefficients recalculés avec la copie figée et neutralisé les 33 comptes de chaque saison historique après initialisation. Les 23 tableaux de l'édition précédente sont inchangés. Le vingt-quatrième est le diagnostic d'influence. Les commandes de reproduction sont dans [README.md](README.md).

## Retrouver les graphiques du rapport

Les numéros de fichier suivent leur ordre de création. Le rapport les regroupe par question. La figure 1 vient du fichier 01, la 2 du 06, les 3 à 5 des fichiers 02 à 04, les 6 et 7 des fichiers 07 et 08, les 8 et 9 des fichiers 09 et 10, la 10 du 05 et les deux annexes des fichiers 11 et 12. Les noms 01 à 06 se trouvent dans le sous-dossier figures et les suivants dans validation.

Pour la figure 8, lire la différence entre le nombre simulé et le nombre observé. Si la courbe des écarts cumulés remonte, le modèle surestime les cas de la semaine, même si le cumul reste négatif. La figure 9 compare la taille des saisons et leurs maxima. En 2012, une erreur de date de seulement une semaine va de pair avec un maximum de 2 409 cas simulés contre 10 743 observés. Dans la figure 11, comparer les modèles à l'intérieur d'un même panneau avant de regarder les autres années. Dans la figure 12, la contribution compare des sommes de carrés et dépend fortement de la taille des vagues. Ces diagnostics ont été ajoutés après calcul des résultats et ne servent à aucun ajustement.
