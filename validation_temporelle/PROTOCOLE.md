# Test temporel de Rio de Janeiro décidé avant le calcul des erreurs historiques

**LBRTI2102 · 24 décembre 2026 · État initial du code et des paramètres [c057eec](https://github.com/ADMDM/LBRTI2102_Projet_Dengue_Bresil/tree/c057eeca366a8a1dc49cfcb888c62e38525af0c0/revision_2024_2025)**

Ce document fixe les choix avant l’ouverture des résultats des autres années. Nous avons vérifié la disponibilité des lignes, des dates et des champs par année. Le choix du modèle G+B a déjà bénéficié de l’évaluation de 2025. Ce journal de projet ne constitue pas un préenregistrement institutionnel.

## Question et périmètre

Les deux versions du SEIR ajustées en 2024 donnent-elles des erreurs différentes sur d’autres années que 2024 et 2025, quand on connaît la météo et le premier compte hebdomadaire ?

- **Test principal.** Toutes les fenêtres complètes de 2010 à 2021 à Rio (IBGE 3304557), soit douze saisons de 34 semaines attendues dans les archives. Chaque année a le même poids dans le critère principal. Aucune exclusion selon la taille de l’épidémie. Pour une illustration à année unique, prendre 2021, la plus récente de ce bloc.
- **Complément.** 2022 et 2023 sont présentées séparément. Leurs totaux annuels figuraient dans les premières diapositives du projet, même si les trajectoires hebdomadaires de ces fenêtres n’ont pas servi à l’ajustement identifié. Les observations de 2025 restent un exemple exploratoire. Les scores de 2024 ne sont pas inclus dans le test.
- **Extension conditionnelle.** Si un extrait 2026 comparable et complet pour les deux séries est accessible, le décrire à part. Aucune interpolation ni comparaison de fenêtres partielles avec 33 semaines complètes.

## Entrées et modèle bloqués

1. Utiliser les séries municipales de cas probables par semaine de début des symptômes, de température et d’humidité (casos, temp_med, rel_humid_med) du millésime IMDC 2025 fourni. Joindre sur la ville, le dimanche et le code épidémiologique. Contrôler le recouvrement avec 2024 sans modifier les paramètres. N’accepter que les semaines 02 à 35 incluses, sans trou, doublon ou absence de valeur. Documenter toute exclusion.
2. Charger les ajustements « transfer » Constant et G+B des 34 semaines 2024 de revision_2024_2025/outputs/fits.json. Conserver les coefficients complets et les moyennes 2024, y compris pour les années antérieures. Conserver le retard nul, la réponse thermique de centre 28 et de largeur 6 degrés, la réponse à l’humidité d’échelle 8 points et la règle de contrôle du taux effectif. Aucun ajustement, nouveau choix de décalage, changement de modèle ou correction annuelle.
3. Reprendre N = 6 729 894, s0 = 0,20, rho = 0,40 et sigma = gamma = 0,20 par jour de l’exercice. À chaque année, appliquer la même initialisation à partir du compte de la semaine 02. Simuler les 34 semaines, sans mise à jour par les observations suivantes. Calculer les erreurs uniquement pour les semaines 03 à 35 incluses. La troisième référence répète le compte de la semaine 02 sur chacune des 33 suivantes.
4. Signaler tout échec du solveur ou du seuil initial, sans le remplacer par une trajectoire corrigée. Si une paire manque, ne pas annoncer un résultat sur 12 paires. Contrôler la conservation, la positivité et la reproduction des sorties 2025 du code figé.

## Critères annoncés

Pour chaque année et chaque modèle, calculer la racine de la moyenne des carrés des erreurs (RMSE), en cas par semaine. Le gain annuel est 100 × (1 − RMSE météo / RMSE constant). Une valeur positive favorise G+B.

**Critère principal** — Médiane des gains annuels sur 2010–2021. Publier aussi les douze comparaisons et le nombre de gains stricts. Si la médiane est négative ou nulle, ne pas conclure à un avantage typique. Si la RMSE du dénominateur est nulle, signaler le cas et ne pas définir le ratio.

**Compléments descriptifs** — Gain par rapport au premier compte maintenu, nombre de saisons gagnées face aux deux références, RMSE regroupée sur toutes les semaines, erreur absolue moyenne, biais, cumuls, décalage et hauteur des maxima, comparaison des 12 premières et 21 dernières semaines évaluées. Les années de forte incidence pèsent davantage dans la RMSE regroupée. Ne pas traiter les semaines comme indépendantes. Ne pas utiliser ces erreurs pour ajuster la méthode.

Les années sont tenues à l’écart de l’ajustement documenté. Le test reste rétrospectif, dans la même ville et avec la météo réellement observée. La météo de la semaine courante et le premier compte rendent les trajectoires conditionnelles. Cette étude ne démontre ni causalité, ni prévision en temps réel, ni indépendance statistique des années.

## Empreintes SHA-256

- Archive Sprint 2025 fournie, 38020df4680f63c7caac929cd30632da199ae7582e6d5465477111f7069c6558
- Script du projet, 3c7725a049cfe2c9ab7a7896e76d29ca4a1d06d26159ad256fdca3667134597f
- Ajustements complets, a233bf0a805daea32408b80bde74759d45f6f50ef5de3e757f236673d09465e5
