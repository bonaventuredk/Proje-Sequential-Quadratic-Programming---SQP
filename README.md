# Projet SQP - Optimisation de la trajectoire d'un lanceur spatial

## Auteurs
- **Bonaventure DOHEMETO**
- **Sofian TALIBI**


**Sorbonne Université**  
Année académique 2025–2026

---
## Rendu final du projet

![Apercu du rendu rendu final](pdf2.png)


---

## Résumé du projet

Ce projet a pour objectif de dimensionner un lanceur spatial à trois étages et d'optimiser sa trajectoire afin de placer une charge utile de **1250 kg** sur une orbite circulaire à **200 km** d'altitude. Pour cela, nous avons développé un algorithme d'optimisation non linéaire sous contraintes de type **SQP (Sequential Quadratic Programming)**. Cet algorithme est utilisé pour résoudre deux sous‑problèmes couplés :

1. **L'étagement** : déterminer la répartition optimale des masses d'ergols pour minimiser la masse totale au décollage sous contrainte de vitesse propulsive.
2. **La trajectoire** : trouver la loi de pilotage (angles d'incidence) qui maximise la vitesse finale tout en respectant l'altitude et l'horizontalité de l'orbite.

Une boucle itérative entre ces deux problèmes permet de converger vers la configuration optimale du lanceur.

---

## Structure du projet

Tous les fichiers sources sont écrits en MATLAB.

### Fichiers principaux de l'optimiseur SQP

| Fichier               | Description |
|-----------------------|-------------|
| `SQP.m`               | Implémentation principale de l'algorithme SQP. Gère les itérations, la mise à jour du Hessien, la résolution du QP, la recherche linéaire et les tests de convergence. |
| `SolutionPQ.m`        | Résolution analytique du sous‑problème quadratique (QP) linéairement contraint. Calcule la direction de descente `dQP` et les multiplicateurs `lambdaQP`. |
| `Hessien.m`           | Met à jour l'approximation du Hessien du Lagrangien par les formules BFGS (`init=1`) ou SR1 (`init=2`). |
| `Gradient.m`          | Calcule les gradients de la fonction objectif et des contraintes par différences finies. |
| `Armijo.m`            | Recherche linéaire avec condition d’Armijo pour garantir une décroissance suffisante de la fonction de mérite. Gère également la projection sur les bornes. |
| `Merite.m`            | Fonction de mérite utilisée dans la recherche linéaire : `F = f(x) + ρ * sum(|c(x)|)`. |
| `ProjectionBornes.m`  | Projette un vecteur sur les bornes inférieure et supérieure. |
| `matdefpos.m`         | Rend une matrice symétrique définie positive (si nécessaire) par ajout d’un multiple de l’identité. |

### Fonctions objectif / contrainte pour les différents problèmes

| Fichier                   | Description |
|---------------------------|-------------|
| `f0.m`                    | Problème quadratique simple (test) : `min x1²+x2²` sous `x1+x2=1`. |
| `fc_MHW4D.m`              | Problème académique MHW4D (5 variables, 3 contraintes) utilisé pour valider l’optimiseur. |
| `fc_Ariane1.m`            | Problème d’étagement d’Ariane 1 (données réelles) pour validation supplémentaire. |
| `fc_etagement.m`          | Problème d’étagement pour la mission actuelle (charge utile 1250 kg, vitesse propulsive déduite de l’orbite). |
| `fc_etagement_boucle.m`   | Version utilisée dans la boucle de dimensionnement : la vitesse cible `Vp` est passée en variable globale pour être ajustée itérativement. |
| `fc_trajectoire.m`        | Fonction objectif/contrainte pour l’optimisation de trajectoire. Elle appelle le simulateur, calcule la vitesse finale (transformée en coût à minimiser) et les contraintes d’altitude et de vitesse radiale. |

### Simulation de la trajectoire

| Fichier                           | Description |
|-----------------------------------|-------------|
| `Eq_Mouvement.m`                  | Équations différentielles du mouvement (dérivée de l’état). Utilisée par `ode45`. Prend en compte la gravité, la traînée atmosphérique et la poussée orientable. |
| `simuler_trajectoire_complete.m`  | Simule la trajectoire complète du lanceur sur les trois étages en concaténant les appels à `ode45`. Retourne le temps et l’état complet. |
| `rejouer_simu.m`                  | Fonction utilitaire qui rejoue une trajectoire avec des angles donnés et retourne l’altitude finale, la vitesse radiale et la vitesse totale. Utilisée pour évaluer rapidement une solution. |

### Scripts d’exécution (tests et boucle principale)

| Script                | Rôle |
|-----------------------|------|
| `TEST0.m`             | Test minimal sur un problème quadratique à 2 variables. |
| `TEST1_MHW4D.m`       | Validation de l’optimiseur sur le problème MHW4D. |
| `TEST2_ARIANE1.m`     | Validation sur le problème d’étagement d’Ariane 1. |
| `TEST3_etagement.m`   | Optimisation de l’étagement pour la mission (masse utile 1250 kg). |
| `TEST4_trajectoire_simulation.m` | Simulation d’une trajectoire avec des angles fixes (test du simulateur). |
| `TEST5_LANCEUR.m`     | **Boucle de dimensionnement complète** : itère entre l’optimisation de l’étagement et celle de la trajectoire jusqu’à convergence de la vitesse finale vers la vitesse orbitale. C’est le script principal à exécuter pour obtenir les résultats finaux. |

---

## Résultats obtenus

Après exécution de `TEST5_LANCEUR.m`, la boucle converge en **3 itérations globales**. Les résultats finaux sont les suivants :

### Configuration du lanceur (masses)

| Étage | Masse d'ergols (kg) | Masse structure (kg) | Masse totale étage (kg) |
|------|---------------------|----------------------|--------------------------|
| 1    | 23 152              | 2 315                | 25 467                   |
| 2    | 10 742              | 1 611                | 12 353                   |
| 3    | 4 620               | 924                  | 5 544                    |
| **Charge utile** | – | – | **1 250** |
| **Total décollage** | | | **44 614** |

### Loi de pilotage optimale (angles d’incidence)

| Phase | Angle (rad) | Angle (deg) |
|-------|-------------|-------------|
| Lancement (θ₀) | 0.1147 | 6,5° |
| Étage 1 (θ₁)   | -0.0667 | -3,8° |
| Étage 2 (θ₂)   | 0.2163 | 12,6° |
| Étage 3 (θ₃)   | 0.1605 | 9,2° |

### Performances finales

- **Altitude atteinte** : 200,02 km (précision < 20 m)
- **Vitesse orbitale** : 7 789,63 m/s (excès de 5,37 m/s par rapport à la cible 7 784 m/s)
- **Vitesse radiale** : ≈ 0 m/s (injection horizontale)
- **Durée totale du vol** : 557,45 s
- **Pertes réelles** (gravité + traînée) : 1 601 m/s (environ 20,6 % de la vitesse orbitale)

Ces résultats confirment que le lanceur de **44,6 tonnes** est parfaitement dimensionné pour la mission.

---

## Utilisation

### Prérequis
- MATLAB (version récente) avec les fonctions standards (`ode45`, etc.).
- Aucune toolbox supplémentaire n’est requise.

### Étapes recommandées

1. **Valider l’optimiseur** : exécutez `TEST1_MHW4D` et `TEST2_ARIANE1` pour vérifier le bon fonctionnement du SQP.
2. **Optimiser l’étagement seul** : lancez `TEST3_etagement` pour obtenir une première répartition des masses (avec une estimation grossière des pertes).
3. **Tester le simulateur** : exécutez `TEST4_trajectoire_simulation` avec des angles arbitraires pour visualiser le comportement du modèle.
4. **Lancer la boucle complète** : exécutez `TEST5_LANCEUR`. Ce script effectue automatiquement les itérations entre étagement et trajectoire. À la fin, il affiche un tableau récapitulatif et génère quatre graphiques (altitude, vitesse, masse, trajectoire 2D).

**Remarque** : La boucle peut prendre quelques minutes. Les paramètres (tolérances, nombre d’itérations, facteur de correction des pertes) sont modifiables directement dans le script.

---

## Remarques complémentaires

- Le code utilise des **variables globales** pour partager les masses, les paramètres physiques et la vitesse cible entre les fonctions. Cela simplifie l’interface mais nécessite de bien les déclarer dans chaque fonction qui les utilise.
- La fonction `fc_trajectoire` applique un **scaling** (normalisation) sur le coût et les contraintes pour faciliter la convergence du SQP.
- L’intégrateur `ode45` est paramétré avec `MaxStep = 1.0` pour lisser les variations brusques et permettre un calcul de gradient propre.

Pour toute question ou amélioration, veuillez contacter les auteurs.

--- 
