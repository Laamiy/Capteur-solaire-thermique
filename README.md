# Modélisation Numérique d'un Capteur Solaire Thermique à Double Vitrage

Ce projet implémente un modèle nodal transitoire pour simuler le comportement thermique d'un capteur solaire à air. Le système est résolu via une matrice de conductance thermique permettant de coupler les échanges par rayonnement, convection et conduction.

## Description du Système Nodal

Le modèle divise le capteur en 8 nœuds physiques. Pour chaque nœud, l'équation de bilan thermique est régie par l'équation différentielle suivante :

$$M_i C_{p,i} \frac{dT_i}{dt} = \sum Q_{in} - \sum Q_{out} + S_i$$

Où :
* $M_i C_{p,i}$ représente la capacité thermique du nœud.
* $\sum Q$ représente la somme des échanges convectifs et radiatifs avec les nœuds adjacents.
* $S_i$ est le flux solaire net absorbé par le nœud.



## Formulations Mathématiques Clés

### 1. Bilan de l'Absorbeur (Nœud 5)
L'absorbeur constitue l'élément central du transfert. Il reçoit le flux solaire après atténuation par les vitres et cède sa chaleur au fluide caloporteur :

$$S_{abs} = \tau_v \alpha_{abs} G$$
$$Q_{conv,f} = h_f (T_{abs} - T_{fluide})$$

Le coefficient de convection forcée dans le canal $h_f$ est modélisé par la corrélation :
$$h_f = 5.7 + 3.8 \cdot v_{fluide}$$

### 2. Rendement Thermique ($\eta$)
Le rendement instantané du capteur est calculé par le rapport entre le gain utile et le rayonnement incident :

$$\eta = \frac{\dot{m} C_p (T_{fluide, out} - T_{amb})}{G \cdot A}$$



### 3. Transfert vers la Voûte Céleste
Les pertes radiatives de la vitre supérieure vers l'environnement sont calculées en utilisant la température du ciel de Swinbank :

$$T_{sky} = 0.0552 \cdot T_{amb}^{1.5}$$
$$Q_{rad, ciel} = \sigma \epsilon_{v} (T_{v1}^4 - T_{sky}^4)$$

## Structure du Projet

* **main.m** : Script principal gérant la boucle temporelle, la construction de la matrice de conductance et la résolution du système $[A][T] = [C]$.
* **irradiation.m** : Module de calcul de l'irradiation globale, diffuse et directe sur plan incliné.
* **fluxabs.m** : Calcul des coefficients de transmission et d'absorption par la méthode des milieux multicouches.
* **resistance.m** : Fonction de calcul dynamique des coefficients d'échange $h_r$ (radiatif) et $h_c$ (convectif) en fonction des températures de chaque nœud.
* **exporter_logs.m** : Fonction d'archivage des données simulées au format texte (.txt).

## Utilisation

1. Configurer les paramètres géométriques (surface $A$, épaisseur des vitres, hauteur du canal) dans le script `main.m`.
2. Définir les conditions météorologiques (température ambiante $T_{amb}$ et vitesse du vent $V_v$).
3. Lancer la simulation pour générer les profils thermiques et les journaux de bord.

## Analyse des Résultats

Le simulateur génère des graphiques permettant d'analyser l'écart thermique $\Delta T = T_{abs} - T_{fluide}$. Ce gradient est un indicateur critique de la performance de l'échangeur : un écart réduit indique une meilleure extraction de la chaleur par le fluide. Pour une configuration standard, le modèle valide un rendement moyen proche de 60%.

---
*Projet de Recherche - Simulation Thermique - Support de Thèse - 2026*
