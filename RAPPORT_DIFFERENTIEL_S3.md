# COMPLEMENT DIFFERENTIEL — GEOMETRIE S3
Date : 2026-12-08

## 1. Objet

Ce dossier complète la sauvegarde :
SAUVEGARDE_GEOMETRIE_S3_PLANS_20261208

Il étudie la variation différentielle de la famille de plans
P_theta,+ construite dans le secteur standard E_std de dimension 4.

Les calculs sont exacts et symboliques avec SymPy.

## 2. Base orthonormale mobile

U_theta = U_plus cos(theta/2)
          + U_moins Psi sin(theta/2)

avec :
Psi = [[0,-1],[1,0]]

Les contrôles ont confirmé :

U_theta^T U_theta = I_2
U_theta^T U'_theta = 0
U''_theta = -U_theta/4

Norme de Frobenius :

||U'_theta||_F^2 = 1/2.

## 3. Projecteur mobile

P_theta = U_theta U_theta^T.

Contrôles exacts :

P_theta^T = P_theta
P_theta^2 = P_theta
Trace(P_theta) = 2
P_theta P_std = P_theta

Le projecteur est donc de rang 2 et son image est incluse
dans le secteur standard.

## 4. Vitesse et accélération

Les calculs symboliques ont donné :

||P'_theta||_F^2 = 1
||P''_theta||_F^2 = 1

La vitesse dans l'espace des matrices est donc constante,
égale à 1.

## 5. Equation différentielle

Identité exacte :

P''_theta + P_theta = P_std/2.

En définissant le projecteur centré :

Q_theta = P_theta - P_std/2,

on obtient :

Q''_theta = -Q_theta.

C'est l'équation d'un mouvement harmonique circulaire
dans l'espace vectoriel des matrices muni du produit
scalaire de Frobenius.

Norme du projecteur centré :

||Q_theta||_F^2 = 1.

La trajectoire est un cercle de rayon 1 dans cet espace.

## 6. Courbure

Avec la formule de courbure d'une courbe régulière
dans un espace euclidien :

kappa =
sqrt( ||P'||² ||P''||² - <P',P''>² ) / ||P'||³.

Les contrôles donnent :

<P',P''> = 0
||P'||² = 1
||P''||² = 1

Donc :

kappa = 1.

## 7. Statut

CALCULS EXACTS EXECUTES :
- dérivée première de U ;
- dérivée seconde de U ;
- orthonormalité de U ;
- projecteur symétrique et idempotent ;
- trace et rang du projecteur ;
- vitesse et accélération de P ;
- équation Q'' = -Q ;
- courbure égale à 1.

INTERPRETATION :
Les projecteurs centrés décrivent un cercle de rayon 1,
parcouru à vitesse constante dans l'espace des matrices.

OUVERT :
Le raccordement de cette géométrie abstraite à la mécanique
du dodécaèdre physique reste à démontrer.
