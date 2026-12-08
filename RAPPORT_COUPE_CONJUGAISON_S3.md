# GEODESIQUE, CONJUGAISON ET COUPURE — S3
Date : 2026-12-08

## 1. Objet

Cette sauvegarde complète les études précédentes de la famille
de plans P_theta dans Gr_2(E_std), avec dim(E_std)=4.

## 2. Géodésique

La base mobile vérifie exactement :

U.T U = I_2
U.T U' = 0
U'' = -U/4
U'.T U' = I_2/4

L'équation géodésique horizontale est :

U'' + U(U'.T U') = 0.

Le contrôle symbolique exécuté donne un résidu nul.

## 3. Angles principaux et distance

Les deux angles principaux entre les plans P_theta et P_phi
sont égaux :

alpha_1 = alpha_2
= arccos(abs(cos((phi-theta)/2))).

Sur le plus court arc, pour |phi-theta| <= pi :

d(P_theta,P_phi) = |phi-theta|/sqrt(2).

## 4. Premier point conjugué

L'opérateur de Jacobi le long de la géodésique possède
le spectre :

{0,0,0,1}

Les équations de Jacobi sont :
- trois directions plates : j''=0 ;
- une direction courbe : j''+j=0.

Le premier zéro positif d'un champ non nul de Jacobi
s'annulant à l'origine est pi.

Le premier point conjugué est donc atteint pour theta=pi,
avec multiplicité 1.

## 5. Point de coupure

Dans la grassmannienne réelle des 2-plans de R^4,
la distance est déterminée par les deux angles principaux,
chacun compris entre 0 et pi/2.

Notre famille atteint simultanément les deux angles pi/2
à theta=pi. Le plan obtenu est le complément orthogonal
du plan initial.

C'est le premier point de coupure sur cette géodésique.
Cette identification utilise la géométrie globale standard
de la grassmannienne, en plus des vérifications symboliques.

## 6. Retour périodique

Les contrôles exacts ont donné :

U_0.T U_pi = 0
P_0 P_pi = 0
P_2pi = P_0
U_2pi = -U_0.

La période du projecteur est 2*pi.

La longueur de la géodésique fermée est :

L = sqrt(2)*pi.

La distance jusqu'au premier point conjugué et de coupure est :

d = pi/sqrt(2).

## 7. Statut

CALCULS EXACTS EXECUTES :
- équation géodésique ;
- angles principaux à pi/2 et pi ;
- orthogonalité des plans à pi ;
- retour du projecteur à 2*pi ;
- opposition des bases à 2*pi.

RESULTAT GEOMETRIQUE :
- premier point conjugué : theta=pi, multiplicité 1 ;
- premier point de coupure : theta=pi ;
- retour au plan initial : theta=2*pi.

OUVERT :
- étude complète du lieu de coupure autour du plan orthogonal ;
- description de toutes les géodésiques minimisantes vers ce lieu.
