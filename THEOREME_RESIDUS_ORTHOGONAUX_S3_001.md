# Théorème — Orthogonalité exacte des trois résidus associés à H1, H2 et H3

## 1. Construction

On considère les trois espaces :
- H1 = base rationnelle initiale ;
- H2 = (12)H1 ;
- H3 = (132)H1.

On considère les tenseurs M12, M13 et M23, et les projections
orthogonales pour le produit scalaire géométrique exact intégré
sur le cube [-1/2,1/2]^3.

Les trois résidus sont définis par :

R1 = M23 - P_H1(M23)
R2 = M13 - P_H2(M13)
R3 = M12 - P_H3(M12)

## 2. Contrôles exacts

Les déterminants des trois matrices de Gram des bases sont égaux :

det(G_H1) = det(G_H2) = det(G_H3)

= 22214730649008011437594122906884368241699
  / 2781212175425139473273314553099203725626572800000000

Les transports calculés exactement donnent :

P_H2(M13) = (12) P_H1(M23)
P_H3(M12) = (132) P_H1(M23)

R2 = (12)R1
R3 = (132)R1

Les quatre égalités de transport ont été vérifiées exactement.

## 3. Théorème d'orthogonalité

La matrice de Gram des trois résidus est exactement :

G_R = d I_3

où

d = 3265450061/541776936960.

Ainsi :

<R1,R1> = <R2,R2> = <R3,R3> = d

et

<R1,R2> = <R1,R3> = <R2,R3> = 0.

Le déterminant du Gram est :

det(G_R) =
34820029863687619009718576981
/
159023585221330163224277246017536000.

Il est strictement positif. Le rang du Gram est 3.

## 4. Conséquences géométriques

Les trois résidus sont non nuls, deux à deux orthogonaux
et de même norme.

Ils sont donc linéairement indépendants et forment une base
orthogonale de leur espace engendré :

E_R = span(R1,R2,R3).

La géométrie métrique de cette base est celle de trois axes
orthogonaux de même longueur.

## 5. Portée et limites

Les égalités de transport établissent que R2 et R3 sont les
images de R1 par les permutations indiquées.

La matrice de Gram est compatible avec la représentation
de permutation de S3, qui se décompose en une composante
de dimension 1 et une composante de dimension 2.

La vérification complète de l'action de tous les éléments
de S3 sur les trois résidus reste un contrôle distinct :
elle ne doit pas être confondue avec le seul calcul du Gram.

## 6. Statut

Résultats établis par calcul rationnel exact :
- trois projections orthogonales calculées ;
- trois transports vérifiés ;
- trois normes carrées égales ;
- trois produits scalaires croisés nuls ;
- rang du Gram égal à 3 ;
- déterminant du Gram strictement positif.

Aucune approximation numérique n'est utilisée pour ces
égalités.

Script de calcul :
RESIDUS_S3_PROJECTIONS_H123_001.py

Rapport de calcul :
RESIDUS_S3_PROJECTIONS_H123_001.txt
