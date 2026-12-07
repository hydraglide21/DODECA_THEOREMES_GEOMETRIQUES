# Théorème — Action complète de S3 sur les trois résidus

## 1. Cadre

On considère les trois résidus R1, R2, R3 issus des projections
orthogonales de M23, M13 et M12 sur H1, H2 et H3.

Le produit scalaire est celui obtenu par intégration exacte
sur le cube [-1/2,1/2]^3.

## 2. Résultats métriques établis

La matrice de Gram des trois résidus est :

G_R = d I_3

avec

d = 3265450061/541776936960.

Les résidus sont donc non nuls, deux à deux orthogonaux
et de même norme.

Le rang de leur Gram est 3. Ainsi :

dim(span(R1,R2,R3)) = 3.

## 3. Action des six permutations

Le calcul rationnel exact vérifie les actions suivantes :

Identité :
R1 -> R1 ; R2 -> R2 ; R3 -> R3

(23) :
R1 -> R1 ; R2 -> R3 ; R3 -> R2

(12) :
R1 -> R2 ; R2 -> R1 ; R3 -> R3

(123) :
R1 -> R2 ; R2 -> R3 ; R3 -> R1

(132) :
R1 -> R3 ; R2 -> R1 ; R3 -> R2

(13) :
R1 -> R3 ; R2 -> R2 ; R3 -> R1

Pour chacune des six permutations, le script vérifie
également la préservation du produit scalaire sur les
trois résidus.

Les six actions sont vérifiées exactement.

## 4. Caractère

Les traces des six transformations sont :

- identité : 3 ;
- chaque transposition : 1 ;
- chaque cycle de longueur 3 : 0.

Le caractère est donc celui de la représentation naturelle
de permutation de S3 sur trois objets.

## 5. Décomposition

L'espace E_R = span(R1,R2,R3) se décompose en somme
orthogonale de deux sous-espaces invariants :

E_R = L ⊕ V

où

L = span(R1 + R2 + R3)

et

V = {aR1+bR2+cR3 : a+b+c=0}.

On a dim(L)=1 et dim(V)=2.

La droite L porte la représentation triviale.
Le plan V porte la représentation irréductible de dimension 2
de S3.

Par conséquent :

E_R ≅ 1 ⊕ 2.

## 6. Portée

Le calcul établit une réalisation orthogonale de la
représentation naturelle de S3 dans l'espace des résidus.

Cette conclusion concerne E_R. Elle ne signifie pas que
l'action de S3 sur tout l'espace ambiant est décrite par
cette seule représentation.

## 7. Statut

Établi par calcul rationnel exact :
- reconstruction des trois résidus ;
- vérification des six permutations ;
- identification exacte des images ;
- préservation du produit scalaire sur E_R ;
- caractère (3,1,0) ;
- décomposition 1 ⊕ 2.

Script :
ACTION_COMPLETE_S3_RESIDUS_001.py

Rapport :
ACTION_COMPLETE_S3_RESIDUS_001.txt
