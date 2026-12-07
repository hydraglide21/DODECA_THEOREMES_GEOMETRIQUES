Représentation exacte de S3 dans W — Théorème 3

Projet : DODECA — Géométrie métrique

STATUT : MATRICES EXACTES DÉDUITES DE L'ACTION DES PERMUTATIONS

1. Base et métrique

On considère :

[
W=\operatorname{Vect}(M_{12},M_{13},M_{23})
]

et la base :

[
S=M_{12}+M_{13}+M_{23},
]

[
U=M_{12}-M_{13},
]

[
V=M_{12}+M_{13}-2M_{23}.
]

On pose :

[
c=\frac{8900719}{846526464}.
]

La matrice de Gram exacte dans la base ((S,U,V)) est :

[
G=c
\begin{pmatrix}
3&0&0\
0&2&0\
0&0&6
\end{pmatrix}.
]

2. Deux transpositions génératrices

On note (\tau_{12}) l'échange des indices 1 et 2, et (\tau_{23}) l'échange des indices 2 et 3.

Dans la convention où les colonnes donnent les coordonnées des images des vecteurs de base, leurs matrices sont :

[
A_{12}=
\begin{pmatrix}
1&0&0\
0&\frac12&\frac32\
0&\frac12&-\frac12
\end{pmatrix}
]

et

[
A_{23}=
\begin{pmatrix}
1&0&0\
0&-1&0\
0&0&1
\end{pmatrix}.
]

Ces matrices fixent la direction (S) et préservent le plan (\operatorname{Vect}(U,V)).

3. Relations exactes de S3

Les identités sont :

[
A_{12}^2=I,
\qquad
A_{23}^2=I,
]

[
(A_{12}A_{23})^3=I.
]

Ce sont les relations de présentation de (S_3) par deux transpositions génératrices.

L'action obtenue est donc une représentation de (S_3) sur (W).

4. Conservation de la métrique

Les deux générateurs vérifient :

[
A_{12}^{T}GA_{12}=G,
]

[
A_{23}^{T}GA_{23}=G.
]

La représentation est donc orthogonale pour le produit géométrique défini sur (W).

Sur le plan (\operatorname{Vect}(U,V)), la métrique est proportionnelle à :

[
\begin{pmatrix}2&0\0&6\end{pmatrix}.
]

Les transpositions y agissent comme des réflexions métriques. Le produit de deux générateurs distincts est une rotation d'ordre 3, d'angle (120^\circ) ou (-120^\circ), selon le sens choisi.

5. Caractère de la représentation

Les traces des trois types d'éléments sont :

Classe| Nombre d'éléments| Trace
Identité| 1| 3
Transpositions| 3| 1
Cycles d'ordre 3| 2| 0

Le caractère est :

[
\chi=(3,1,0).
]

Il est la somme du caractère trivial et du caractère de la représentation standard de dimension 2 de (S_3).

Ainsi :

[
\boxed{W\simeq\mathbf 1\oplus\mathbf 2.}
]

La décomposition est :

[
W=\operatorname{Vect}(S)
\mathbin{\perp}
\operatorname{Vect}(U,V).
]

6. Conclusion du complément

La structure de (W) est décrite par :

- une direction invariante de dimension 1 ;
- un plan invariant de dimension 2 ;
- une action exacte de (S_3) ;
- une métrique positive conservée par cette action ;
- le caractère ((3,1,0)).

7. Statut scientifique

DÉJÀ CALCULÉ :

- indépendance des trois tenseurs ;
- action des six permutations dans la base des tenseurs ;
- matrice de Gram exacte.

DÉDUIT ALGÉBRIQUEMENT :

- matrices des deux transpositions dans la base ((S,U,V)) ;
- relations de présentation de (S_3) ;
- conservation de la matrice de Gram ;
- caractère et décomposition en représentations irréductibles.

NON REVENDIQUÉ :

- aucun nouveau script d'audit n'a été exécuté pour ce document ;
- aucun lien entre cette représentation et les espaces (H_1,H_2,H_3) n'est encore démontré.

DOCUMENT COMPLÉMENTAIRE :
Ce fichier ne remplace aucun des trois documents précédents.
