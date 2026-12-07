Métrique exacte de W — Théorème 3

Projet : DODECA — Géométrie métrique

STATUT : CALCUL EXACT DE LA MATRICE DE GRAM

1. Base des trois tenseurs

On considère :

[
W=\operatorname{Vect}(M_{12},M_{13},M_{23})
]

avec :

[
F(a,b)=\frac52(a^4+b^4)
-\frac{65}{72}(a^2+b^2)+\frac{2285}{15552}.
]

Les tenseurs sont définis par leurs coefficients symétriques :

- (M_{12}) : positions (1,2) et (2,1), coefficient (F(x,y)) ;
- (M_{13}) : positions (1,3) et (3,1), coefficient (F(x,z)) ;
- (M_{23}) : positions (2,3) et (3,2), coefficient (F(y,z)).

2. Produit scalaire

Le produit géométrique est :

[
\langle M,N\rangle=
\int_{[-1/2,1/2]^3}
\sum_{i,j}M_{ij}(x)N_{ij}(x),dx.
]

Les trois tenseurs ont des supports matriciels disjoints.

Par conséquent :

[
\langle M_{12},M_{13}\rangle=
\langle M_{12},M_{23}\rangle=
\langle M_{13},M_{23}\rangle=0.
]

Leurs normes sont identiques par permutation des variables.

3. Intégrale exacte

Le calcul rationnel donne :

[
2\int_{-1/2}^{1/2}\int_{-1/2}^{1/2}
F(a,b)^2,da,db

\frac{8900719}{846526464}.
]

Ainsi, dans la base initiale :

[
G_M=
\frac{8900719}{846526464}
\begin{pmatrix}
1&0&0\
0&1&0\
0&0&1
\end{pmatrix}.
]

4. Changement de base

On pose :

[
S=M_{12}+M_{13}+M_{23},
]

[
U=M_{12}-M_{13},
]

[
V=M_{12}+M_{13}-2M_{23}.
]

Les produits scalaires sont :

[
\langle S,U\rangle=0,
\qquad
\langle S,V\rangle=0,
\qquad
\langle U,V\rangle=0.
]

Les normes exactes sont :

[
\langle S,S\rangle=
\frac{8900719}{282175488},
]

[
\langle U,U\rangle=
\frac{8900719}{423263232},
]

[
\langle V,V\rangle=
\frac{8900719}{141087744}.
]

La matrice de Gram est donc :

[
G_{(S,U,V)}=
\begin{pmatrix}
\frac{8900719}{282175488}&0&0\
0&\frac{8900719}{423263232}&0\
0&0&\frac{8900719}{141087744}
\end{pmatrix}.
]

5. Conclusion

La base ((S,U,V)) est orthogonale pour le produit géométrique.

Les trois termes diagonaux sont strictement positifs.

La forme bilinéaire est donc définie positive sur (W).

La décomposition :

[
W=\operatorname{Vect}(S)
\mathbin{\perp}
\operatorname{Vect}(U,V)
]

est confirmée par le calcul métrique direct.

6. Statut scientifique

DÉJÀ ÉTABLI :

- indépendance linéaire exacte des trois tenseurs ;
- action des six permutations de (S_3) ;
- décomposition représentationnelle (1+2).

CALCUL EXACT EFFECTUÉ :

- intégrale de (F^2) ;
- matrice de Gram dans la base initiale ;
- matrice de Gram dans la base ((S,U,V)) ;
- orthogonalité des trois vecteurs de cette base.

DOCUMENT COMPLÉMENTAIRE :
Ce fichier complète le lemme d'orthogonalité et sa certification.

Principe de conservation :
nouveau fichier, aucun remplacement des documents précédents.
