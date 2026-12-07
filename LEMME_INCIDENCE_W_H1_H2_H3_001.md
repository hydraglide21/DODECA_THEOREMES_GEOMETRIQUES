Lemme d'incidence de W avec H1, H2 et H3

Projet : DODECA — Géométrie métrique

STATUT : DÉMONSTRATION MATHÉMATIQUE ÉTABLIE

1. Données antérieures

On dispose de trois espaces :

[
\dim H_1=\dim H_2=\dim H_3=6.
]

Les intersections deux à deux sont :

[
H_1\cap H_2=\operatorname{Vect}(M_{12}),
]

[
H_1\cap H_3=\operatorname{Vect}(M_{13}),
]

[
H_2\cap H_3=\operatorname{Vect}(M_{23}).
]

Les trois tenseurs sont non nuls et linéairement indépendants.

L'intersection triple est :

[
H_1\cap H_2\cap H_3={0}.
]

On définit :

[
W=\operatorname{Vect}(M_{12},M_{13},M_{23}),
\qquad \dim W=3.
]

2. Premier espace

Les tenseurs M12 et M13 appartiennent à H1.

Le tenseur M23 n'appartient pas à H1 : sinon, étant déjà dans H2 et H3, il appartiendrait à l'intersection triple, ce qui contredirait sa non-nullité.

Tout élément de W possède une écriture unique :

[
X=aM_{12}+bM_{13}+cM_{23}.
]

Si X appartient à H1, alors c=0.

Par conséquent :

[
\boxed{W\cap H_1=\operatorname{Vect}(M_{12},M_{13})}.
]

3. Deuxième espace

Les tenseurs M12 et M23 appartiennent à H2.

Le tenseur M13 n'appartient pas à H2, par le même argument utilisant l'intersection triple.

Ainsi :

[
\boxed{W\cap H_2=\operatorname{Vect}(M_{12},M_{23})}.
]

4. Troisième espace

Les tenseurs M13 et M23 appartiennent à H3.

Le tenseur M12 n'appartient pas à H3.

Ainsi :

[
\boxed{W\cap H_3=\operatorname{Vect}(M_{13},M_{23})}.
]

5. Dimensions et conclusion

Les trois tenseurs étant indépendants, les trois intersections calculées sont de dimension 2 :

[
\dim(W\cap H_1)=
\dim(W\cap H_2)=
\dim(W\cap H_3)=2.
]

La configuration d'incidence est donc :

- H1 contient les deux directions M12 et M13 ;
- H2 contient les deux directions M12 et M23 ;
- H3 contient les deux directions M13 et M23.

Les trois directions sont indépendantes dans W.

6. Statut scientifique

DÉJÀ CALCULÉ :

- indépendance des trois tenseurs ;
- non-nullité des trois intersections ;
- dimension des intersections deux à deux ;
- nullité de l'intersection triple.

DÉMONTRÉ ICI :

- description exacte de W intersecté avec chacun des trois espaces ;
- dimension 2 de chacune de ces intersections.

QUESTION OUVERTE :
La construction d'une application naturelle entre W et le secteur H-+ de dimension 3 reste à établir.

DOCUMENT COMPLÉMENTAIRE :
Aucun document antérieur n'est remplacé.
