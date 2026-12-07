# LEMME D'ORBITE ET DE STABILISATEUR DE LA DROITE COMMUNE — W / H_-+ — 001

## 1. Cadre

On considère les trois tenseurs indépendants :

M12, M13, M23

qui engendrent :

W = Vect(M12, M13, M23).

Le groupe S3 agit sur ces tenseurs par permutation des indices.

Le calcul exact de l'intersection avec H_-+ a établi :

W inter H_-+ = Vect(X1)

avec l'identité exacte :

X1 = M12 + M13 = V1 + V3.

## 2. Orbite de la direction commune

On définit :

X1 = M12 + M13
X2 = M12 + M23
X3 = M13 + M23

Sous l'action de S3, ces trois tenseurs sont permutés entre eux.

Leurs coordonnées dans la base (M12, M13, M23) sont :

X1 = (1,1,0)
X2 = (1,0,1)
X3 = (0,1,1)

La matrice de coordonnées est :

[1  1  0]
[1  0  1]
[0  1  1]

Son déterminant vaut -2, donc les trois tenseurs sont
linéairement indépendants et constituent une base de W.

## 3. Stabilisateur de la droite

La transposition (23) échange M12 et M13 :

(23) X1 = X1.

Les deux autres transpositions déplacent X1 vers X2 ou X3,
qui ne sont pas proportionnels à X1.

Ainsi :

Stab_S3(Vect(X1)) = {e, (23)}.

La droite commune possède une orbite de trois droites sous S3.

## 4. Conséquence représentationnelle

La base (X1, X2, X3) est permutée comme les trois sommets
d'un ensemble à trois éléments.

La représentation de permutation de dimension trois se
décompose sur Q en :

W = 1 + 2.

En outre :

X1 + X2 + X3 = 2(M12 + M13 + M23) = 2S.

La droite engendrée par S est la composante invariante.
Le plan des combinaisons de somme nulle est la composante
de dimension deux.

## 5. Conclusion

La droite commune entre W et H_-+ est une direction
particulière de W, fixée par une transposition de S3.

Son orbite sous S3 fournit trois directions indépendantes
qui engendrent tout W.

On obtient un lien explicite entre :

- les intersections H_i inter H_j ;
- le secteur géométrique H_-+ ;
- la représentation rationnelle 1 + 2 de S3.

STATUT :
Déduction mathématique exacte à partir des identités et des
calculs rationnels déjà établis. Aucun nouveau calcul numérique
n'est requis.

LIMITE :
Ce lemme n'identifie pas W à H_-+.
Leur intersection reste exactement de dimension un.
