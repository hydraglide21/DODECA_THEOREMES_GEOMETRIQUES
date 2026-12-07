# Certification — Orthogonalité des composantes 1+2 dans W

Projet : DODECA — Géométrie métrique

STATUT : DEMONSTRATION MATHEMATIQUE ETABLIE
Fondée sur l'action exacte de S3 et l'invariance du produit géométrique.

## 1. Données établies antérieurement

On considère :

W = Vect(M12, M13, M23), dim(W) = 3

Les trois tenseurs sont linéairement indépendants.

On pose :

S = M12 + M13 + M23
U = M12 - M13
V = M12 + M13 - 2 M23

L'action des six permutations de S3 a été vérifiée
dans les scripts historiques :

- ACTION_S3_TENSEURS_H6.py
- DECOMPOSITION_S3_H6.py

La droite Vect(S) est invariante.
Le plan Vect(U,V) est stable.

## 2. Définition de l'action

Pour une permutation pi, soit P sa matrice de permutation.

L'action utilisée dans le script est :

(pi M)(x) = P M(pi x) P^T

Cette action permute simultanément les variables
et les indices tensoriels.

## 3. Invariance du produit géométrique

Le produit étudié est :

<M,N> = integral_cube sum(i,j) M_ij(x) N_ij(x) dx

avec le cube :

[-1/2,1/2]^3

Comme P est une matrice de permutation :

P^T P = I

La conjugaison simultanée conserve le produit
de Frobenius :

<P A P^T, P B P^T>_F = <A,B>_F

La permutation des variables conserve le cube
et le volume.

Par changement de variables :

<pi M, pi N> = <M,N>

L'action de S3 est donc isométrique.

## 4. Annulation des moyennes

L'action permute les trois tenseurs M12, M13, M23.

Chaque tenseur apparaît exactement deux fois
dans la somme des six images d'un tenseur.

Les coefficients de U sont (1,-1,0).
Ceux de V sont (1,1,-2).

Dans les deux cas, la somme des coefficients est nulle.

Il en résulte :

Somme(pi U) = 0
Somme(pi V) = 0

où pi parcourt S3.

## 5. Orthogonalité

S est invariant sous S3.

Par invariance du produit :

6 <S,U> = <S, Somme(pi U)> = 0

6 <S,V> = <S, Somme(pi V)> = 0

Donc :

<S,U> = 0
<S,V> = 0

Ainsi :

Vect(S) est orthogonal à Vect(U,V).

## 6. Conclusion

La décomposition représentationnelle :

W = Vect(S) + Vect(U,V)

est une décomposition orthogonale :

W = Vect(S) orthogonalement somme Vect(U,V)

Les dimensions sont :

3 = 1 + 2

## 7. Statut des vérifications

DEJA CALCULE :
- indépendance exacte de M12, M13, M23 ;
- action exacte des six permutations ;
- invariance de S ;
- stabilité du plan Vect(U,V).

DEMONTRÉ ICI :
- isométrie de l'action S3 pour le produit géométrique ;
- annulation des moyennes de U et V ;
- orthogonalité des deux composantes.

NON EFFECTUE :
- aucun nouveau calcul intégral direct de <S,U>
  ou <S,V> n'est revendiqué.

DOCUMENT COMPLEMENTAIRE :
Le lemme conditionnel initial est conservé sans modification.
Cette certification en établit la condition métrique.

Principe de conservation :
nouveau fichier, aucun remplacement des anciens fichiers.
