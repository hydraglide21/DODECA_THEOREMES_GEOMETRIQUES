# Lemme — Orthogonalité des composantes 1+2 dans W

Projet : DODECA — Géométrie métrique

STATUT : DEDUCTION CONDITIONNELLE
Non encore certifiée par un calcul autonome.

## 1. Données déjà établies

On considère :

W = Vect(M12, M13, M23), dim(W) = 3

Les trois tenseurs M12, M13 et M23 sont linéairement indépendants.

On pose :

S = M12 + M13 + M23

U = M12 - M13

V = M12 + M13 - 2 M23

L'action de S3 permute les trois tenseurs. La droite Vect(S)
est invariante et le plan Vect(U,V) est stable.

La décomposition représentationnelle obtenue est :

W = 1 + 2

## 2. Hypothèse métrique

Le produit géométrique est le produit de Frobenius des tenseurs,
intégré exactement sur le cube [-1/2,1/2]^3.

La déduction suppose que l'action de S3 est isométrique :

<Sigma X, Sigma Y> = <X,Y>

pour toute permutation Sigma de S3.

Cette propriété est attendue si l'action utilisée correspond
bien aux permutations spatiales simultanées des coordonnées
et indices tensoriels. Le cube est invariant par ces permutations.

Il reste à documenter explicitement cette identification
entre l'action des scripts et l'action géométrique isométrique.

## 3. Annulation des moyennes

Pour l'action de permutation sur M12, M13 et M23,
les vecteurs U et V appartiennent au sous-espace de somme
des coefficients nulle.

Ainsi :

Somme(Sigma U) = 0
Somme(Sigma V) = 0

où les sommes portent sur les six permutations de S3.

## 4. Déduction conditionnelle

S étant invariant et le produit supposé S3-invariant :

6 <S,U> = <S, Somme(Sigma U)> = 0

6 <S,V> = <S, Somme(Sigma V)> = 0

Donc :

<S,U> = 0
<S,V> = 0

Par conséquent :

Vect(S) est orthogonal à Vect(U,V).

## 5. Statut scientifique

DEJA CALCULE HISTORIQUEMENT :
- indépendance de M12, M13, M23 ;
- action des six permutations ;
- stabilité de la droite et du plan ;
- décomposition 1+2.

DEDUCTION CONSIGNEE ICI :
- orthogonalité de la composante invariante
  et du plan standard, sous l'hypothèse d'isométrie.

NON REVENDIQUE :
- aucun nouveau calcul exact de <S,U> et <S,V>
  n'est déclaré exécuté.

CONDITION RESTANTE :
- vérifier que l'action S3 des scripts est exactement
  l'action spatiale isométrique pour le produit de Frobenius
  intégré sur le cube.

Cette note conserve la déduction sans la présenter
prématurément comme un théorème entièrement certifié.

Principe de conservation :
nouveau fichier, aucun remplacement des anciens fichiers.
