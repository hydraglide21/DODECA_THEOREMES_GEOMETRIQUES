# Projecteurs spectraux de l'opérateur total — S3

## 1. Cadre géométrique

On considère les trois résidus R1, R2, R3 et leur espace
E_R = Vect(R1,R2,R3).

Le calcul exact donne :

G_R = d I_3

avec

d = 3265450061/541776936960.

Les trois résidus sont donc non nuls, indépendants et
orthogonaux deux à deux, de même norme.

## 2. Opérateur total

On définit :

A = P_ER P_H1 P_ER
  + P_ER P_H2 P_ER
  + P_ER P_H3 P_ER

sur E_R.

Le calcul rationnel exact donne les valeurs propres :

lambda_triv = 2 lambda_plus

lambda_std = (3 lambda_moins + lambda_plus)/2

avec :

lambda_moins =
3265450061/5696460160

lambda_plus =
33393132333125486651836785361706066207495743997
/
52160168042443694205561902198347478288746758400.

La valeur lambda_triv est simple.
La valeur lambda_std est de multiplicité 2.

Le polynôme caractéristique calculé est exactement égal
au polynôme prédit.

## 3. Projecteur sur la composante triviale

Le projecteur spectral exact est :

Pi_triv = (1/3) *
[ 1  1  1 ]
[ 1  1  1 ]
[ 1  1  1 ]

Son image est :

Vect(R1 + R2 + R3).

Son rang et sa trace valent 1.

## 4. Projecteur sur la composante standard

Le projecteur spectral exact est :

Pi_std = (1/3) *
[  2 -1 -1 ]
[ -1  2 -1 ]
[ -1 -1  2 ]

Son image est :

{a R1 + b R2 + c R3 : a+b+c=0}.

Son rang et sa trace valent 2.

## 5. Vérifications exactes exécutées

Les assertions SymPy donnent :

Pi_triv² = Pi_triv : True
Pi_std² = Pi_std : True
Pi_triv Pi_std = 0 : True
Pi_triv + Pi_std = I : True

Rang Pi_triv = 1
Rang Pi_std = 2

Identité des polynômes caractéristiques : True.

## 6. Décomposition géométrique

On obtient :

E_R = Vect(R1+R2+R3)
      direct_sum
      {aR1+bR2+cR3 : a+b+c=0}.

La décomposition est orthogonale puisque
G_R = d I_3.

La formule spectrale exacte est :

A = 2 lambda_plus Pi_triv
  + ((3 lambda_moins + lambda_plus)/2) Pi_std.

## 7. Statut

CALCULS RATIONNELS EXACTS EXECUTES.

Les matrices des projecteurs, leurs rangs,
leurs identités algébriques et le polynôme
caractéristique ont été vérifiés exactement.

Ce résultat concerne la construction géométrique
étudiée et ne constitue pas une affirmation
de généralité au-delà de ses hypothèses.

## 8. Fichiers de calcul associés

OPERATEUR_TOTAL_PROJECTIONS_S3_001.py
PROJECTEURS_SPECTRAUX_S3_001.py
AUDIT_W_HMOINSPLUS_001.py
