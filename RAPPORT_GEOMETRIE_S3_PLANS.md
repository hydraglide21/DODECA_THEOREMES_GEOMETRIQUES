# SAUVEGARDE — GEOMETRIE S3 ET FAMILLE DE PLANS
Date : 2026-12-08

## 1. Objet

Construction exacte sur R^6 à partir de l'action régulière de S3
sur six étiquettes.

Décomposition :
R^6 = E_triv + E_signe + E_plus + E_moins

Dimensions : 1 + 1 + 2 + 2.

Pstd = Pplus + Pminus, rang 4.

Attention : les six vecteurs géométriques initiaux sont dans R^2.
La représentation de dimension 6 est l'espace formel des coefficients
des six étiquettes.

## 2. Opérateurs K, J6 et L

K = Pplus - Pminus.

Matrice K :

1/3 * [
[ 0, 0, 0,-1, 2,-1],
[ 0, 0, 0,-1,-1, 2],
[ 0, 0, 0, 2,-1,-1],
[-1,-1, 2, 0, 0, 0],
[ 2,-1,-1, 0, 0, 0],
[-1, 2,-1, 0, 0, 0]
]

Matrice J6 :

sqrt(3)/3 * [
[ 0, 0, 0, 1, 0,-1],
[ 0, 0, 0,-1, 1, 0],
[ 0, 0, 0, 0,-1, 1],
[ 1,-1, 0, 0, 0, 0],
[ 0, 1,-1, 0, 0, 0],
[-1, 0, 1, 0, 0, 0]
]

L = K J6.

Matrice L :

sqrt(3)/3 * [
[ 0, 1,-1, 0, 0, 0],
[-1, 0, 1, 0, 0, 0],
[ 1,-1, 0, 0, 0, 0],
[ 0, 0, 0, 0,-1, 1],
[ 0, 0, 0, 1, 0,-1],
[ 0, 0, 0,-1, 1, 0]
]

## 3. Identités exactes obtenues

K^T = K
J6^T = J6
L^T = -L

K^2 = Pstd
J6^2 = Pstd
L^2 = -Pstd

K J6 = L
J6 K = -L
K L = J6
L K = -J6
J6 L = -K
L J6 = K

K, J6 et L commutent avec les six matrices de la représentation
régulière de S3.

Spectres :
K : {1:2, -1:2, 0:2}
J6 : {1:2, -1:2, 0:2}
L : {I:2, -I:2, 0:2}

Sur E_std, l'identité est Pstd restreint à E_std.
K et J6 engendrent une représentation de Cl(2,0,R).
L est leur produit antisymétrique.
Ne pas qualifier cette structure de quaternionique.

## 4. Famille continue

M(theta) = cos(theta) K + sin(theta) J6.

Identités exactes vérifiées symboliquement :

M(theta)^T = M(theta)
M(theta)^2 = Pstd
Trace(M(theta)) = 0
M(theta) commute avec toute l'action de S3.

Spectre pour tout theta :
{1:2, -1:2, 0:2}.

Projecteurs :

P(theta,+) = (Pstd + M(theta))/2
P(theta,-) = (Pstd - M(theta))/2

Ils sont symétriques, idempotents, orthogonaux entre eux,
de rang 2 chacun, et leur somme vaut Pstd.

## 5. Recouvrement des plans

Dans les bases orthonormales adaptées Utheta et Uphi,
l'appartenance aux images des projecteurs a été contrôlée :

P(theta,+) Utheta = Utheta
P(phi,+) Uphi = Uphi

Utheta^T Utheta = I2
Uphi^T Uphi = I2

La matrice de recouvrement calculée est :

B = Utheta^T Uphi
  = cos((phi-theta)/2) I2.

Donc :

B^T B = cos²((phi-theta)/2) I2.

Les deux valeurs singulières sont égales.
Les deux angles principaux sont donc :

alpha1 = alpha2
= arccos(abs(cos((phi-theta)/2))).

La trace du produit des projecteurs est également :

Trace(P(theta,+) P(phi,+))
= 1 + cos(theta-phi)
= 2 cos²((theta-phi)/2).

## 6. Statut scientifique

CALCULS EXACTS EXECUTES ET CONTROLES PAR SYMPY :
- décomposition en secteurs de dimensions 1,1,2,2 ;
- construction des projecteurs ;
- calculs de K, J6, L ;
- relations de produits et anticommutation ;
- commutation avec S3 ;
- famille M(theta) ;
- projecteurs spectraux ;
- recouvrement des deux plans ;
- égalité des deux valeurs singulières.

INTERPRETATION :
La famille donne une rotation synchronisée des deux directions
principales dans le secteur standard.

OUVERT :
Le lien géométrique précis avec la mécanique du dodécaèdre physique
reste à établir. Ces résultats algébriques ne suffisent pas à eux seuls
à démontrer une propriété mécanique du dodécaèdre.

Aucune conclusion sur le problème arithmétique T2g n'est tirée ici.
