# Théorème — Triangle équilatéral des opérateurs et représentation de S3

Date : 8 décembre 2026

## 1. Cadre

On considère les trois opérateurs symétriques A1, A2, A3 construits par compression des projections orthogonales sur H1, H2 et H3 dans l'espace ER.

Le produit scalaire utilisé est le produit de Hilbert-Schmidt :

< X,Y > = tr(XY).

Les trois opérateurs sont distincts et vérifient exactement :

- même polynôme caractéristique ;
- même spectre ;
- non-commutation deux à deux ;
- rang 2 pour chacun des trois commutateurs.

Leurs valeurs propres sont 0, lambda- et lambda+, avec :

lambda- = 3265450061 / 5696460160

lambda+ =
33393132333125486651836785361706066207495743997
/
52160168042443694205561902198347478288746758400

## 2. Interactions deux à deux

Le calcul rationnel exact donne :

tr(A1 A2) = tr(A1 A3) = tr(A2 A3)

Valeur commune :

317372151430077428524777861357732546809945340617322629780598445731213905246606696841386752116130472979018009
/
862160527990922980475022225483686886182439475270818241583016257916258256821191988252154980705871842672640000

Les trois distances de Hilbert-Schmidt sont également égales :

||A1-A2||² = ||A1-A3||² = ||A2-A3||²

Valeur commune :

319305060272567679529392837987468754083035699044792065997332643561029457925708642792927888528751154937848987
/
431080263995461490237511112741843443091219737635409120791508128958129128410595994126077490352935921336320000

## 3. Centre du triangle

On définit :

B = (A1+A2+A3)/3.

Les trois distances au centre sont égales :

||A1-B||² = ||A2-B||² = ||A3-B||² = r²

avec :

r² =
319305060272567679529392837987468754083035699044792065997332643561029457925708642792927888528751154937848987
/
1293240791986384470712533338225530329273659212906227362374524386874387385231787982378232471058807764008960000

Le rapport entre le carré du côté et le carré du rayon vaut exactement 3.

## 4. Matrice de Gram des opérateurs centrés

On pose :

X1 = A1-B
X2 = A2-B
X3 = A3-B.

Les calculs exacts vérifient :

X1+X2+X3 = 0.

La matrice de Gram est :

G = r² *
[  1   -1/2  -1/2 ]
[ -1/2  1    -1/2 ]
[ -1/2 -1/2   1   ]

Conséquences :

- diagonale constante ;
- termes hors diagonale égaux ;
- rapport hors diagonale / diagonale = -1/2 ;
- rang de G = 2 ;
- déterminant de G = 0.

Les trois opérateurs centrés forment donc un triangle équilatéral exact dans un plan de l'espace des opérateurs.

## 5. Repère orthogonal du plan

On définit :

U = A1 - (A2+A3)/2
V = A2-A3.

Les calculs donnent exactement :

<U,V> = 0

||U||² / ||V||² = 3/4.

Sous l'échange (23) :

(23)U = U
(23)V = -V.

U est invariant sous cet échange ; V change de signe.

## 6. Action de S3

L'action de S3 sur les opérateurs est donnée par conjugaison par les matrices de permutation.

Les vérifications exactes montrent :

(12) échange A1 et A2 et fixe A3.
(23) échange A2 et A3 et fixe A1.

Dans la base (U,V), les matrices sont :

rho((12)) =
[ -1/2   1   ]
[  3/4   1/2 ]

rho((23)) =
[ 1   0  ]
[ 0  -1  ].

Les relations sont vérifiées exactement :

rho((12))² = I
rho((23))² = I
(rho((12)) rho((23)))³ = I.

Le plan centré porte la représentation standard irréductible de dimension 2 de S3.

Dans l'espace de dimension 3 engendré par A1,A2,A3, la décomposition est :

span(A1+A2+A3) + plan centré

soit la représentation triviale plus la représentation standard :

1 + 2.

## 7. Statut des vérifications

Calculs exacts exécutés dans Termux avec SymPy 1.14.0.

Résultats confirmés par les sorties fournies :

- égalité des trois traces d'interaction ;
- égalité des trois distances ;
- égalité des trois rayons ;
- somme des opérateurs centrés nulle ;
- matrice de Gram de rang 2 ;
- orthogonalité de U et V ;
- rapport exact des normes égal à 3/4 ;
- action des deux générateurs de S3 ;
- relations de groupe vérifiées.

Ces résultats certifient la structure géométrique calculée. Ils ne constituent pas, à eux seuls, une affirmation de nouveauté bibliographique.

## 8. Fichiers associés

- OPERATEUR_TOTAL_PROJECTIONS_S3_001.py
- ETUDE_ALGEBRE_PROJECTIONS_S3_001.py
- TRACES_INTERACTIONS_PROJECTIONS_S3_002.py
- DISTANCES_OPERATEURS_S3_001.py
- CENTRE_TRIANGLE_OPERATEURS_S3_001.py
- GRAM_TRIANGLE_OPERATEURS_S3_001.py
- DIRECTIONS_PLAN_TRIANGLE_S3_001.py
- REPRESENTATION_S3_PLAN_TRIANGLE_001.py
- PROJECTEURS_SPECTRAUX_S3_001.py
- THEOREME_PROJECTEURS_SPECTRAUX_S3_001.md
- AUDIT_W_HMOINSPLUS_001.py
