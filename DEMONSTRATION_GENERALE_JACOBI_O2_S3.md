# Démonstration générale — opérateur de Jacobi sur O(2)

Date : 2026-12-08

## 1. Cadre et hypothèses

On considère la famille de géodésiques étudiée dans la grassmannienne
Gr_2(E_std), avec le repère horizontal utilisé dans les audits précédents.

Pour chaque matrice O appartenant au groupe orthogonal O(2), la vitesse
initiale dans ce repère est A_O = O/2.

On adopte la convention de courbure utilisée dans le script
AUDIT_JACOBI_TOUTE_FAMILLE_O2_S3.py :

R(B,X,Z) = B X^T Z - X B^T Z + Z X^T B - Z B^T X.

L'opérateur de Jacobi considéré est :

J_O(B) = R(B,A_O,A_O).

Les matrices B appartiennent à M_2(R), espace réel de dimension 4.

## 2. Réduction de l'opérateur

En substituant A_O = O/2 et en utilisant O^T O = O O^T = I :

J_O(B) = 1/2 (B - O B^T O).

Définissons l'application linéaire :

F_O(B) = O B^T O.

Alors :

J_O = (I - F_O)/2.

## 3. F_O est une involution

Pour toute matrice B :

F_O(F_O(B))
 = O (O B^T O)^T O
 = O O^T B O^T O
 = B.

Ainsi :

F_O^2 = I.

Le polynôme minimal de F_O divise X^2 - 1.
Comme X^2 - 1 possède deux racines distinctes sur R,
F_O est diagonalisable et ses valeurs propres possibles sont +1 et -1.

## 4. Trace de F_O

Dans la base canonique E_ij de M_2(R), on a :

(F_O(B))_ij = somme_{k,l} O_ik B_lk O_lj.

La trace de l'endomorphisme F_O est donc :

Tr(F_O) = somme_{i,j} O_ij^2
        = Tr(O O^T)
        = 2.

Notons m_+ et m_- les multiplicités des valeurs propres +1 et -1.

La dimension et la trace donnent :

m_+ + m_- = 4,
m_+ - m_- = 2.

D'où :

m_+ = 3,
m_- = 1.

## 5. Spectre de l'opérateur de Jacobi

Puisque J_O = (I - F_O)/2 :

- la valeur propre +1 de F_O donne la valeur propre 0 de J_O ;
- la valeur propre -1 de F_O donne la valeur propre 1 de J_O.

Par conséquent, pour tout O dans O(2) :

Spec(J_O) = {0 de multiplicité 3, 1 de multiplicité 1}.

En particulier, J_O est un projecteur de rang 1.

Ce résultat ne dépend pas du signe de det(O).
Il vaut donc sur les deux composantes de O(2).

## 6. Conséquence pour l'équation de Jacobi

Dans un repère parallèle où l'opérateur de courbure est représenté
par cet opérateur constant, l'équation de Jacobi se sépare selon
les deux espaces propres :

j''(t) = 0 dans les trois directions de valeur propre 0 ;

j''(t) + j(t) = 0 dans l'unique direction de valeur propre 1.

Avec j(0) = 0, les solutions sont respectivement de la forme :

j(t) = t v,

et

j(t) = sin(t) w.

La première annulation positive non triviale intervient à t = pi,
dans la direction de valeur propre 1.

Le premier temps conjugué le long de la géodésique considérée est donc :

t_conj = pi,

avec multiplicité 1.

## 7. Vérifications informatiques consignées

Le script Termux AUDIT_JACOBI_TOUTE_FAMILLE_O2_S3.py a été exécuté
par l'utilisateur.

Résultats rapportés pour la composante SO(2) :
- O orthogonale : True
- A = O/2 : True
- Jacobi idempotent : True
- Trace Jacobi = 1 : True
- Jacobi diagonalisable : True
- Spectre {0:3, 1:1} : True
- det(O) = 1

Résultats rapportés pour la composante det(O) = -1 :
- O orthogonale : True
- A = O/2 : True
- Jacobi idempotent : True
- Trace Jacobi = 1 : True
- Jacobi diagonalisable : True
- Spectre {0:3, 1:1} : True
- det(O) = -1

Conclusion affichée par le script :
STATUT : TOUS LES CONTROLES PASSENT.

Ces sorties sont des vérifications informatiques rapportées.
La preuve générale des sections 2 à 5 est indépendante de ces tests.

## 8. Portée et limites

Le résultat spectral est démontré pour tout O dans O(2), sous
la formule de courbure, la normalisation A_O = O/2 et le repère
parallèle du cadre étudié.

Le premier temps conjugué pi découle de l'équation de Jacobi
dans ce cadre.

Ce rapport ne prétend pas, à lui seul, caractériser tout le lieu
conjugué ou tout le lieu de coupure de la grassmannienne.
Il ne démontre pas non plus une propriété mécanique du dodécaèdre
physique : ce lien reste à établir séparément.

## 9. Conclusion

Dans le cadre géométrique spécifié :

Pour tout O dans O(2),
Spec(J_O) = {0^(3), 1^(1)}.

Le premier temps conjugué est pi et sa multiplicité est 1.

La démonstration repose sur l'involution F_O(B) = O B^T O
et sur le calcul exact de sa trace.
