# Famille des geodesiques minimisantes et champ de Jacobi dans Gr_2(R^4)

## 1. Cadre

On considere Gr_2(R^4), munie de sa metrique canonique.

On pose :

U_+ = [I_2 ; 0]
U_- = [0 ; I_2]

Pour O dans O(2) :

U_O(t) = U_+ cos(t/2) + U_- O sin(t/2)
P_O(t) = U_O(t) U_O(t)^T

Cette courbe relie le plan initial P_0 a son orthogonal P_0^perp pour t = pi.

## 2. Famille des geodesiques minimisantes

Les geodesiques minimisantes entre ces deux plans sont parametrees par O(2).

O(2) possede deux composantes connexes, chacune circulaire.

Les deux angles principaux evoluent comme t/2. La longueur de chaque geodesique sur [0, pi] est pi/sqrt(2).

## 3. Variation de la famille

Sur chaque composante, on pose :

O(phi) = R(phi) D

avec D = I_2 ou D = diag(1,-1).

On definit :

Q_phi(t) = derivee par rapport a phi de P_{O(phi)}(t).

En notant O'(phi) cette derivee :

Q_phi(t) = sin(t)/2 H_phi

avec :

H_phi = U_+ O'(phi)^T U_-^T + U_- O'(phi) U_+^T.

H_phi est symetrique et non nulle.

On obtient :

Q_phi(0) = 0
Q_phi(pi) = 0
Q_phi(pi/2) != 0

## 4. Equation de Jacobi

La derivation par rapport a t donne :

Q_phi''(t) = -sin(t)/2 H_phi.

Donc :

Q_phi''(t) + Q_phi(t) = 0.

La variation fournit un champ de Jacobi non trivial, nul aux deux extremites.

## 5. Multiplicite conjuguee

Pour la convention de courbure et la normalisation utilisees, l'operateur de Jacobi possede le spectre :

0 : multiplicite 3
1 : multiplicite 1

La direction de valeur propre 1 est l'unique direction oscillante de frequence 1. Son premier zero positif intervient en t = pi.

Le champ Q_phi, non nul et nul en 0 et pi, engendre cette direction.

La multiplicite conjuguee au point d'arrivee est donc :

m_conj = 1.

## 6. Distinction geometrique

La famille des geodesiques minimisantes entre les deux plans est parametree par O(2), qui possede deux composantes circulaires.

La multiplicite conjuguee le long de chaque geodesique est, elle, egale a 1.

Ces deux notions ne doivent pas etre confondues.

## 7. Audit symbolique execute

Le script AUDIT_CHAMP_JACOBI_VARIATION_O2_S3.py a ete execute.

Pour les deux composantes det(O) = +1 et det(O) = -1, la sortie rapporte :

- O orthogonale : True
- projecteur symetrique : True
- projecteur idempotent : True
- formule de variation sin(t)/2 : True
- variation nulle en t = 0 : True
- variation nulle en t = pi : True
- variation non nulle en t = pi/2 : True
- equation de Jacobi Q'' + Q = 0 : True
- H symetrique : True

Conclusion : la variation de la famille O(2) est explicitement identifiee au champ de Jacobi conjugué. Les controles symboliques rapportes passent sur les deux composantes.
