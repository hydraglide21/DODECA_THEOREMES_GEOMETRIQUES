Théorème — Orthogonalité exacte des résidus associés à l'action de S3

1. Cadre géométrique

On considère les tenseurs polynomiaux symétriques munis du produit scalaire de Frobenius intégré sur le cube :
[
\langle A,B\rangle =
\int_{[-1/2,1/2]^3}
\sum_{i,j=1}^3 A_{ij}(x,y,z)B_{ij}(x,y,z),dx,dy,dz.
]

Les espaces (H_1,H_2,H_3) sont obtenus par permutations coordonnées-indices.

On note (M_{12},M_{13},M_{23}) les tenseurs d'intersection et
[
W=\operatorname{Vect}(M_{12},M_{13},M_{23}).
]

Le Gram exact dans cette base est :
[
G_W=cI_3,\qquad c=\frac{8900719}{846526464}.
]

2. Définition des résidus

Avec (P_i) la projection orthogonale sur (H_i), posons :
[
R_1=M_{23}-P_1(M_{23}),
]
[
R_2=M_{13}-P_2(M_{13}),
]
[
R_3=M_{12}-P_3(M_{12}).
]

La première projection est :
[
P_1(M_{23})=
\frac{6419}{13824}V_4+
\frac{44933}{165888}V_5.
]

Elle appartient au secteur (H_{++}=\operatorname{Vect}(V_4,V_5)).

3. Orthogonalité exacte

Pour (g=(12)), les calculs rationnels donnent :
[
(\langle V_i,gV_j\rangle)_{i,j\in{4,5}}

\begin{pmatrix}0&0\0&0\end{pmatrix},
]
ainsi que :
[
\langle M_{23},gV_4\rangle
=\langle M_{23},gV_5\rangle=0,
]
et
[
\langle M_{23},gM_{23}\rangle=0.
]

En posant (p=P_1(M_{23})), il en résulte :
[
\langle p,gp\rangle=0,\qquad
\langle M_{23},gp\rangle=0.
]

Comme (g) est une isométrie involutive :
[
\langle p,gM_{23}\rangle=\langle M_{23},gp\rangle.
]

Le développement de (R_1=M_{23}-p) donne :
[
\boxed{\langle R_1,gR_1\rangle=0.}
]

Le transport par les permutations donne les autres orthogonalités. La certification directe confirme les trois produits croisés nuls.

4. Gram exact et dimension

Le Gram des trois résidus est :
[
\boxed{
G_R=
\frac{3265450061}{541776936960}I_3.
}
]

Les trois résidus sont donc deux à deux orthogonaux, de même norme carrée strictement positive.

En particulier :
[
\dim E_R=3,\qquad
E_R=\operatorname{Vect}(R_1,R_2,R_3).
]

Le déterminant du Gram est :
[
\det G_R=
\frac{34820029863687619009718576981}
{159023585221330163224277246017536000}>0.
]

5. Action de S3

L'action des six permutations a été vérifiée exactement : elle permute les trois résidus.

L'espace (E_R) porte donc la représentation de permutation de degré trois :
[
\boxed{E_R\simeq\mathbf1\oplus\mathbf2.}
]

La droite invariante est :
[
\operatorname{Vect}(R_1+R_2+R_3),
]
et le plan invariant complémentaire est :
[
{aR_1+bR_2+cR_3:a+b+c=0}.
]

La décomposition abstraite (1\oplus2) est classique pour (S_3). Le résultat spécifique de cette construction est sa réalisation géométrique par ces trois résidus, avec un Gram exactement scalaire.

6. Certification et traçabilité

Le calcul est rationnel exact, avec intégration monomiale sur le cube.

Script de certification :
"CERTIFICATION_ORTHOGONALITE_RESIDUS_S3_002.py"

Rapport :
"CERTIFICATION_ORTHOGONALITE_RESIDUS_S3_002.txt"

SHA-256 local du script :
"27ce295b483aa65bc4c89ac2672bf2c2835c9f7b4cfc10778c90725b0e6ff4c0"

SHA-256 local du rapport :
"0e4208addb31b1e89602415eb0d711502a49f60edae429aa2ce22aaac6ee4f20"

Les assertions du script ont toutes été satisfaites lors de l'exécution rapportée.

Ce résultat ne constitue pas, à lui seul, une affirmation de nouveauté dans la littérature mathématique.
