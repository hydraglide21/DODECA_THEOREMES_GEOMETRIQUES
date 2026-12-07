SYNTHÈSE GÉNÉRALE — LES QUATRE THÉORÈMES GÉOMÉTRIQUES DODECA

Projet : DODECA — Géométrie métrique
Espace ambiant : (E=\mathbb Q^{39})
Objet central : le sous-espace géométrique (H_6)

---

1. Objet de cette synthèse

Cette page rassemble quatre résultats géométriques développés dans le projet DODECA.

Ils décrivent quatre aspects distincts d'une même architecture :

1. la construction et la dimension de (H_6) ;
2. les symétries internes de (H_6) ;
3. les intersections de trois espaces associés et l'action de (S_3) ;
4. le raccordement des espaces de dimensions 13 et 26.

Cette synthèse sert de point de référence. Elle ne prétend pas démontrer à elle seule tous les calculs historiques : les certificats et scripts correspondants doivent rester les références de vérification.

---

2. Théorème 1 — Construction et dimension de (H_6)

On travaille dans :

$$
E=\mathbb Q^{39}.
$$

Le sous-espace central est défini par :

$$
H_6=\ker D\cap\ker C.
$$

Les résultats de calcul consignés donnent :

$$
\operatorname{rang}(D)=22,
$$

donc :

$$
\dim(\ker D)=39-22=17.
$$

La restriction de (C) à (\ker D) est de rang 11. Il en résulte :

$$
\boxed{\dim H_6=17-11=6.}
$$

Une base est notée :

$$
\mathcal B=(V_1,V_2,V_3,V_4,V_5,V_6).
$$

La matrice de Gram correspondante est :

$$
G_6=B^TGB.
$$

Son déterminant exact rapporté est :

$$
\det(G_6)=
\frac{22214730649008011437594122906884368241699}
{2781212175425139473273314553099203725626572800000000}>0.
$$

Conclusion : la construction fournit un espace de dimension 6, muni de la forme bilinéaire étudiée dans le projet.

Document de référence :
"THEOREME_STRUCTURE_GEOMETRIQUE_H6_001.md"

---

3. Théorème 2 — Symétries internes de (H_6)

Deux involutions sont considérées sur (H_6) :

$$
R_6^2=I,\qquad P_6^2=I.
$$

Elles commutent :

$$
R_6P_6=P_6R_6.
$$

Elles engendrent une action du groupe :

$$
C_2\times C_2.
$$

Les sous-espaces propres communs rapportés sont :

$$
H_{++}=\langle V_4,V_5\rangle,
$$

$$
H_{-+}=\langle V_1+V_3,V_2,V_6\rangle,
$$

$$
H_{--}=\langle V_1-V_3\rangle,
$$

et :

$$
H_{+-}={0}.
$$

Leurs dimensions donnent :

$$
\boxed{6=2+3+1.}
$$

Les trois secteurs non nuls sont rapportés comme deux à deux orthogonaux pour la forme bilinéaire considérée.

Conclusion : (H_6) possède une décomposition structurée par deux symétries commutantes.

Document de référence :
"THEOREME_STRUCTURE_GEOMETRIQUE_H6_001.md"

---

4. Théorème 3 — Intersections et représentation de (S_3)

Trois espaces (H_1,H_2,H_3), obtenus par les permutations étudiées, sont considérés.

Les dimensions rapportées sont :

$$
\dim H_1=\dim H_2=\dim H_3=6.
$$

Les intersections deux à deux sont de dimension 1 :

$$
\dim(H_1\cap H_2)=
\dim(H_1\cap H_3)=
\dim(H_2\cap H_3)=1.
$$

L'intersection triple est nulle :

$$
H_1\cap H_2\cap H_3={0}.
$$

Trois tenseurs associés sont notés :

$$
M_{12},\quad M_{13},\quad M_{23}.
$$

Leur indépendance linéaire exacte a été rapportée, donnant :

$$
\dim W=3,
$$

où :

$$
W=\langle M_{12},M_{13},M_{23}\rangle.
$$

On introduit :

$$
S=M_{12}+M_{13}+M_{23},
$$

$$
U=M_{12}-M_{13},
$$

$$
V=M_{12}+M_{13}-2M_{23}.
$$

La décomposition rapportée est :

$$
\boxed{W\simeq \mathbf 1\oplus\mathbf 2.}
$$

Elle comprend une composante invariante de dimension 1 et une composante de dimension 2 correspondant à la représentation standard de (S_3).

Conclusion : les trois tenseurs forment un espace de dimension 3 portant une structure compatible avec l'action de (S_3).

Fichiers historiques associés :

- "RAPPORT_TENSEURS_INTERSECTIONS_H6.txt"
- "RANG_TENSEURS_INTERSECTIONS_H6.py"
- "ACTION_S3_TENSEURS_H6.py"
- "DECOMPOSITION_S3_H6.py"

Les certificats détaillés doivent être conservés avec ces fichiers. La relation éventuelle entre cette décomposition et le raccordement 13/26 reste à établir.

---

5. Théorème 4 — Raccordement des dimensions 13 et 26

Dans l'espace ambiant :

$$
E=\mathbb Q^{39},
$$

deux sous-espaces sont étudiés :

$$
\dim E_{26}=26,\qquad \dim E_{13}=13.
$$

Le rang de leur réunion est rapporté égal à 39. Ainsi :

$$
\boxed{E=E_{26}\oplus E_{13}.}
$$

Le calcul de 338 produits croisés a été rapporté comme donnant des valeurs nulles exactes.

Point de vigilance : l'orthogonalité géométrique dépend du fait que ces produits croisés utilisent exactement la même forme bilinéaire que celle retenue pour la géométrie de (H_6). Ce point doit être vérifié dans les fichiers de calcul.

La position de la base de (H_6) est rapportée comme suit :

$$
V_1,V_2,V_3,V_6\in E_{26},
$$

$$
V_4,V_5\in E_{13}.
$$

Cela donne la décomposition :

$$
\boxed{H_6=(H_6\cap E_{26})\oplus(H_6\cap E_{13})}
$$

avec les dimensions rapportées :

$$
\boxed{6=4+2.}
$$

Document de référence :
"THEOREME_RACCORDEMENT_13_26_H6_001.md"

---

6. Vue d'ensemble des quatre structures

| Structure | Décomposition |
|---|---:|
| Espace ambiant | $39=26+13$ |
| Position de $H_6$ | $6=4+2$ |
| Symétries internes de $H_6$ | $6=2+3+1$ |
| Représentation sur les tenseurs | $3=1+2$ |

Ces quatre décompositions décrivent des structures différentes.

Il ne faut pas les confondre ni supposer qu'elles sont automatiquement liées par un même mécanisme. Toute relation supplémentaire doit être démontrée.

---

7. État des preuves et vérifications à conserver

Les résultats précédents proviennent de calculs exacts rapportés dans les travaux du projet. Pour constituer un dossier mathématique entièrement auditable, il reste à rassembler et vérifier les éléments suivants :

1. Les matrices exactes (D), (C), et les certificats de rang donnant la construction de (H_6).
2. Les coordonnées exactes des six vecteurs (V_i) et les certificats de leur appartenance aux sous-espaces annoncés.
3. Les matrices des involutions et les certificats de décomposition en secteurs propres.
4. Les scripts et résultats détaillés des intersections et de l'action de (S_3).
5. Les 338 produits croisés du raccordement 13/26, avec identification explicite de la forme bilinéaire utilisée.
6. Les empreintes SHA-256 des fichiers de référence, afin de préserver leur intégrité.

Aucun résultat non vérifié ne doit être présenté comme un nouveau calcul exécuté.

---

8. Conclusion générale

Les travaux géométriques du projet DODECA font apparaître une architecture dans l'espace rationnel de dimension 39.

Elle comprend :

- un espace central (H_6) de dimension 6 ;
- deux involutions commutantes organisant (H_6) en secteurs de dimensions 2, 3 et 1 ;
- trois espaces associés dont les intersections et les tenseurs portent une structure de représentation de (S_3) ;
- un raccordement rapporté entre deux sous-espaces de dimensions 26 et 13.

Le point essentiel est de préserver les calculs exacts déjà obtenus, de réunir leurs certificats et de distinguer clairement les résultats établis des relations encore ouvertes.

Principe de travail : conserver les fichiers existants, ne rien écraser, ne pas refaire inutilement les calculs et privilégier la démonstration géométrique.

---

Fin de la synthèse générale — DODECA Géométrie — Version 002

