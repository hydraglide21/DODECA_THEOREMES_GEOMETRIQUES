# Addendum de continuité — DODECA
Date : 2026-12-07

## 1. Objet

Cet addendum complète les archives existantes relatives aux quatre théorèmes géométriques DODECA.

Il ne remplace aucune synthèse antérieure et ne recopie pas les fichiers de calcul déjà archivés.

Les fichiers existants doivent être conservés sans écrasement.

## 2. État des quatre théorèmes

### Théorème 1 — Construction de H6 et métrique

E = Q^39.

H6 = ker(D) ∩ ker(C), avec :
- rang(D) = 22 ;
- dim(ker D) = 17 ;
- rang(CN) = 11 ;
- dim(H6) = 6.

La métrique induite est représentée par le Gram restreint G6 = B^T G B.

Son déterminant exact est :

22214730649008011437594122906884368241699
/
2781212175425139473273314553099203725626572800000000

Il est strictement positif.

Fichiers de référence :
- BASE_INTERSECTION_6_20261205_100444.txt
- GRAM_RESTREINT_H6_001.py
- GRAM_RESTREINT_H6_001.txt
- THEOREME_STRUCTURE_GEOMETRIQUE_H6_001.md

### Théorème 2 — Involutions et secteurs propres

Deux involutions commutantes sont considérées :

R6 = diag(-1,-1,-1,1,1,-1)

P6 échange V1 et V3 et fixe les autres vecteurs de la base.

Les secteurs simultanés sont :

- H++ = <V4,V5>, dimension 2 ;
- H-+ = <V1+V3,V2,V6>, dimension 3 ;
- H-- = <V1-V3>, dimension 1 ;
- H+- = {0}.

Ainsi :
- H6- = H-+ ⊕ H--, dimension 4 ;
- H6+ = H++, dimension 2.

Ne pas confondre cette décomposition 4+2 avec d'autres décompositions issues d'autres symétries.

### Théorème 3 — Trois espaces et action de S3

Trois espaces H1, H2 et H3, de dimension 6, sont obtenus par permutations spatiales.

Les intersections deux à deux sont de dimension 1 et l'intersection triple est nulle.

Les tenseurs M12, M13 et M23 sont non nuls et linéairement indépendants.

W = span(M12,M13,M23), avec dim(W) = 3.

L'action de S3 permute exactement les trois tenseurs.

La décomposition obtenue est :

W = <S> ⊕ <U,V>

où :
- S = M12 + M13 + M23 ;
- U = M12 - M13 ;
- V = M12 + M13 - 2 M23.

Le premier espace est invariant et le plan <U,V> est stable.

La représentation est de type 1 ⊕ 2.

Calculs exacts déjà réalisés et scripts archivés :
- RANG_TENSEURS_INTERSECTIONS_H6.py
- ACTION_S3_TENSEURS_H6.py
- DECOMPOSITION_S3_H6.py
- EXTRACTION_TENSEURS_INTERSECTIONS_H6.py
- INTERSECTIONS_H6_3_ESPACES.py
- INTERSECTION_H6_EXACTE.py
- RAPPORT_TENSEURS_INTERSECTIONS_H6.txt

Le calcul des Gram des secteurs de H6 est également documenté par :
- GRAM_SECTEURS_H6_001.py
- GRAM_SECTEURS_H6_001.txt

### Théorème 4 — Décomposition 26+13

E = E26 ⊕ E13, avec :
- dim(E26) = 26 ;
- dim(E13) = 13.

Les 338 produits croisés étudiés sont impairs en x ; leurs intégrales exactes sont nulles.

La position des vecteurs de la base de H6 est :

- V1,V2,V3,V6 appartiennent à E26 ;
- V4,V5 appartiennent à E13.

Il en résulte :

H6 ∩ E26 = <V1,V2,V3,V6>, dimension 4.

H6 ∩ E13 = <V4,V5>, dimension 2.

Les calculs des Gram internes donnent les rangs exacts 26 et 13.

Fichiers :
- GRAM_CROISE_13_26_H6_008.py
- GRAM_CROISE_13_26_H6_008.txt
- GRAM_INTERNES_13_26_H6_009.py
- GRAM_INTERNES_13_26_H6_009.txt
- RAPPORT_INTERSECTION_ZEROS_C2_20261205.txt

## 3. Raccord entre les théorèmes 2 et 4

La décomposition 4+2 du théorème 4 coïncide avec les espaces propres de R6 :

H6- = H6 ∩ E26

H6+ = H6 ∩ E13

Répartition des secteurs simultanés :

| Secteur | E26 | E13 | Total |
|---|---:|---:|---:|
| H++ | 0 | 2 | 2 |
| H-+ | 3 | 0 | 3 |
| H-- | 1 | 0 | 1 |
| Total | 4 | 2 | 6 |

Ce tableau découle des appartenances des vecteurs de base et des définitions des secteurs.

Il ne faut pas le présenter comme le résultat d'un script autonome de calcul des six intersections : ce script dédié n'est pas identifié dans les archives consultées.

## 4. Spectre et calculs métriques

Le dépôt contient notamment :
- SPECTRE_GRAM_H6_002.txt ;
- VECTEURS_PROPRES_H6_002.txt.

Ces fichiers documentent le spectre numérique du Gram complet de H6 et ses vecteurs propres.

Le script GRAM_SECTEURS_H6_001.py documente le calcul exact des Gram des secteurs.

Attention : lors de la dernière consultation, le contenu des fichiers dédiés au seul secteur H-+ n'a pas pu être relu de manière suffisamment fiable. Leur statut précis et leurs résultats numériques restent donc à confirmer directement dans le dépôt.

Ne pas confondre le spectre du Gram complet de H6 avec celui du bloc H-+.

## 5. Question ouverte : lien entre W et H-+

On dispose de deux espaces de dimension 3 :

- W, construit à partir des trois tenseurs d'intersection et portant une représentation de S3 de type 1 ⊕ 2 ;
- H-+, secteur propre de dimension 3 défini par les involutions sur H6.

L'égalité des dimensions ne démontre ni une identification ni une équivalence des représentations.

Pour établir un lien, il faudrait construire explicitement une application linéaire entre W et H-+ (ou vers H6), puis vérifier :
- son image et son rang ;
- son injectivité éventuelle ;
- sa compatibilité avec les actions de S3 ;
- sa compatibilité éventuelle avec les métriques considérées.

Cette question reste ouverte.

## 6. Règles de continuité

- GitHub reste la référence des archives.
- Ne pas écraser les fichiers existants.
- Ne pas recalculer un résultat déjà établi sans raison précise.
- Distinguer les calculs exacts exécutés, les résultats rapportés, les conséquences algébriques et les questions ouvertes.
- Ne jamais annoncer un PASS, un SHA ou une exécution sans vérification effective.
- La géométrie reste le fil directeur du travail.

Fin de l'addendum.
