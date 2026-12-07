import sympy as sp
from pathlib import Path
import AUDIT_W_HMOINSPLUS_001 as a

OUT = Path("GRAM_PROJECTIONS_W_SUR_H6_001.txt")
if OUT.exists():
    raise FileExistsError(f"Arrêt : {OUT} existe déjà.")

B = a.B
W = a.W

x, y, z = sp.symbols("x y z")

def integrale_monomiale(exposants):
    q = sp.Rational(1)
    for n in exposants:
        if n % 2:
            return sp.Rational(0)
        q /= (n + 1) * 2**n
    return q

def integrale(expr):
    P = sp.Poly(sp.expand(expr), x, y, z, domain=sp.QQ)
    return sp.factor(sum(
        coeff * integrale_monomiale(monomes)
        for monomes, coeff in P.terms()
    ))

def produit(A, C):
    return sp.factor(sum(
        integrale(A[i,j] * C[i,j])
        for i in range(3) for j in range(3)
    ))

# Gram de H6 et vérification de son inversibilité
G = sp.Matrix(6, 6, lambda i,j: produit(B[i], B[j]))
assert G.det() != 0

# Projection exacte de chaque tenseur de W
projections = []
residus = []

for k, M in enumerate(W):
    b = sp.Matrix([produit(B[i], M) for i in range(6)])
    c = G.LUsolve(b)
    P = sum((c[i] * B[i] for i in range(6)), sp.zeros(3))
    R = M - P

    assert all(produit(B[i], R) == 0 for i in range(6))
    assert P + R == M

    projections.append(P)
    residus.append(R)

# Gram des trois projections
GP = sp.Matrix(3, 3, lambda i,j:
               produit(projections[i], projections[j]))

# Gram initial de W
GW = sp.Matrix(3, 3, lambda i,j: produit(W[i], W[j]))

# Gram des résidus
GR = sp.Matrix(3, 3, lambda i,j:
               produit(residus[i], residus[j]))

# Vérifications exactes
assert GW == sp.eye(3) * GW[0,0]
assert GP == GP.T
assert GP.det() > 0
assert GP.rank() == 3
assert GW == GP + GR

poly = sp.factor(GP.charpoly().as_expr())
valeurs = GP.eigenvals()

print("\n=== GRAM DES PROJECTIONS DE W SUR H6 ===")
print("\nGram initial de W :")
sp.pprint(GW)

print("\nGram des projections :")
sp.pprint(GP)

print("\nGram des résidus :")
sp.pprint(GR)

print("\nDéterminant du Gram projeté :", GP.det())
print("Rang du Gram projeté :", GP.rank())
print("\nPolynôme caractéristique :")
sp.pprint(poly)

print("\nValeurs propres exactes (multiplicités) :")
for valeur, multiplicite in valeurs.items():
    print(valeur, "multiplicité", multiplicite)

print("\nValeurs propres numériques :")
for valeur in GP.eigenvals():
    print(sp.N(valeur, 30))

print("\nIdentité GW = GP + GR :", GW == GP + GR)
print("Projection injective sur W :", GP.det() > 0)
print("\nSTATUT : GRAM PROJETE EXACT CERTIFIE")

contenu = []
contenu.append("GRAM DES PROJECTIONS DE W SUR H6")
contenu.append("Gram initial : " + str(GW))
contenu.append("Gram projete : " + str(GP))
contenu.append("Gram residus : " + str(GR))
contenu.append("Determinant : " + str(GP.det()))
contenu.append("Rang : " + str(GP.rank()))
contenu.append("Polynome caracteristique : " + str(poly))
contenu.append("Valeurs propres : " + str(valeurs))
contenu.append("Identite GW=GP+GR : VERIFIEE")
contenu.append("Projection injective : VERIFIEE")
contenu.append("STATUT : GRAM PROJETE EXACT CERTIFIE")

OUT.write_text("\n".join(contenu) + "\n", encoding="utf-8")
print("\nRapport créé :", OUT)
