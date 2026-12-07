import sympy as sp
from pathlib import Path
import AUDIT_W_HMOINSPLUS_001 as a

OUT = Path("RESIDUS_S3_PROJECTIONS_H123_001.txt")
assert not OUT.exists(), "Rapport existant : arrêt sans écrasement."

x, y, z = sp.symbols("x y z")
VARS = (x, y, z)

# Base de H1 et tenseurs M12, M13, M23
B1 = list(a.B)
W = list(a.W)

assert len(B1) == 6
assert len(W) == 3

M12, M13, M23 = W

def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i], i] = 1
    sub = {VARS[i]: VARS[p[i]] for i in range(3)}
    return (P * M.subs(sub, simultaneous=True) * P.T).applyfunc(sp.expand)

# Permutations conformes à EXTRACTION_TENSEURS_INTERSECTIONS_H6.py
p12 = (1, 0, 2)
p132 = (2, 0, 1)

# Construction des trois espaces
B2 = [transform(M, p12) for M in B1]
B3 = [transform(M, p132) for M in B1]

# Vérification de l'action sur les tenseurs
assert transform(M23, p12) == M13
assert transform(M23, p132) == M12

def integral_monomial(exponents):
    q = sp.Rational(1)
    for n in exponents:
        if n % 2:
            return sp.Rational(0)
        q /= (n + 1) * 2**n
    return q

def integral(expr):
    poly = sp.Poly(sp.expand(expr), x, y, z, domain=sp.QQ)
    return sp.factor(sum(
        coeff * integral_monomial(exponents)
        for exponents, coeff in poly.terms()
    ))

def inner(A, C):
    return sp.factor(sum(
        integral(A[i,j] * C[i,j])
        for i in range(3) for j in range(3)
    ))

def project(M, basis):
    G = sp.Matrix(6, 6, lambda i,j: inner(basis[i], basis[j]))
    b = sp.Matrix([inner(basis[i], M) for i in range(6)])

    assert G.det() != 0
    coeffs = G.LUsolve(b)

    P = sum(
        (coeffs[i] * basis[i] for i in range(6)),
        sp.zeros(3)
    ).applyfunc(sp.expand)

    R = (M - P).applyfunc(sp.expand)

    orth = [inner(v, R) for v in basis]
    assert all(q == 0 for q in orth)
    assert P + R == M

    return P, R, G.det()

# Projections et résidus dans les trois espaces
P1, R1, det1 = project(M23, B1)
P2, R2, det2 = project(M13, B2)
P3, R3, det3 = project(M12, B3)

# Vérification exacte du transport
R1_to_2 = transform(R1, p12)
R1_to_3 = transform(R1, p132)

P1_to_2 = transform(P1, p12)
P1_to_3 = transform(P1, p132)

transport_R2 = (R2 - R1_to_2) == sp.zeros(3)
transport_R3 = (R3 - R1_to_3) == sp.zeros(3)
transport_P2 = (P2 - P1_to_2) == sp.zeros(3)
transport_P3 = (P3 - P1_to_3) == sp.zeros(3)

assert transport_R2
assert transport_R3
assert transport_P2
assert transport_P3

residues = [R1, R2, R3]

# Gram exact des résidus
GR = sp.Matrix(3, 3, lambda i,j: inner(residues[i], residues[j]))

norms = [sp.factor(GR[i,i]) for i in range(3)]
rank_GR = GR.rank()
det_GR = sp.factor(GR.det())

# Contrôles de positivité et de cohérence
assert GR == GR.T
assert norms[0] == norms[1] == norms[2]
assert all(q > 0 for q in norms)
assert rank_GR >= 1

lines = [
    "RESIDUS DES PROJECTIONS SUR H1, H2, H3",
    "Calcul rationnel exact sur le cube.",
    "",
    "Espaces : H1 = base ; H2 = (12)H1 ; H3 = (132)H1.",
    "Tenseurs projetés : M23, M13, M12.",
    "",
    "DETERMINANTS DES GRAM DES BASES :",
    f"H1 : {det1}",
    f"H2 : {det2}",
    f"H3 : {det3}",
    "",
    "TRANSPORT DES PROJECTIONS :",
    f"P2 = (12)P1 : {transport_P2}",
    f"P3 = (132)P1 : {transport_P3}",
    "",
    "TRANSPORT DES RESIDUS :",
    f"R2 = (12)R1 : {transport_R2}",
    f"R3 = (132)R1 : {transport_R3}",
    "",
    "NORMES CARREES :",
    f"||R1||² = {norms[0]}",
    f"||R2||² = {norms[1]}",
    f"||R3||² = {norms[2]}",
    "",
    "GRAM DES TROIS RESIDUS :",
    str(GR),
    "",
    f"Rang du Gram : {rank_GR}",
    f"Determinant du Gram : {det_GR}",
    "",
    "STATUT : CALCUL EXACT TERMINE"
]

report = "\n".join(lines) + "\n"
OUT.write_text(report, encoding="utf-8")

print(report)
print("Rapport créé :", OUT)
print("Aucun fichier source modifié.")
