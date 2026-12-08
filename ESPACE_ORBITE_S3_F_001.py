import sympy as sp
from pathlib import Path
from itertools import permutations
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== ESPACE ENGENDRE PAR L'ORBITE S3 DE F ===")

x, y, z = sp.symbols("x y z")
VARS = (x, y, z)

def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i], i] = 1
    sub = {VARS[i]: VARS[p[i]] for i in range(3)}
    return (P * M.subs(sub, simultaneous=True) * P.T).applyfunc(sp.expand)

def integral_monomial(e):
    q = sp.Rational(1)
    for n in e:
        if n % 2:
            return sp.Rational(0)
        q /= (n + 1) * 2**n
    return q

def integral(expr):
    poly = sp.Poly(sp.expand(expr), x, y, z, domain=sp.QQ)
    return sp.factor(sum(
        c * integral_monomial(e)
        for e, c in poly.terms()
    ))

def inner(A, B):
    return sp.factor(sum(
        integral(A[i,j] * B[i,j])
        for i in range(3) for j in range(3)
    ))

BASIS = a.B
M12, M13, M23 = a.W

g = lambda M: transform(M, (1,0,2))
h = lambda M: transform(M, (2,0,1))

G1 = sp.Matrix(6, 6, lambda i,j: inner(BASIS[i], BASIS[j]))

def projection_H1(X):
    b = sp.Matrix([inner(v, X) for v in BASIS])
    coeffs = G1.LUsolve(b)
    return sum(
        (coeffs[i] * BASIS[i] for i in range(6)),
        sp.zeros(3)
    ).applyfunc(sp.expand)

# Reconstruction de F
p = projection_H1(M23)
R1 = (M23-p).applyfunc(sp.expand)
R2 = g(R1)
R3 = h(R1)

Qmoins = (R2-R3).applyfunc(sp.expand)
Qplus = (R2+R3).applyfunc(sp.expand)

Pm = projection_H1(Qmoins)
Pp = projection_H1(Qplus)
Nm = (Qmoins-Pm).applyfunc(sp.expand)
Np = (Qplus-Pp).applyfunc(sp.expand)

F = [Pm, Pp, Nm, Np]

# Coordonnées rationnelles des matrices
def coordinate_matrix(matrices):
    data = []
    keys = set()

    for M in matrices:
        dct = {}
        for i in range(3):
            for j in range(3):
                poly = sp.Poly(
                    sp.expand(M[i,j]), x, y, z, domain=sp.QQ
                )
                for mon, coeff in poly.terms():
                    key = (i, j, mon)
                    dct[key] = coeff
                    keys.add(key)
        data.append(dct)

    keys = sorted(keys)
    return sp.Matrix(
        len(keys), len(matrices),
        lambda i,j: data[j].get(keys[i], sp.Rational(0))
    )

perms = list(permutations((0,1,2)))

# Les 24 images des quatre générateurs de F
orbit = []
print("\n=== CONSTRUCTION DES SIX IMAGES ===")

for perm in perms:
    imageF = [transform(M, perm) for M in F]
    orbit.extend(imageF)

    rank_current = coordinate_matrix(orbit).rank()
    print(f"{perm} : rang cumulé = {rank_current}")

M_orbit = coordinate_matrix(orbit)
dim_orbit = M_orbit.rank()

print("\nDimension de F :", coordinate_matrix(F).rank())
print("Nombre de matrices dans l'orbite génératrice :", len(orbit))
print("Dimension de l'espace engendré :", dim_orbit)

# Vérification de stabilité de l'espace engendré
print("\n=== VERIFICATION DE LA STABILITE GLOBALE ===")

images_orbit = []
for perm in perms:
    for M in orbit:
        images_orbit.append(transform(M, perm))

M_test = coordinate_matrix(orbit + images_orbit)
rank_test = M_test.rank()

stable = (rank_test == dim_orbit)

print("Rang après ajout de toutes les images :", rank_test)
print("Espace stable sous S3 :", stable)

assert dim_orbit >= 7
assert stable

# Contrôle : les quatre directions initiales sont indépendantes
assert coordinate_matrix(F).rank() == 4

lines = [
    "ESPACE ORBITE S3 DE F",
    "",
    "Dimension de F : 4",
    f"Nombre de générateurs d'orbite : {len(orbit)}",
    f"Dimension de l'espace engendre : {dim_orbit}",
    "",
    "Rangs cumules pendant la construction :"
]

for perm_index, perm in enumerate(perms):
    subset = orbit[:4*(perm_index+1)]
    r = coordinate_matrix(subset).rank()
    lines.append(f"{perm} : {r}")

lines += [
    "",
    f"Rang apres ajout de toutes les images : {rank_test}",
    f"Stabilite sous S3 : {stable}",
    "Calculs exacts sur Q.",
    "STATUT : CALCUL EXACT TERMINE"
]

out = Path("ESPACE_ORBITE_S3_F_001.txt")
with out.open("x", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")
