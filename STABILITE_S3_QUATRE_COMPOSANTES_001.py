import sympy as sp
from pathlib import Path
from itertools import permutations
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== STABILITE DE F SOUS S3 ===")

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

# Base H1 et tenseurs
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

# Reconstruction des résidus
p = projection_H1(M23)
R1 = (M23-p).applyfunc(sp.expand)
R2 = g(R1)
R3 = h(R1)

Qmoins = (R2-R3).applyfunc(sp.expand)
Qplus = (R2+R3).applyfunc(sp.expand)

# Quatre composantes
Pm = projection_H1(Qmoins)
Pp = projection_H1(Qplus)
Nm = (Qmoins-Pm).applyfunc(sp.expand)
Np = (Qplus-Pp).applyfunc(sp.expand)

F = [Pm, Pp, Nm, Np]

# Vectorisation exacte des matrices polynomiales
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

MF = coordinate_matrix(F)
dimF = MF.rank()

print("\nDimension de F :", dimF)
assert dimF == 4

# Vérification de l'orthogonalité des quatre composantes
GF = sp.Matrix(4, 4, lambda i,j: inner(F[i], F[j]))
print("Gram de F diagonal :", GF == sp.diag(*[GF[i,i] for i in range(4)]))
assert GF == sp.diag(*[GF[i,i] for i in range(4)])
assert all(GF[i,i] > 0 for i in range(4))

# Test des six permutations
results = []

print("\n=== TEST DES SIX PERMUTATIONS ===")

for perm in permutations((0,1,2)):
    imageF = [transform(M, perm) for M in F]
    MI = coordinate_matrix(F + imageF)
    rank_sum = MI.rank()
    stable = (rank_sum == dimF)

    results.append((perm, rank_sum, stable))

    print(
        f"Permutation {perm} : "
        f"rang(F + image F) = {rank_sum} ; "
        f"stable = {stable}"
    )

# Transposition (23)
tau = (0,2,1)
image_tau = [transform(M, tau) for M in F]

# Ordre F = [Pm, Pp, Nm, Np]
assert image_tau[0] == -Pm
assert image_tau[1] == Pp
assert image_tau[2] == -Nm
assert image_tau[3] == Np

print("\n=== ACTION DE TAU = (23) ===")
print("Pm -> -Pm")
print("Pp ->  Pp")
print("Nm -> -Nm")
print("Np ->  Np")
print("Stabilité sous (23) : PASS")

# Conclusion globale
stable_all = all(item[2] for item in results)

print("\n=== CONCLUSION ===")
print("F stable sous toute l'action S3 :", stable_all)

if stable_all:
    print("Les quatre directions forment un espace S3-invariant.")
else:
    print("F n'est pas stable sous toute l'action S3.")
    print("La stabilité sous (23) ne suffit pas.")

lines = [
    "STABILITE S3 DES QUATRE COMPOSANTES",
    "",
    f"Dimension de F : {dimF}",
    f"Gram diagonal : {GF == sp.diag(*[GF[i,i] for i in range(4)])}",
    "",
    "Action de (23) :",
    "Pm -> -Pm",
    "Pp -> Pp",
    "Nm -> -Nm",
    "Np -> Np",
    "",
    "Tests des six permutations :"
]

for perm, rank_sum, stable in results:
    lines.append(
        f"{perm} : rang(F + image F) = {rank_sum} ; stable = {stable}"
    )

lines += [
    "",
    f"F stable sous S3 : {stable_all}",
    "Calculs de rang sur Q.",
    "STATUT : CALCUL EXACT TERMINE"
]

out = Path("STABILITE_S3_QUATRE_COMPOSANTES_001.txt")
with out.open("x", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")
