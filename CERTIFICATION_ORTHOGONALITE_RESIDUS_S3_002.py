import sympy as sp
from pathlib import Path
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== CERTIFICATION ORTHOGONALITE S3 ===")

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

assert len(BASIS) == 6
assert len(a.W) == 3

V4, V5 = BASIS[3], BASIS[4]

g = lambda M: transform(M, (1,0,2))
h = lambda M: transform(M, (2,0,1))

# --------------------------------------------------
# 1. Projection exacte de M23 sur H1
# --------------------------------------------------

G = sp.Matrix(6, 6, lambda i,j: inner(BASIS[i], BASIS[j]))
b = sp.Matrix([inner(v, M23) for v in BASIS])

assert G.det() != 0

coeffs = G.LUsolve(b)

p = sum(
    (coeffs[i] * BASIS[i] for i in range(6)),
    sp.zeros(3)
).applyfunc(sp.expand)

assert all(coeffs[i] == 0 for i in range(3))
assert coeffs[3] == sp.Rational(6419,13824)
assert coeffs[4] == sp.Rational(44933,165888)
assert coeffs[5] == 0

# Vérification de la propriété de projection
orth_projection = [inner(v, M23-p) for v in BASIS]
assert all(q == 0 for q in orth_projection)

print("1. Projection exacte : PASS")

# --------------------------------------------------
# 2. Matrice croisée entre H++ et g(H++)
# --------------------------------------------------

C = sp.Matrix([
    [inner(U, g(V)) for V in (V4,V5)]
    for U in (V4,V5)
])

assert C == sp.zeros(2,2)

print("2. Matrice croisée H++ : PASS")
print(C)

# --------------------------------------------------
# 3. Produits de M23 avec g(V4), g(V5)
# --------------------------------------------------

d = sp.Matrix([
    inner(M23, g(V))
    for V in (V4,V5)
])

assert d == sp.zeros(2,1)

print("3. Produits avec M23 : PASS")
print(d)

# --------------------------------------------------
# 4. Orthogonalité de M23 et g(M23)
# --------------------------------------------------

q = inner(M23, g(M23))

assert q == 0

print("4. <M23,g(M23)> = 0 : PASS")

# --------------------------------------------------
# 5. Construction des trois résidus
# --------------------------------------------------

R1 = (M23-p).applyfunc(sp.expand)
R2 = g(R1)
R3 = h(R1)

# Contrôle des transports
assert R2 == (M13 - g(p)).applyfunc(sp.expand)
assert R3 == (M12 - h(p)).applyfunc(sp.expand)

print("5. Transports des résidus : PASS")

# --------------------------------------------------
# 6. Gram exact des trois résidus
# --------------------------------------------------

GR = sp.Matrix(
    3, 3,
    lambda i,j: inner((R1,R2,R3)[i], (R1,R2,R3)[j])
)

assert GR == GR.T

norms = [sp.factor(GR[i,i]) for i in range(3)]

assert GR[0,1] == 0
assert GR[0,2] == 0
assert GR[1,2] == 0

assert norms[0] == norms[1] == norms[2]
assert norms[0] > 0

expected_norm = sp.Rational(3265450061,541776936960)
assert norms[0] == expected_norm

assert GR.det() == expected_norm**3
assert GR.rank() == 3

print("6. Gram des résidus : PASS")
print(GR)

# --------------------------------------------------
# 7. Rapport final
# --------------------------------------------------

lines = [
    "CERTIFICATION ORTHOGONALITE RESIDUS S3",
    "",
    "Calcul rationnel exact sur [-1/2,1/2]^3.",
    "",
    "Projection de M23 sur H1 :",
    f"V4 = {coeffs[3]}",
    f"V5 = {coeffs[4]}",
    "",
    "Matrice croisee H++ / g(H++) :",
    str(C),
    "",
    "Produits de M23 avec g(V4), g(V5) :",
    str(d),
    "",
    f"<M23,g(M23)> = {q}",
    "",
    "Gram exact des residus :",
    str(GR),
    "",
    f"Norme carree commune = {expected_norm}",
    f"Rang du Gram = {GR.rank()}",
    f"Determinant du Gram = {sp.factor(GR.det())}",
    "",
    "Toutes les assertions exactes sont satisfaites.",
    "STATUT : CERTIFICATION EXACTE TERMINEE"
]

report = "\n".join(lines) + "\n"

print("\n" + report)

out = Path("CERTIFICATION_ORTHOGONALITE_RESIDUS_S3_002.txt")

with out.open("x", encoding="utf-8") as f:
    f.write(report)

print("Rapport créé :", out)
print("Aucun ancien fichier modifié.")
