import sympy as sp
from pathlib import Path
from itertools import permutations
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== PROJECTEURS IRREDUCTIBLES SUR E_S3 ===")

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

Qm = (R2-R3).applyfunc(sp.expand)
Qp = (R2+R3).applyfunc(sp.expand)

Pm = projection_H1(Qm)
Pp = projection_H1(Qp)
Nm = (Qm-Pm).applyfunc(sp.expand)
Np = (Qp-Pp).applyfunc(sp.expand)

F = [Pm, Pp, Nm, Np]

# Coordonnees exactes des matrices polynomiales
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
                    key = (i,j,mon)
                    dct[key] = coeff
                    keys.add(key)
        data.append(dct)

    keys = sorted(keys)
    return sp.Matrix(
        len(keys), len(matrices),
        lambda i,j: data[j].get(keys[i], sp.Rational(0))
    )

perms = list(permutations((0,1,2)))

orbit = []
for perm in perms:
    orbit.extend([transform(M, perm) for M in F])

M_orbit = coordinate_matrix(orbit)
assert M_orbit.rank() == 8

_, pivots = M_orbit.rref()
base_matrices = [orbit[i] for i in pivots]
assert len(base_matrices) == 8

# Matrices de representation dans la base extraite
def representation_matrix(perm):
    images = [transform(M, perm) for M in base_matrices]
    combined = base_matrices + images
    MC = coordinate_matrix(combined)

    Bmat = MC[:, :8]
    Y = MC[:, 8:]

    columns = []
    for j in range(8):
        solution, parameters = Bmat.gauss_jordan_solve(Y[:,j])
        assert parameters.rows == 0
        columns.append(solution)

    A = sp.Matrix.hstack(*columns)
    assert Bmat*A == Y
    return A

rho = {p: representation_matrix(p) for p in perms}

# Parite d'une permutation
def parity(p):
    inversions = sum(
        1 for i in range(3) for j in range(i+1,3)
        if p[i] > p[j]
    )
    return (-1)**inversions

I8 = sp.eye(8)

# Projecteurs centraux exacts
P_triv = sum(
    (rho[p] for p in perms), sp.zeros(8)
) / 6

P_sign = sum(
    (parity(p)*rho[p] for p in perms), sp.zeros(8)
) / 6

P_std = I8 - P_triv - P_sign

# Vérifications algébriques
assert P_triv*P_triv == P_triv
assert P_sign*P_sign == P_sign
assert P_std*P_std == P_std

assert P_triv*P_sign == sp.zeros(8)
assert P_triv*P_std == sp.zeros(8)
assert P_sign*P_std == sp.zeros(8)

assert P_triv + P_sign + P_std == I8

r_triv = P_triv.rank()
r_sign = P_sign.rank()
r_std = P_std.rank()

assert (r_triv, r_sign, r_std) == (2, 0, 6)

# Bases exactes des images des projecteurs
basis_triv = P_triv.columnspace()
basis_sign = P_sign.columnspace()
basis_std = P_std.columnspace()

assert len(basis_triv) == 2
assert len(basis_sign) == 0
assert len(basis_std) == 6

print("\n=== RANGS DES PROJECTEURS ===")
print("Projecteur trivial :", r_triv)
print("Projecteur signe :", r_sign)
print("Projecteur standard :", r_std)

print("\n=== BASE DE LA COMPOSANTE TRIVIALE ===")
for i, v in enumerate(basis_triv, 1):
    print(f"Direction triviale {i} :", list(v))

print("\n=== BASE DE LA COMPOSANTE SIGNE ===")
print("Aucune direction.")

print("\n=== BASE DE LA COMPOSANTE STANDARD ===")
for i, v in enumerate(basis_std, 1):
    print(f"Direction standard {i} :", list(v))

# Vérification de stabilité des images
for perm in perms:
    assert rho[perm]*P_triv == P_triv*rho[perm]
    assert rho[perm]*P_std == P_std*rho[perm]

print("\nProjecteurs idempotents : PASS")
print("Somme des projecteurs = identité : PASS")
print("Stabilité des composantes : PASS")

lines = [
    "PROJECTEURS IRREDUCTIBLES S3 - ESPACE DIMENSION 8",
    "",
    f"Rang projecteur trivial : {r_triv}",
    f"Rang projecteur signe : {r_sign}",
    f"Rang projecteur standard : {r_std}",
    "",
    "Base de la composante triviale :"
]

for i, v in enumerate(basis_triv, 1):
    lines.append(f"Direction {i} : {list(v)}")

lines += [
    "",
    "Base de la composante signe : vide",
    "",
    "Base de la composante standard :"
]

for i, v in enumerate(basis_std, 1):
    lines.append(f"Direction {i} : {list(v)}")

lines += [
    "",
    "Projecteurs idempotents : PASS",
    "Projecteurs deux a deux disjoints : PASS",
    "Somme des projecteurs = identite : PASS",
    "Stabilite sous S3 : PASS",
    "Calculs exacts sur Q.",
    "STATUT : PROJECTEURS EXACTS CERTIFIES"
]

out = Path("PROJECTEURS_IRREDUCTIBLES_S3_DIM8_001.txt")
with out.open("x", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")
