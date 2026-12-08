import sympy as sp
from pathlib import Path
from itertools import permutations
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== DECOMPOSITION DE L'ESPACE DE DIMENSION 8 ===")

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

# Construction de l'orbite complète
perms = list(permutations((0,1,2)))
orbit = []

for perm in perms:
    orbit.extend([transform(M, perm) for M in F])

# Vectorisation exacte sur une base commune de monômes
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

M_orbit = coordinate_matrix(orbit)
assert M_orbit.rank() == 8

# Extraction d'une base de huit directions parmi les 24 images
_, pivots = M_orbit.rref()
base_matrices = [orbit[i] for i in pivots]
assert len(base_matrices) == 8

print("Dimension de l'espace :", len(base_matrices))
print("Base exacte de dimension 8 extraite.")

# Matrice de représentation pour une permutation
def representation_matrix(perm):
    images = [transform(M, perm) for M in base_matrices]
    combined = base_matrices + images
    MC = coordinate_matrix(combined)

    B = MC[:, :8]
    Y = MC[:, 8:]

    columns = []
    for j in range(8):
        solution, parameters = B.gauss_jordan_solve(Y[:,j])
        assert parameters.rows == 0
        columns.append(solution)

    A = sp.Matrix.hstack(*columns)
    assert B*A == Y
    return A

# Matrices des six permutations et caractères
representation = {}
characters = {}

print("\n=== TRACES DES SIX PERMUTATIONS ===")

for perm in perms:
    A = representation_matrix(perm)
    representation[perm] = A
    characters[perm] = sp.trace(A)
    print(f"{perm} : trace = {characters[perm]}")

# Vérification des classes de conjugaison
chi_e = characters[(0,1,2)]
chi_trans = characters[(0,2,1)]
chi_cycle = characters[(1,2,0)]

assert all(characters[p] == chi_e
           for p in [(0,1,2)])
assert all(characters[p] == chi_trans
           for p in [(0,2,1),(1,0,2),(2,1,0)])
assert all(characters[p] == chi_cycle
           for p in [(1,2,0),(2,0,1)])

# Multiplicités exactes
m_trivial = sp.simplify(
    (chi_e + 3*chi_trans + 2*chi_cycle) / 6
)
m_signe = sp.simplify(
    (chi_e - 3*chi_trans + 2*chi_cycle) / 6
)
m_standard = sp.simplify(
    (chi_e - chi_cycle) / 3
)

assert all(v.is_Integer and v >= 0
           for v in [m_trivial, m_signe, m_standard])

assert (
    m_trivial + m_signe + 2*m_standard
) == 8

# Relations des deux transpositions génératrices
S = representation[(0,2,1)]
T = representation[(1,0,2)]
I8 = sp.eye(8)

assert S*S == I8
assert T*T == I8
assert (S*T)**3 == I8

print("\n=== CARACTERE ===")
print("Identité :", chi_e)
print("Transposition :", chi_trans)
print("Cycle de longueur 3 :", chi_cycle)

print("\n=== MULTIPLICITES IRREDUCTIBLES ===")
print("Triviale :", m_trivial)
print("Signe :", m_signe)
print("Standard (dimension 2) :", m_standard)

print("\n=== DECOMPOSITION ===")
print(
    f"Dimension = {m_trivial}*1 + "
    f"{m_signe}*1 + {m_standard}*2 = 8"
)

print("\nRelations S3 : PASS")
print("STATUT : DECOMPOSITION EXACTE TERMINEE")

lines = [
    "DECOMPOSITION DE LA REPRESENTATION S3 SUR L'ESPACE DE DIMENSION 8",
    "",
    f"Dimension : 8",
    f"Caractere identité : {chi_e}",
    f"Caractere transposition : {chi_trans}",
    f"Caractere cycle de longueur 3 : {chi_cycle}",
    "",
    f"Multiplicite triviale : {m_trivial}",
    f"Multiplicite signe : {m_signe}",
    f"Multiplicite standard : {m_standard}",
    "",
    f"Dimension verifiee : {m_trivial} + {m_signe} + 2*{m_standard} = 8",
    "Relations des generateurs : PASS",
    "Calculs exacts sur Q.",
    "STATUT : DECOMPOSITION EXACTE TERMINEE"
]

out = Path("DECOMPOSITION_REPRESENTATION_S3_DIM8_001.txt")
with out.open("x", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")
