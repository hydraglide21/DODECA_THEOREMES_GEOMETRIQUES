import sympy as sp
from pathlib import Path
from itertools import permutations
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== METRIQUE DES ISOTYPES S3 EN DIMENSION 8 ===")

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
M23 = a.W[2]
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

# Reconstruction des quatre générateurs de F
R1 = (M23 - projection_H1(M23)).applyfunc(sp.expand)
R2, R3 = g(R1), h(R1)

Qm = (R2-R3).applyfunc(sp.expand)
Qp = (R2+R3).applyfunc(sp.expand)

Pm = projection_H1(Qm)
Pp = projection_H1(Qp)
Nm = (Qm-Pm).applyfunc(sp.expand)
Np = (Qp-Pp).applyfunc(sp.expand)
F = [Pm, Pp, Nm, Np]

# Orbite S3
perms = list(permutations((0,1,2)))
orbit = []
for perm in perms:
    orbit.extend(transform(M, perm) for M in F)

def coordinate_matrix(matrices):
    data, keys = [], set()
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

_, pivots = M_orbit.rref()
base_matrices = [orbit[i] for i in pivots]
assert len(base_matrices) == 8

def representation_matrix(perm):
    images = [transform(M, perm) for M in base_matrices]
    MC = coordinate_matrix(base_matrices + images)
    Bc, Y = MC[:, :8], MC[:, 8:]
    columns = []
    for j in range(8):
        sol, params = Bc.gauss_jordan_solve(Y[:,j])
        assert params.rows == 0
        columns.append(sol)
    A = sp.Matrix.hstack(*columns)
    assert Bc*A == Y
    return A

rho = {p: representation_matrix(p) for p in perms}
I8 = sp.eye(8)

# Projecteurs centraux
P_triv = sum((rho[p] for p in perms), sp.zeros(8))/6

def permutation_sign(p):
    inversions = sum(
        1 for i in range(3) for j in range(i+1, 3)
        if p[i] > p[j]
    )
    return -1 if inversions % 2 else 1

P_sign = sum(
    (permutation_sign(p) * rho[p] for p in perms),
    sp.zeros(8)
)/6

P_std = I8 - P_triv - P_sign

assert P_triv*P_triv == P_triv
assert P_sign*P_sign == P_sign
assert P_std*P_std == P_std
assert P_triv*P_sign == sp.zeros(8)
assert P_triv*P_std == sp.zeros(8)
assert P_sign*P_std == sp.zeros(8)

assert P_triv.rank() == 2
assert P_sign.rank() == 0
assert P_std.rank() == 6

# Vérification de l'isométrie des deux générateurs
generators = [(0,2,1), (1,0,2)]
isometry_checks = 0

for perm in generators:
    for i in range(8):
        for j in range(8):
            lhs = inner(
                transform(base_matrices[i], perm),
                transform(base_matrices[j], perm)
            )
            rhs = inner(base_matrices[i], base_matrices[j])
            assert sp.simplify(lhs-rhs) == 0
            isometry_checks += 1

print("Isométrie vérifiée :", isometry_checks, "comparaisons exactes")

# Passage des coordonnées aux tenseurs géométriques
def to_tensor(v):
    return sum(
        (v[i] * base_matrices[i] for i in range(8)),
        sp.zeros(3)
    ).applyfunc(sp.expand)

triv_coords = P_triv.columnspace()
std_coords = P_std.columnspace()

T_triv = [to_tensor(v) for v in triv_coords]
T_std = [to_tensor(v) for v in std_coords]

assert len(T_triv) == 2
assert len(T_std) == 6

def gram(A, B):
    return sp.Matrix(
        len(A), len(B),
        lambda i,j: inner(A[i], B[j])
    ).applyfunc(sp.factor)

G_triv = gram(T_triv, T_triv)
G_std = gram(T_std, T_std)
G_cross = gram(T_triv, T_std)

assert G_cross == sp.zeros(2,6)

# Positivité exacte par les mineurs principaux
def principal_minors_positive(G):
    minors = [
        sp.factor(G[:k,:k].det())
        for k in range(1, G.rows+1)
    ]
    assert all(m > 0 for m in minors)
    return minors

min_triv = principal_minors_positive(G_triv)
min_std = principal_minors_positive(G_std)

det_triv = sp.factor(G_triv.det())
det_std = sp.factor(G_std.det())

print("\n=== COMPOSANTE TRIVIALE ===")
print("Dimension :", len(T_triv))
print("Matrice de Gram :")
sp.pprint(G_triv)
print("Déterminant :", det_triv)
print("Mineurs principaux :", min_triv)

print("\n=== COMPOSANTE STANDARD ===")
print("Dimension :", len(T_std))
print("Matrice de Gram :")
sp.pprint(G_std)
print("Déterminant :", det_std)
print("Mineurs principaux :")
for m in min_std:
    print(m)

print("\n=== PRODUIT CROISE ===")
sp.pprint(G_cross)
print("Orthogonalité exacte :", G_cross == sp.zeros(2,6))

print("\n=== CONCLUSION ===")
print("Dimension totale :", len(T_triv)+len(T_std))
print("Rang trivial :", P_triv.rank())
print("Rang standard :", P_std.rank())
print("Composantes orthogonales : PASS")
print("Métriques positives : PASS")
print("STATUT : CALCUL EXACT TERMINE")


# ============================================================
# DECOMPOSITION ORTHOGONALE DES TROIS COPIES STANDARD
# ============================================================

print("\n=== TROIS COPIES DE LA REPRESENTATION STANDARD ===")

S = rho[(0,2,1)]
Tg = rho[(1,0,2)]

# Espace standard invariant par S avec valeur propre +1.
Cplus = (P_std * (I8 + S) / 2).columnspace()
assert len(Cplus) == 3

# Orthonormalisation au sens de la métrique géométrique,
# sans extraction de racines carrées.
v_coords = []
v_tensors = []

for v in Cplus:
    q = v
    for old, old_tensor in zip(v_coords, v_tensors):
        qt = to_tensor(q)
        coeff = sp.factor(
            inner(old_tensor, qt) / inner(old_tensor, old_tensor)
        )
        q = (q - coeff*old).applyfunc(sp.factor)

    qt = to_tensor(q)
    assert inner(qt, qt) > 0
    v_coords.append(q)
    v_tensors.append(qt)

assert len(v_coords) == 3

# Pour chaque v_i, w_i = 2*T(v_i)+v_i.
# Les deux vecteurs doivent former une copie standard.
w_coords = [(2*Tg*v + v).applyfunc(sp.factor) for v in v_coords]
w_tensors = [to_tensor(w) for w in w_coords]

copies = []
for i in range(3):
    vi, wi = v_coords[i], w_coords[i]

    assert S*vi == vi
    assert S*wi == -wi
    assert Tg*vi == (-vi+wi)/2
    assert Tg*wi == (3*vi+wi)/2

    copies.append([v_tensors[i], w_tensors[i]])

# Gram de chacune des trois copies.
G_copies = [gram(C, C) for C in copies]

# Orthogonalité entre les trois copies.
G_cross_copies = {}
for i in range(3):
    for j in range(i+1, 3):
        Gij = gram(copies[i], copies[j])
        G_cross_copies[(i,j)] = Gij
        assert Gij == sp.zeros(2,2)

# Vérification du rang total et de la somme directe.
all_vectors = [
    tensor for copy in copies for tensor in copy
]
all_coords = [
    v for pair in zip(v_coords, w_coords) for v in pair
]
assert sp.Matrix.hstack(*all_coords).rank() == 6

print("Nombre de copies :", len(copies))
print("Dimension de chaque copie : 2")
print("Dimension totale :", 2*len(copies))

for i, G in enumerate(G_copies, 1):
    print(f"\nGram de la copie {i} :")
    sp.pprint(G)
    print("Déterminant :", sp.factor(G.det()))
    assert G.det() > 0

print("\n=== COUPLAGES ENTRE COPIES ===")
for key, G in G_cross_copies.items():
    print(f"Copies {key[0]+1} et {key[1]+1} :")
    sp.pprint(G)

print("\nOrthogonalité des trois copies : PASS")
print("Stabilité de chaque copie sous S3 : PASS")
print("Somme directe de dimension 6 : PASS")

rapport = [
    "DECOMPOSITION ORTHOGONALE DES TROIS COPIES STANDARD",
    "",
    "Dimension standard : 6",
    "Nombre de copies : 3",
    "Dimension de chaque copie : 2",
    "",
]

for i, G in enumerate(G_copies, 1):
    rapport += [
        f"Gram copie {i} :",
        str(G),
        f"Determinant copie {i} : {sp.factor(G.det())}",
        ""
    ]

rapport += [
    "Gram croises :",
    *[f"{k} : {v}" for k,v in G_cross_copies.items()],
    "",
    "Trois copies stables sous S3 : PASS",
    "Orthogonalite mutuelle : PASS",
    "Somme directe de dimension 6 : PASS",
    "Calculs exacts sur Q.",
    "STATUT : CALCUL EXACT TERMINE"
]

fout = Path("TROIS_COPIES_STANDARD_S3_001_REEXEC.txt")
with fout.open("x", encoding="utf-8") as f:
    f.write("\n".join(rapport) + "\n")

print("\nRapport spécifique créé :", fout)


lines = [
    "METRIQUE DES ISOTYPES S3 SUR E_S3",
    "",
    "Dimension E_S3 : 8",
    "Dimension composante triviale : 2",
    "Dimension composante standard : 6",
    "",
    "Gram composante triviale :",
    str(G_triv),
    "",
    "Determinant trivial :",
    str(det_triv),
    "",
    "Gram composante standard :",
    str(G_std),
    "",
    "Determinant standard :",
    str(det_std),
    "",
    "Gram croise :",
    str(G_cross),
    "",
    "Isometrie des generateurs : PASS",
    "Orthogonalite des deux composantes : PASS",
    "Positivite des deux metriques : PASS",
    "Calculs exacts sur Q.",
    "STATUT : CALCUL EXACT TERMINE"
]

out = Path("METRIQUE_ISOTYPES_S3_DIM8_003.txt")
with out.open("x", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")


# EXTRACTION DES SIX TENSEURS GEOMETRIQUES EXPLICITES
print("\n=== EXTRACTION DES SIX TENSEURS ===")

lignes = [
    "SIX TENSEURS DES TROIS COPIES STANDARD DE S3",
    "Coordonnees dans la base exacte de huit tenseurs, puis matrices polynomiales.",
    "Calculs exacts sur Q.",
    ""
]

assert len(copies) == 3
assert len(v_coords) == 3
assert len(w_coords) == 3

for i in range(3):
    for j, (nom, coords, tensor) in enumerate([
        ("V", v_coords[i], copies[i][0]),
        ("W", w_coords[i], copies[i][1])
    ], 1):
        assert tensor != sp.zeros(3)
        lignes += [
            "=" * 60,
            f"COPIE STANDARD {i+1} — TENSEUR {nom}",
            "",
            "Coordonnees exactes dans la base de dimension 8 :",
            sp.sstr(coords),
            "",
            "Matrice polynomiale 3 x 3 :",
            sp.sstr(tensor),
            ""
        ]

assert sp.Matrix.hstack(*[
    v for pair in zip(v_coords, w_coords) for v in pair
]).rank() == 6

lignes += [
    "Rang des six directions : 6",
    "Trois copies de dimension 2 : PASS",
    "Calcul exact termine."
]

rapport = Path("REPRESENTANTS_COPIES_STANDARD_S3_001.txt")
with rapport.open("x", encoding="utf-8") as f:
    f.write("\n".join(lignes) + "\n")

print("Six tenseurs extraits exactement.")
print("Rapport créé :", rapport)
print("Aucun ancien rapport modifié.")
