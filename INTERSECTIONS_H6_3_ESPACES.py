import json
import re
import sympy as sp
from pathlib import Path

x, y, z = sp.symbols("x y z")
vars_ = (x, y, z)

data = json.loads(Path("TENSEURS_39_V1.json").read_text())
raw = Path("BASE_INTERSECTION_6_20261205_100444.txt").read_text()

# Lecture des six vecteurs
vectors = {}
current = None

for line in raw.splitlines():
    m = re.fullmatch(r"\s*VECTEUR\s+(\d+)\s*", line)
    if m:
        current = int(m.group(1))
        vectors[current] = [sp.Rational(0)] * 39
        continue
    m = re.fullmatch(r"\s*(\d+):\s*(.*?)\s*", line)
    if m and current is not None:
        i = int(m.group(1))
        if 0 <= i < 39:
            vectors[current][i] = sp.Rational(m.group(2))

assert sorted(vectors) == [1, 2, 3, 4, 5, 6]

# Reconstruction exacte des tenseurs
T = []
for rawM in data["tensors"]:
    M = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            M[i,j] = sp.sympify(
                rawM[i][j], locals={"x":x, "y":y, "z":z}
            )
    T.append(M)

basis = []
for k in range(1, 7):
    M = sp.zeros(3)
    for i in range(39):
        M += vectors[k][i] * T[i]
    basis.append(M)

# Permutation simultanée des variables et des axes
def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i], i] = 1
    sub = {vars_[i]: vars_[p[i]] for i in range(3)}
    return P * M.subs(sub, simultaneous=True) * P.T

# H1 = identité ; H2 = (12) ; H3 = (132)
H1 = basis
H2 = [transform(M, (1,0,2)) for M in basis]
H3 = [transform(M, (2,0,1)) for M in basis]

def coeff_dict(M):
    d = {}
    for i in range(3):
        for j in range(3):
            poly = sp.Poly(M[i,j], x,y,z, domain=sp.QQ)
            for mon, c in poly.terms():
                d[(i,j,*mon)] = c
    return d

D1 = [coeff_dict(M) for M in H1]
D2 = [coeff_dict(M) for M in H2]
D3 = [coeff_dict(M) for M in H3]

keys = sorted(set().union(
    *(set(d) for d in D1 + D2 + D3)
))

def matrix_from_dicts(ds):
    return sp.Matrix([
        [d.get(k, 0) for d in ds]
        for k in keys
    ])

A1 = matrix_from_dicts(D1)
A2 = matrix_from_dicts(D2)
A3 = matrix_from_dicts(D3)

def audit_pair(name, A, B):
    C = A.row_join(-B)
    ker = C.nullspace()
    print(f"\n=== {name} ===")
    print("Rang concaténé :", C.rank())
    print("Dimension intersection :", len(ker))

    if len(ker) == 1:
        q = ker[0]
        u = q[:6, :]
        v = q[6:, :]
        first = next(a for a in u if a != 0)
        u, v = u/first, v/first

        print("Coordonnées premier espace :")
        for i,a in enumerate(u,1):
            print(f"V{i} :", a)

        print("Coordonnées second espace :")
        for i,a in enumerate(v,1):
            print(f"V{i} :", a)

        print("Égalité exacte :", A*u == B*v)
        print("Résidu nul :", C*q == sp.zeros(C.rows,1))
    elif len(ker) == 0:
        print("Intersection réduite à {0}.")
    else:
        print("Base de l'intersection de dimension supérieure à 1.")

    return ker

k13 = audit_pair("H1 INTER H3", A1, A3)
k23 = audit_pair("H2 INTER H3", A2, A3)

# Intersection triple : A1*u = A2*v et A1*u = A3*w
Z = sp.zeros(A1.rows, 6)
C3 = A1.row_join(-A2).row_join(Z)
C4 = A1.row_join(Z).row_join(-A3)
C = C3.col_join(C4)

print("\n=== INTERSECTION TRIPLE ===")
print("Rang du système :", C.rank())
print("Dimension H1 inter H2 inter H3 :", len(C.nullspace()))
print("Vérification des rangs individuels :",
      A1.rank(), A2.rank(), A3.rank())
