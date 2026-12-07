import json
import re
import sympy as sp
from pathlib import Path

x, y, z = sp.symbols("x y z")
VARS = (x, y, z)

TENSOR_FILE = Path("TENSEURS_39_V1.json")
BASE_FILE = Path("BASE_INTERSECTION_6_20261205_100444.txt")

# 1. Lecture exacte des 39 tenseurs
data = json.loads(TENSOR_FILE.read_text())
assert data["count"] == 39
assert len(data["tensors"]) == 39

T = []
for raw_matrix in data["tensors"]:
    M = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            M[i, j] = sp.sympify(
                raw_matrix[i][j],
                locals={"x": x, "y": y, "z": z}
            )
    T.append(M)

# 2. Lecture exacte des six vecteurs de base
raw = BASE_FILE.read_text()
vectors = {}
current = None

for line in raw.splitlines():
    match = re.fullmatch(r"\s*VECTEUR\s+(\d+)\s*", line)
    if match:
        current = int(match.group(1))
        vectors[current] = [sp.Rational(0)] * 39
        continue

    match = re.fullmatch(r"\s*(\d+):\s*(.*?)\s*", line)
    if match and current is not None:
        index = int(match.group(1))
        if 0 <= index < 39:
            vectors[current][index] = sp.Rational(match.group(2))

assert sorted(vectors) == [1, 2, 3, 4, 5, 6]
assert all(len(v) == 39 for v in vectors.values())

basis = []
for k in range(1, 7):
    M = sp.zeros(3)
    for i in range(39):
        if vectors[k][i]:
            M += vectors[k][i] * T[i]
    basis.append(M)

# 3. Transformation simultanée x <-> y et axes 0 <-> 1
P = sp.Matrix([
    [0, 1, 0],
    [1, 0, 0],
    [0, 0, 1]
])

def transform(M):
    substituted = M.subs({x: y, y: x}, simultaneous=True)
    return P * substituted * P.T

basis2 = [transform(M) for M in basis]

# 4. Coordonnées polynomiales exactes des matrices
def coefficient_dict(M):
    result = {}
    for i in range(3):
        for j in range(3):
            poly = sp.Poly(M[i, j], x, y, z, domain=sp.QQ)
            for monomial, coeff in poly.terms():
                result[(i, j, *monomial)] = coeff
    return result

Acols = [coefficient_dict(M) for M in basis]
Bcols = [coefficient_dict(M) for M in basis2]

keys = sorted(set().union(
    *(set(d.keys()) for d in Acols + Bcols)
))

A = sp.Matrix([
    [d.get(k, 0) for d in Acols]
    for k in keys
])
B = sp.Matrix([
    [d.get(k, 0) for d in Bcols]
    for k in keys
])

# 5. Intersection : A*u = B*v
C = A.row_join(-B)
kernel = C.nullspace()

print("=== AUDIT EXACT H1 / H2 ===")
print("Dimensions des deux espaces :", A.rank(), B.rank())
print("Rang de [A|-B] :", C.rank())
print("Dimension du noyau :", len(kernel))

if len(kernel) != 1:
    print("INTERSECTION NON CONCLUE : dimension différente de 1.")
else:
    q = kernel[0]
    u = q[:6, :]
    v = q[6:, :]

    first = next(a for a in u if a != 0)
    u = u / first
    v = v / first

    print("\nCoordonnées dans la base H1 :")
    for i, a in enumerate(u, 1):
        print(f"V{i} :", a)

    print("\nCoordonnées dans la base transformée H2 :")
    for i, a in enumerate(v, 1):
        print(f"V{i} :", a)

    print("\nVérification exacte A*u = B*v :",
          A*u == B*v)
    print("Résidu nul :", C * q == sp.zeros(C.rows, 1))
