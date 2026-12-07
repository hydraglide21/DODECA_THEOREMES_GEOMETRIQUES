import json
import re
import sympy as sp
from pathlib import Path

SRC = Path("TENSEURS_39_V1.json")
BASE = Path("BASE_INTERSECTION_6_20261205_100444.txt")
OUT = Path("INVARIANCE_H6_REFLEXION_ECHANGE_003.txt")

assert SRC.is_file(), "TENSEURS_39_V1.json absent"
assert BASE.is_file(), "Base H6 absente"
assert not OUT.exists(), "Rapport deja existant : arret"

x, y, z = sp.symbols("x y z")
loc = {"x": x, "y": y, "z": z}

data = json.loads(SRC.read_text())
assert data["count"] == 39

T = []
for tensor in data["tensors"]:
    T.append(sp.Matrix([
        [sp.sympify(tensor[i][j], locals=loc) for j in range(3)]
        for i in range(3)
    ]))

vectors = {}
current = None

for line in BASE.read_text().splitlines():
    m = re.search(r"VECTEUR\s+(\d+)", line, re.I)
    if m:
        current = int(m.group(1))
        vectors[current] = {}
        continue

    m = re.match(r"\s*(\d+)\s*:\s*(-?\d+(?:/\d+)?)\s*$", line)
    if m and current is not None:
        vectors[current][int(m.group(1))] = sp.Rational(m.group(2))

assert len(vectors) == 6, "Il faut exactement 6 vecteurs"
for k in range(1, 7):
    assert len(vectors[k]) == 39, f"V{k} incomplet"

B = sp.Matrix(39, 6, lambda i, j: vectors[j+1][i])
assert B.rank() == 6

S = sp.diag(-1, 1, 1)
P = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])

def combination(c):
    A = sp.zeros(3)
    for i in range(39):
        A += c[i] * T[i]
    return A

def reflection(A):
    return S * A.subs(x, -x) * S

def exchange(A):
    A2 = A.subs({y: z, z: y}, simultaneous=True)
    return P * A2 * P.T

def flatten(A):
    result = {}
    for i in range(3):
        for j in range(3):
            poly = sp.Poly(sp.expand(A[i, j]), x, y, z)
            for powers, coeff in poly.terms():
                result[(i, j, powers)] = coeff
    return result

basis = [combination(B[:, j]) for j in range(6)]
flat = [flatten(A) for A in basis]
keys = sorted(set().union(*(set(d) for d in flat)))

M = sp.Matrix(
    len(keys), 6,
    lambda i, j: flat[j].get(keys[i], 0)
)
assert M.rank() == 6

def coordinates(A):
    d = flatten(A)
    v = sp.Matrix([d.get(k, 0) for k in keys])

    if M.row_join(v).rank() != 6:
        return None

    solution, parameters = M.gauss_jordan_solve(v)
    assert parameters.rows == 0
    solution = solution.applyfunc(sp.factor)
    assert M * solution == v
    return solution

def test_transformation(name, transform):
    matrix = sp.zeros(6)
    results = []

    for j, A in enumerate(basis):
        c = coordinates(transform(A))
        if c is None:
            results.append((j + 1, False))
        else:
            matrix[:, j] = c
            results.append((j + 1, True))

    return matrix, results

R6, result_R = test_transformation("REFLEXION", reflection)
P6, result_P = test_transformation("ECHANGE", exchange)

lines = [
    "INVARIANCE EXACTE DE H6",
    "Calcul en arithmetique rationnelle exacte",
    "",
    "REFLEXION :"
]

for k, ok in result_R:
    lines.append(f"V{k} appartient a H6 apres reflexion : {ok}")

lines += ["", "ECHANGE :"]

for k, ok in result_P:
    lines.append(f"V{k} appartient a H6 apres echange : {ok}")

all_R = all(ok for _, ok in result_R)
all_P = all(ok for _, ok in result_P)

lines += [
    "",
    f"H6 invariant par reflexion : {all_R}",
    f"H6 invariant par echange : {all_P}"
]

if all_R:
    lines += ["", "MATRICE REFLEXION R6 :", str(R6),
              f"R6^2 = I : {R6**2 == sp.eye(6)}"]

if all_P:
    lines += ["", "MATRICE ECHANGE P6 :", str(P6),
              f"P6^2 = I : {P6**2 == sp.eye(6)}"]

if all_R and all_P:
    lines += [
        "",
        f"R6 P6 = P6 R6 : {R6*P6 == P6*R6}"
    ]

lines += ["", "FIN DU TEST"]

report = "\n".join(lines) + "\n"
OUT.write_text(report)
print(report)
print("Rapport enregistre :", OUT)
