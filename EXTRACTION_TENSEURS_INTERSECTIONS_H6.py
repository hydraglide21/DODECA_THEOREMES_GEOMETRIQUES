import json
import sympy as sp
from pathlib import Path

x, y, z = sp.symbols("x y z")
VARS = (x, y, z)

data = json.loads(Path("TENSEURS_39_V1.json").read_text())
raw = Path("BASE_INTERSECTION_6_20261205_100444.txt").read_text()

# Lecture des vecteurs de base
import re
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

assert sorted(vectors) == [1,2,3,4,5,6]

# Reconstruction exacte des 39 tenseurs
T = []
for rawM in data["tensors"]:
    M = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            M[i,j] = sp.sympify(
                rawM[i][j], locals={"x":x, "y":y, "z":z}
            )
    T.append(M)

# Reconstruction de H6
basis = []
for k in range(1,7):
    M = sp.zeros(3)
    for i in range(39):
        M += vectors[k][i] * T[i]
    basis.append(M)

def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i],i] = 1
    sub = {VARS[i]: VARS[p[i]] for i in range(3)}
    return P * M.subs(sub, simultaneous=True) * P.T

# H1 = identité ; H2 = (12) ; H3 = (132)
H1 = basis
H2 = [transform(M,(1,0,2)) for M in basis]
H3 = [transform(M,(2,0,1)) for M in basis]

# Vecteurs d'intersection lus dans les coordonnées locales
intersections = [
    ("H1_INTER_H2", H1[2], H2[2]),
    ("H1_INTER_H3", H1[0], H3[2]),
    ("H2_INTER_H3", H2[0], H3[0]),
]

out = []
for name, M1, M2 in intersections:
    M1 = M1.applyfunc(sp.expand)
    M2 = M2.applyfunc(sp.expand)
    residual = (M1-M2).applyfunc(sp.expand)

    print("\n===", name, "===")
    print("Matrice dans le premier espace :")
    sp.pprint(M1)
    print("Matrice dans le second espace :")
    sp.pprint(M2)
    print("Égalité exacte :", residual == sp.zeros(3))

    out.append(f"\n=== {name} ===\n")
    out.append("Matrice :\n")
    out.append(sp.sstr(M1) + "\n")
    out.append("Égalité exacte : " + str(residual == sp.zeros(3)) + "\n")

report = Path("RAPPORT_TENSEURS_INTERSECTIONS_H6.txt")
assert not report.exists(), "Le rapport existe déjà : arrêt sans écrasement."
report.write_text("".join(out), encoding="utf-8")

print("\nRapport créé :", report)
print("Aucun fichier source modifié.")
