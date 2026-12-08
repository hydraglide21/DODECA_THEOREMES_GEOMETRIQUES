import json
import urllib.request
import sympy as sp
import re

BASE = "https://raw.githubusercontent.com/hydraglide21/DODECA_GEOMETRIE_METRIQUE_6D_20261205/main/"

def download(name):
    url = BASE + name
    req = urllib.request.Request(
        url, headers={"User-Agent": "DODECA-audit"}
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read().decode("utf-8")

print("1. Téléchargement des deux fichiers...")
data = json.loads(download("TENSEURS_39_V1.json"))
raw = download("BASE_INTERSECTION_6_20261205_100444.txt")

assert data.get("schema") == "DODECA_TENSEURS_39_V1"
assert len(data["tensors"]) == 39

print("   Tenseurs :", len(data["tensors"]))
print("   Base : fichier téléchargé")

x, y, z = sp.symbols("x y z")
local = {"x": x, "y": y, "z": z}

print("2. Reconstruction des 39 tenseurs...")
T = []
for rawM in data["tensors"]:
    M = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            M[i,j] = sp.sympify(rawM[i][j], locals=local)
    T.append(M)

print("3. Lecture de la base rationnelle...")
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
        idx = int(m.group(1))
        if 0 <= idx < 39:
            vectors[current][idx] = sp.Rational(m.group(2))

assert sorted(vectors) == [1,2,3,4,5,6]
assert all(len(vectors[k]) == 39 for k in vectors)

B = []
for k in range(1,7):
    M = sp.zeros(3)
    for i in range(39):
        M += vectors[k][i] * T[i]
    B.append(M)

# H_{-+} = span(V1+V3, V2, V6)
H = [B[0] + B[2], B[1], B[5]]

print("4. Construction de W...")
def F(a,b):
    return (
        sp.Rational(5,2)*(a**4+b**4)
        - sp.Rational(65,72)*(a**2+b**2)
        + sp.Rational(2285,15552)
    )

M12 = sp.zeros(3)
M13 = sp.zeros(3)
M23 = sp.zeros(3)

M12[0,1] = M12[1,0] = F(x,y)
M13[0,2] = M13[2,0] = F(x,z)
M23[1,2] = M23[2,1] = F(y,z)

W = [M12, M13, M23]

# Coordonnées exactes dans la base des monômes
def coeffs(M):
    d = {}
    for i in range(3):
        for j in range(3):
            P = sp.Poly(M[i,j], x,y,z, domain=sp.QQ)
            for mon,c in P.terms():
                d[(i,j,*mon)] = c
    return d

print("5. Mise en coordonnées...")
all_objects = T + W + H
dicts = [coeffs(M) for M in all_objects]

keys = sorted(set().union(*(set(d) for d in dicts)))

def make_matrix(ds):
    return sp.Matrix([
        [d.get(k, 0) for d in ds]
        for k in keys
    ])

AT = make_matrix(dicts[:39])
AW = make_matrix(dicts[39:42])
AH = make_matrix(dicts[42:45])
AWH = make_matrix(dicts[39:45])

print("6. Calcul des rangs exacts sur Q...")
rT = AT.rank()
rW = AW.rank()
rH = AH.rank()
rWH = AWH.rank()
rI = rW + rH - rWH

print("\n========== RESULTATS ==========")
print("Rang des 39 tenseurs :", rT)
print("Dimension W :", rW)
print("Dimension H_-+ :", rH)
print("Dimension W + H_-+ :", rWH)
print("Dimension W inter H_-+ :", rI)

print("\n========== CONCLUSION ==========")
if rT != 39:
    print("ATTENTION : les 39 tenseurs ne sont pas indépendants.")
elif rW != 3 or rH != 3:
    print("ATTENTION : dimensions inattendues.")
elif rI == 3:
    print("W = H_-+")
elif rI == 2:
    print("Intersection de dimension 2.")
elif rI == 1:
    print("Intersection de dimension 1.")
elif rI == 0:
    print("Intersection nulle : somme directe.")
else:
    print("Résultat inattendu.")

print("\nAUDIT TERMINE.")
