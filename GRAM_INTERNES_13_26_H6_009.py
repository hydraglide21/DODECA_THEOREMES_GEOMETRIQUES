import json
import sympy as sp
from pathlib import Path

src = Path("TENSEURS_39_V1.json")
out = Path("GRAM_INTERNES_13_26_H6_009.txt")

if not src.is_file():
    raise SystemExit("Source absente.")
if out.exists():
    raise SystemExit("Rapport existant : arrêt.")

data = json.loads(src.read_text())
x,y,z = sp.symbols("x y z")
loc = {"x":x, "y":y, "z":z}

plus = [2,7,8,10,18,19,20,24,25,27,31,34,37]
moins = [0,1,3,4,5,6,9,11,12,13,14,15,16,17,
         21,22,23,26,28,29,30,32,33,35,36,38]

T = []
for k in range(39):
    T.append([
        [sp.Poly(
            sp.sympify(str(data["tensors"][k][i][j]), locals=loc),
            x,y,z
        ) for j in range(3)]
        for i in range(3)
    ])

def integrale_produit(A,B):
    P = sp.Poly(0,x,y,z)
    for i in range(3):
        for j in range(3):
            P += A[i][j] * B[i][j]

    total = sp.Rational(0)
    for (a,b,c), coeff in P.terms():
        if a%2 or b%2 or c%2:
            continue
        total += coeff / (
            2**a*(a+1)*2**b*(b+1)*2**c*(c+1)
        )
    return sp.factor(total)

def gram(indices):
    n = len(indices)
    G = sp.zeros(n,n)

    for i in range(n):
        for j in range(i,n):
            v = integrale_produit(
                T[indices[i]], T[indices[j]]
            )
            G[i,j] = v
            G[j,i] = v

    return G

print("Calcul du Gram negatif (26 x 26)...")
Gm = gram(moins)

print("Calcul du Gram positif (13 x 13)...")
Gp = gram(plus)

print("Calcul des rangs exacts...")
rm = Gm.rank()
rp = Gp.rank()

print("Calcul des determinants exacts...")
dm = Gm.det(method="domain-ge")
dp = Gp.det(method="domain-ge")

result = [
    "GRAMS INTERNES DES DEUX FAMILLES",
    "",
    "FAMILLE NEGATIVE",
    f"Dimension : {len(moins)}",
    f"Rang exact : {rm}",
    f"Determinant exact : {dm}",
    f"Non degenerescente : {dm != 0}",
    "",
    "FAMILLE POSITIVE",
    f"Dimension : {len(plus)}",
    f"Rang exact : {rp}",
    f"Determinant exact : {dp}",
    f"Non degenerescente : {dp != 0}",
    "",
    f"Rang total : {rm+rp}",
]

rapport = "\n".join(result)
out.write_text(rapport+"\n")
print("\n"+rapport)
print("\nRAPPORT ENREGISTRE :", out)
