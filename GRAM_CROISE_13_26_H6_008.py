import json
import sympy as sp
from pathlib import Path

src = Path("TENSEURS_39_V1.json")
out = Path("GRAM_CROISE_13_26_H6_008.txt")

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
        [sp.sympify(str(data["tensors"][k][i][j]), locals=loc)
         for j in range(3)]
        for i in range(3)
    ])

def integrale(P):
    total = sp.Rational(0)
    for (a,b,c), coeff in sp.Poly(P,x,y,z).terms():
        if a%2 or b%2 or c%2:
            continue
        total += coeff/(2**a*(a+1)*2**b*(b+1)*2**c*(c+1))
    return sp.factor(total)

total = 0
impairs = 0
nuls = 0
erreurs = []

for i in plus:
    for j in moins:
        P = sp.expand(sum(
            T[i][a][b]*T[j][a][b]
            for a in range(3) for b in range(3)
        ))

        total += 1
        if sp.expand(P.subs(x,-x)+P) == 0:
            impairs += 1

        I = integrale(P)
        if I == 0:
            nuls += 1
        else:
            erreurs.append((i,j,I))

rapport = [
    "GRAM CROISE DES 39 TENSEURS",
    f"Produits croises : {total}",
    f"Impairs en x : {impairs}",
    f"Integrales nulles : {nuls}",
    f"Integrales non nulles : {len(erreurs)}",
    f"Tous impairs : {impairs == total}",
    f"Orthogonalite exacte : {nuls == total}",
]

if erreurs:
    rapport += ["Anomalies :"] + [str(e) for e in erreurs[:10]]

texte = "\n".join(rapport)
out.write_text(texte+"\n")
print(texte)
print("\nRAPPORT ENREGISTRE :", out)
