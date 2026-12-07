import sympy as sp
from pathlib import Path
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== ANGLES PRINCIPAUX E_R / H1 ===")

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

# Projection exacte de M23 sur H1
G1 = sp.Matrix(6, 6, lambda i,j: inner(BASIS[i], BASIS[j]))
b = sp.Matrix([inner(v, M23) for v in BASIS])
coeffs = G1.LUsolve(b)

p = sum(
    (coeffs[i] * BASIS[i] for i in range(6)),
    sp.zeros(3)
).applyfunc(sp.expand)

R1 = (M23-p).applyfunc(sp.expand)
R2 = g(R1)
R3 = h(R1)
RES = [R1, R2, R3]

# Gram exact des résidus
GR = sp.Matrix(3, 3, lambda i,j: inner(RES[i], RES[j]))
d = sp.Rational(3265450061, 541776936960)

assert GR == d * sp.eye(3)
assert G1.det() != 0

# Matrice croisée : 3 résidus x 6 vecteurs de H1
C = sp.Matrix(3, 6, lambda i,j: inner(RES[i], BASIS[j]))

# Cosinus carrés des angles principaux
K = (C * G1.inv() * C.T / d).applyfunc(sp.factor)
K = K.applyfunc(sp.factor)

assert K == K.T

charpoly = sp.factor(K.charpoly().as_expr())
eigenvalues = K.eigenvals()

print("\nMatrice K exacte :")
sp.pprint(K)

print("\nPolynôme caractéristique factorisé :")
sp.pprint(charpoly)

print("\nValeurs propres exactes (cosinus carres) :")
for ev, mult in eigenvalues.items():
    print("Valeur propre :", sp.factor(ev), "| multiplicité :", mult)

print("\nAngles principaux en degrés :")
numeric_eigenvalues = [
    float(sp.re(ev.evalf(30)))
    for ev in eigenvalues
    for _ in range(eigenvalues[ev])
]

numeric_eigenvalues.sort(reverse=True)

angles = []
for value in numeric_eigenvalues:
    if value < -1e-12 or value > 1+1e-12:
        raise ArithmeticError("Cosinus carre hors de [0,1]")
    value = min(1.0, max(0.0, value))
    angle = float(sp.acos(sp.Float(value, 30)).evalf(20)
                  * 180 / sp.pi)
    angles.append(angle)
    print(f"cos² = {value:.15g} ; angle = {angle:.12f}°")

lines = [
    "ANGLES PRINCIPAUX ENTRE E_R ET H1",
    "",
    f"Norme carree commune des residus d = {d}",
    "",
    "Matrice croisee C :",
    str(C),
    "",
    "Matrice K = C G1^(-1) C^T / d :",
    str(K),
    "",
    f"Polynome caracteristique : {charpoly}",
    "",
    "Valeurs propres exactes :",
    str(eigenvalues),
    "",
    "Angles principaux en degres :",
    str(angles),
    "",
    "Calcul rationnel exact pour K ; approximation uniquement pour les angles.",
    "STATUT : CALCUL TERMINE"
]

report = "\n".join(lines) + "\n"
out = Path("ANGLES_PRINCIPAUX_ER_H1_001.txt")

with out.open("x", encoding="utf-8") as f:
    f.write(report)

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")
