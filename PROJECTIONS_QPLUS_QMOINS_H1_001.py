import sympy as sp
from pathlib import Path
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== PROJECTIONS DES DEUX MODES SUR H1 ===")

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
    PX = sum(
        (coeffs[i] * BASIS[i] for i in range(6)),
        sp.zeros(3)
    ).applyfunc(sp.expand)
    return coeffs, PX

# Reconstruction exacte des trois résidus
_, p = projection_H1(M23)
R1 = (M23-p).applyfunc(sp.expand)
R2 = g(R1)
R3 = h(R1)

d = sp.Rational(3265450061, 541776936960)

assert inner(R1,R1) == d
assert inner(R2,R2) == d
assert inner(R3,R3) == d
assert inner(R2,R3) == 0

# Deux directions propres
Qmoins = (R2-R3).applyfunc(sp.expand)
Qplus = (R2+R3).applyfunc(sp.expand)

# Projections exactes sur H1
cmoins, Pmoins = projection_H1(Qmoins)
cplus, Pplus = projection_H1(Qplus)

# Normes et produits scalaires
nQmoins = inner(Qmoins,Qmoins)
nQplus = inner(Qplus,Qplus)

nPmoins = inner(Pmoins,Pmoins)
nPplus = inner(Pplus,Pplus)

cross = inner(Pmoins,Pplus)

lambda_moins = sp.factor(nPmoins/nQmoins)
lambda_plus = sp.factor(nPplus/nQplus)

# Contrôles exacts
assert nQmoins == 2*d
assert nQplus == 2*d
assert cross == 0
assert inner(Qmoins,Qplus) == 0

assert lambda_moins == sp.Rational(
    3265450061, 5696460160
)

lambda_plus_attendu = sp.Rational(
    33393132333125486651836785361706066207495743997,
    52160168042443694205561902198347478288746758400
)

assert lambda_plus == lambda_plus_attendu

# Les projections restent dans les deux secteurs
assert inner(Pmoins, Pplus) == 0

print("\nCOEFFICIENTS DE P_H1(Q-) DANS V1,...,V6 :")
for i, v in enumerate(cmoins):
    print(f"V{i+1} :", sp.factor(v))

print("\nCOEFFICIENTS DE P_H1(Q+) DANS V1,...,V6 :")
for i, v in enumerate(cplus):
    print(f"V{i+1} :", sp.factor(v))

print("\nNORMES CARREES :")
print("||Q-||² =", nQmoins)
print("||P(Q-)||² =", nPmoins)
print("||Q+||² =", nQplus)
print("||P(Q+)||² =", nPplus)

print("\nCOSINUS CARRES EXACTS :")
print("lambda- =", lambda_moins)
print("lambda+ =", lambda_plus)

print("\nPRODUIT DES PROJECTIONS :")
print("<P(Q-),P(Q+)> =", cross)

print("\nTOUS LES CONTROLES EXACTS : PASS")

lines = [
    "PROJECTIONS DES MODES Q- ET Q+ SUR H1",
    "",
    "Q- = R2 - R3",
    "Q+ = R2 + R3",
    "",
    "Coefficients de P_H1(Q-) :",
    str(list(cmoins)),
    "",
    "Coefficients de P_H1(Q+) :",
    str(list(cplus)),
    "",
    "Normes carrees :",
    f"||Q-||² = {nQmoins}",
    f"||P(Q-)||² = {nPmoins}",
    f"||Q+||² = {nQplus}",
    f"||P(Q+)||² = {nPplus}",
    "",
    f"lambda- = {lambda_moins}",
    f"lambda+ = {lambda_plus}",
    "",
    f"<P(Q-),P(Q+)> = {cross}",
    "",
    "STATUT : CALCUL EXACT ET CONTROLES VALIDES"
]

out = Path("PROJECTIONS_QPLUS_QMOINS_H1_001.txt")
with out.open("x", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")

