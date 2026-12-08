import sympy as sp
from pathlib import Path
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== DECOMPOSITION ORTHOGONALE DES DEUX MODES ===")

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

# Reconstruction des résidus
_, p = projection_H1(M23)
R1 = (M23-p).applyfunc(sp.expand)
R2 = g(R1)
R3 = h(R1)

Qmoins = (R2-R3).applyfunc(sp.expand)
Qplus = (R2+R3).applyfunc(sp.expand)

# Projections
cmoins, Pmoins = projection_H1(Qmoins)
cplus, Pplus = projection_H1(Qplus)

# Composantes orthogonales
Nmoins = (Qmoins-Pmoins).applyfunc(sp.expand)
Nplus = (Qplus-Pplus).applyfunc(sp.expand)

# Normes exactes
nQm = inner(Qmoins,Qmoins)
nQp = inner(Qplus,Qplus)
nPm = inner(Pmoins,Pmoins)
nPp = inner(Pplus,Pplus)
nNm = inner(Nmoins,Nmoins)
nNp = inner(Nplus,Nplus)

# Contrôles d'orthogonalité
orth_m = [inner(Nmoins,v) for v in BASIS]
orth_p = [inner(Nplus,v) for v in BASIS]

assert all(v == 0 for v in orth_m)
assert all(v == 0 for v in orth_p)

assert sp.expand(nQm-nPm-nNm) == 0
assert sp.expand(nQp-nPp-nNp) == 0

assert inner(Pmoins,Nmoins) == 0
assert inner(Pplus,Nplus) == 0

assert inner(Pmoins,Pplus) == 0
assert inner(Nmoins,Nplus) == 0

print("\nNORMES CARREES :")
print("||Q-||² =", nQm)
print("||P(Q-)||² =", nPm)
print("||N-||² =", nNm)
print("||Q+||² =", nQp)
print("||P(Q+)||² =", nPp)
print("||N+||² =", nNp)

print("\nRAPPORTS D'ENERGIE :")
print("||P(Q-)||² / ||Q-||² =", sp.factor(nPm/nQm))
print("||N-||² / ||Q-||² =", sp.factor(nNm/nQm))
print("||P(Q+)||² / ||Q+||² =", sp.factor(nPp/nQp))
print("||N+||² / ||Q+||² =", sp.factor(nNp/nQp))

print("\nCONTROLES :")
print("N- orthogonal à H1 :", all(v == 0 for v in orth_m))
print("N+ orthogonal à H1 :", all(v == 0 for v in orth_p))
print("Décompositions exactes :", True)
print("<N-,N+> =", inner(Nmoins,Nplus))

lines = [
    "DECOMPOSITION ORTHOGONALE DES MODES Q- ET Q+",
    "",
    "Q- = P(Q-) + N-",
    "Q+ = P(Q+) + N+",
    "",
    "Coefficients P(Q-) :", str(list(cmoins)),
    "Coefficients P(Q+) :", str(list(cplus)),
    "",
    "Normes carrees :",
    f"||Q-||² = {nQm}",
    f"||P(Q-)||² = {nPm}",
    f"||N-||² = {nNm}",
    f"||Q+||² = {nQp}",
    f"||P(Q+)||² = {nPp}",
    f"||N+||² = {nNp}",
    "",
    "Rapports d'energie :",
    f"P(Q-) = {sp.factor(nPm/nQm)}",
    f"N- = {sp.factor(nNm/nQm)}",
    f"P(Q+) = {sp.factor(nPp/nQp)}",
    f"N+ = {sp.factor(nNp/nQp)}",
    "",
    f"<N-,N+> = {inner(Nmoins,Nplus)}",
    "Orthogonalite a H1 et decompositions verifiees exactement.",
    "STATUT : CALCUL EXACT TERMINE"
]

out = Path("DECOMPOSITION_MODES_QPLUS_QMOINS_H1_001.txt")
with out.open("x", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")

print("\nRapport créé :", out)
print("Aucun ancien fichier modifié.")
