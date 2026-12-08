import sympy as sp
from itertools import permutations
import AUDIT_W_HMOINSPLUS_001 as a

print("=== OPERATEUR TOTAL DES TROIS PROJECTIONS ===")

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

def projection(B, X):
    G = sp.Matrix(len(B), len(B),
                  lambda i,j: inner(B[i], B[j]))
    b = sp.Matrix([inner(v, X) for v in B])
    coeffs = G.LUsolve(b)
    return sum(
        (coeffs[i] * B[i] for i in range(len(B))),
        sp.zeros(3)
    ).applyfunc(sp.expand)

# Trois espaces H1, H2, H3
H1 = list(a.B)
H2 = [transform(M, (1,0,2)) for M in H1]
H3 = [transform(M, (2,0,1)) for M in H1]
H = [H1, H2, H3]

# Trois résidus
M23 = a.W[2]
R1 = (M23 - projection(H1, M23)).applyfunc(sp.expand)
R2 = transform(R1, (1,0,2))
R3 = transform(R1, (2,0,1))
R = [R1, R2, R3]

# Vérification du Gram des résidus
d = sp.factor(inner(R1, R1))
GR = sp.Matrix(3, 3, lambda i,j: inner(R[i], R[j]))

print("Gram des résidus égal à d I :", GR == d*sp.eye(3))
print("d =", d)
assert GR == d*sp.eye(3)

# Matrice de l'opérateur total dans la base des résidus
# A = somme_i P_ER P_Hi P_ER
A = sp.zeros(3)

for i in range(3):
    for j in range(3):
        A[i,j] = sp.factor(sum(
            inner(R[i], projection(B, R[j])) / d
            for B in H
        ))

print("\nMATRICE EXACTE DE A :")
sp.pprint(A)

t = sp.symbols("t")
charpoly = sp.factor(A.charpoly(t).as_expr())

print("\nPOLYNOME CARACTERISTIQUE :")
sp.pprint(charpoly)

# Valeurs annoncées par les calculs antérieurs
lm = sp.Rational(3265450061, 5696460160)

lp = sp.Rational(
    33393132333125486651836785361706066207495743997,
    52160168042443694205561902198347478288746758400
)

val_triv = 2*lp
val_std = (3*lm + lp)/2

expected = sp.factor((t-val_triv)*(t-val_std)**2)

print("\nVALEUR TRIVIALE ATTENDUE :", val_triv)
print("VALEUR STANDARD ATTENDUE :", val_std)
print("\nPOLYNOME ATTENDU :")
sp.pprint(expected)

print("\nIDENTITE EXACTE :", sp.factor(charpoly-expected) == 0)
assert sp.factor(charpoly-expected) == 0

print("\nSTATUT : IDENTITE SPECTRALE EXACTE VERIFIEE")
