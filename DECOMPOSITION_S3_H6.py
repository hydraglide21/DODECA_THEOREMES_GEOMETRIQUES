import sympy as sp
from itertools import permutations

x, y, z = sp.symbols("x y z")
vars_ = (x, y, z)

def F(a, b):
    return (
        sp.Rational(5,2)*(a**4+b**4)
        - sp.Rational(65,72)*(a**2+b**2)
        + sp.Rational(2285,15552)
    )

M12, M13, M23 = [sp.zeros(3) for _ in range(3)]
M12[0,1] = M12[1,0] = F(x,y)
M13[0,2] = M13[2,0] = F(x,z)
M23[1,2] = M23[2,1] = F(y,z)

basis = [M12, M13, M23]

def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i],i] = 1
    sub = {vars_[i]: vars_[p[i]] for i in range(3)}
    return P * M.subs(sub, simultaneous=True) * P.T

def equal(A, B):
    return all(
        sp.expand(A[i,j]-B[i,j]) == 0
        for i in range(3) for j in range(3)
    )

# Direction symétrique
S = M12 + M13 + M23

# Deux générateurs du sous-espace de somme nulle
U = M12 - M13
V = M12 + M13 - 2*M23

print("=== DECOMPOSITION S3 ===")
print("S non nul :", not equal(S, sp.zeros(3)))
print("U non nul :", not equal(U, sp.zeros(3)))
print("V non nul :", not equal(V, sp.zeros(3)))

# Vérification de l'invariance de la direction symétrique
sym_ok = True
for p in permutations(range(3)):
    sym_ok = sym_ok and equal(transform(S,p), S)

print("Direction symétrique fixe sous S3 :", sym_ok)

# Vérification de la stabilité du plan span(U,V)
plan_ok = True
for p in permutations(range(3)):
    Ut = transform(U,p)
    Vt = transform(V,p)

    # Matrice des coordonnées dans la base M12,M13,M23
    # Déterminées par les trois coefficients indépendants
    def coords(W):
        return sp.Matrix([
            sp.expand(W[0,1]).coeff(x,4),
            sp.expand(W[0,2]).coeff(x,4),
            sp.expand(W[1,2]).coeff(x,4)
        ])

    # Utiliser les coefficients des trois positions pour identifier
    # les coefficients de U et V.
    def coordinates(W):
        a = sp.expand(W[0,1])
        b = sp.expand(W[0,2])
        c = sp.expand(W[1,2])
        # Les polynômes sont respectivement multiples de F(x,y),
        # F(x,z), F(y,z).
        return sp.Matrix([
            sp.cancel(a.subs({x:1,y:0,z:0}) / F(1,0)),
            sp.cancel(b.subs({x:1,y:0,z:0}) / F(1,0)),
            sp.cancel(c.subs({x:0,y:1,z:0}) / F(0,1))
        ])

    cu, cv = coordinates(Ut), coordinates(Vt)
    plan_ok = plan_ok and (
        sp.simplify(sum(cu)) == 0 and
        sp.simplify(sum(cv)) == 0
    )

print("Plan de somme nulle stable sous S3 :", plan_ok)

# Indépendance exacte de S,U,V
def flatten(M):
    return [sp.expand(M[i,j]) for i in range(3) for j in range(3)]

polys = [flatten(M) for M in [S,U,V]]
monomials = set()
for row in polys:
    for p in row:
        monomials.update(sp.Poly(p,x,y,z).monoms())

rows = []
for i in range(3):
    for j in range(3):
        for mon in sorted(monomials):
            rows.append([
                sp.Poly(polys[k][3*i+j],x,y,z).coeff_monomial(mon)
                for k in range(3)
            ])

A = sp.Matrix(rows)
print("Rang exact de (S,U,V) :", A.rank())
print("Noyau :", A.nullspace())

assert sym_ok and plan_ok and A.rank() == 3
print("DECOMPOSITION VERIFIEE.")
