import sympy as sp
from functools import reduce
from math import gcd, lcm
import AUDIT_W_HMOINSPLUS_001 as a

V1, V2, V3, V4, V5, V6 = a.B

familles = [
    a.W,
    [V4, V5],
    [V1-V3]
]

tous = [M for famille in familles for M in famille]
variables = sorted(
    set().union(*(M.free_symbols for M in tous)),
    key=str
)

print("\nVariables :", variables)

# Une base commune de monomes pour chacune des 9 positions
monomes = [set() for _ in range(9)]

for M in tous:
    for k, expr in enumerate(list(M)):
        P = sp.Poly(expr, *variables, domain=sp.QQ)
        monomes[k].update(P.monoms())

monomes = [sorted(s) for s in monomes]

def vec(M):
    valeurs = []
    for k, expr in enumerate(list(M)):
        P = sp.Poly(expr, *variables, domain=sp.QQ)
        for monome in monomes[k]:
            valeurs.append(P.coeff_monomial(monome))
    return sp.Matrix(valeurs)

def primitive(v):
    v = [sp.Rational(q) for q in v]
    den = lcm(*[int(q.q) for q in v])
    z = [int(q*den) for q in v]
    g = reduce(gcd, [abs(q) for q in z if q])
    z = [q//g for q in z]
    if next(q for q in z if q) < 0:
        z = [-q for q in z]
    return z

def analyse(nom, H):
    colonnes = [vec(M) for M in a.W + H]
    C = sp.Matrix.hstack(*colonnes)
    rang = C.rank()
    dim_inter = len(a.W) + len(H) - rang

    print("\n===", nom, "===")
    print("Rang W :", sp.Matrix.hstack(
        *[vec(M) for M in a.W]).rank())
    print("Rang H :", sp.Matrix.hstack(
        *[vec(M) for M in H]).rank())
    print("Rang somme :", rang)
    print("Dimension intersection sur Q :", dim_inter)

    N = C.nullspace()
    print("Dimension noyau :", len(N))

    bases = []
    for n in N:
        z = primitive(list(n))
        XW = sum((z[i]*a.W[i] for i in range(3)), sp.zeros(3))
        XH = -sum((z[i+3]*H[i] for i in range(len(H))), sp.zeros(3))
        assert XW == XH
        assert XW != sp.zeros(3)
        bases.append((z, XW))

    for j, (z, X) in enumerate(bases, 1):
        print("\nRelation rationnelle primitive", j, ":", z)
        print("Coefficients W :", z[:3])
        print("Coefficients H :", z[3:])
        print("Egalite exacte :", True)

analyse("W INTER H_++", [V4, V5])
analyse("W INTER H_--", [V1-V3])

print("\nAUDIT RATIONNEL TERMINE")
