import sympy as sp
import AUDIT_W_HMOINSPLUS_001 as a

x, y, z = sp.symbols("x y z")
B = a.B
M = a.W[2]  # M23

def integrale_monomiale(exposants):
    q = sp.Rational(1)
    for n in exposants:
        if n % 2:
            return sp.Rational(0)
        q /= (n + 1) * 2**n
    return q

def integrale(expr):
    P = sp.Poly(sp.expand(expr), x, y, z, domain=sp.QQ)
    total = sp.Rational(0)
    for exposants, coeff in P.terms():
        total += coeff * integrale_monomiale(exposants)
    return sp.factor(total)

def produit(A, C):
    return sp.factor(sum(
        integrale(A[i, j] * C[i, j])
        for i in range(3) for j in range(3)
    ))

# Gram exact de H6
G = sp.Matrix(6, 6, lambda i, j: produit(B[i], B[j]))

# Second membre : <Vi, M23>
b = sp.Matrix([produit(B[i], M) for i in range(6)])

# Résolution exacte G*c = b
assert G.det() != 0
c = G.LUsolve(b)

# Projection et résidu
P = sum((c[i] * B[i] for i in range(6)), sp.zeros(3))
R = M - P

orthogonalites = [produit(B[i], R) for i in range(6)]
norme_P = produit(P, P)
norme_R = produit(R, R)
norme_M = produit(M, M)

assert all(q == 0 for q in orthogonalites)
assert sp.simplify(M - P - R) == sp.zeros(3)
assert norme_R > 0
assert sp.factor(norme_M - norme_P - norme_R) == 0

print("\n=== PROJECTION ORTHOGONALE EXACTE ===")
print("Déterminant Gram H6 :", G.det())
print("\nCoordonnées de la projection (V1,...,V6) :")
for i, q in enumerate(c, 1):
    print(f"c{i} =", q)

print("\nNorme² de M23 :", norme_M)
print("Norme² de la projection :", norme_P)
print("Norme² du résidu :", norme_R)
print("\nOrthogonalités avec V1,...,V6 :", orthogonalites)
print("M23 = projection + résidu : VERIFIE")
print("Résidu non nul : VERIFIE")
print("\nSTATUT : PROJECTION EXACTE CERTIFIEE")
