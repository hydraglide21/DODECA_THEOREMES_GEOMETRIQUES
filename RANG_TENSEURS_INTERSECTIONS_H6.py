import sympy as sp

x, y, z = sp.symbols("x y z")

def F(a, b):
    return (
        sp.Rational(5, 2)*(a**4 + b**4)
        - sp.Rational(65, 72)*(a**2 + b**2)
        + sp.Rational(2285, 15552)
    )

M12 = sp.zeros(3)
M12[0,1] = M12[1,0] = F(x,y)

M13 = sp.zeros(3)
M13[0,2] = M13[2,0] = F(x,z)

M23 = sp.zeros(3)
M23[1,2] = M23[2,1] = F(y,z)

matrices = [M12, M13, M23]

# Extraction des coefficients exacts
def coeffs(M):
    d = {}
    for i in range(3):
        for j in range(3):
            p = sp.Poly(M[i,j], x,y,z, domain=sp.QQ)
            for mon, c in p.terms():
                d[(i,j,*mon)] = c
    return d

D = [coeffs(M) for M in matrices]
keys = sorted(set().union(*(set(d) for d in D)))

A = sp.Matrix([
    [d.get(k, 0) for d in D]
    for k in keys
])

print("=== RANG EXACT DES TROIS TENSEURS ===")
print("Nombre de coordonnées polynomiales :", len(keys))
print("Rang sur Q :", A.rank())
print("Nombre de tenseurs :", len(matrices))
print("Noyau :", A.nullspace())

print("\n=== TESTS INDIVIDUELS ===")
for name, M in zip(("M12","M13","M23"), matrices):
    print(name, "non nul :", M != sp.zeros(3))

print("\n=== TEST DES COEFFICIENTS ===")
print("Coefficient constant de F :", sp.Rational(2285,15552))
print("Coefficient de a^4 :", sp.Rational(5,2))
print("Coefficient de a^2 :", -sp.Rational(65,72))

assert A.rank() == 3
assert A.nullspace() == []

print("\nCONCLUSION : INDEPENDANCE LINEAIRE EXACTE CONFIRMEE.")
