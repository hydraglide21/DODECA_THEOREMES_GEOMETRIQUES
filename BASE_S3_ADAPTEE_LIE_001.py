import sympy as sp
import contextlib, io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list

C1 = A1*A2 - A2*A1
C2 = A2*A3 - A3*A2
C3 = A3*A1 - A1*A3
C = [C1, C2, C3]

def produit(X, Y):
    return sp.simplify(sp.trace(X.T * Y))

def crochet(X, Y):
    return X*Y - Y*X

a = produit(C1, C1)
b = produit(C1, C2)

assert all(produit(X, X) == a for X in C)
assert produit(C2, C3) == b
assert produit(C3, C1) == b

U0 = (C1+C2+C3) / sp.sqrt(3*(a+2*b))
U1 = (C1-C2) / sp.sqrt(2*(a-b))
U2 = (C1+C2-2*C3) / sp.sqrt(6*(a-b))
U = [U0, U1, U2]

print("=== BASE ADAPTEE S3 ===")
print("a =", a)
print("b =", b)

print("\n=== ORTHONORMALITE ===")
for i in range(3):
    for j in range(3):
        val = produit(U[i], U[j])
        attendu = sp.Integer(i == j)
        print(f"<U{i},U{j}> =", val)
        assert sp.simplify(val-attendu) == 0

print("\n=== CROCHETS DANS LA NOUVELLE BASE ===")
for nom, X, Y in [
    ("[U0,U1]", U0, U1),
    ("[U1,U2]", U1, U2),
    ("[U2,U0]", U2, U0)
]:
    K = crochet(X, Y)
    coord = sp.Matrix([produit(K, Z) for Z in U])
    reconstruit = sum(
        (coord[i]*U[i] for i in range(3)),
        sp.zeros(3)
    )
    residu = sp.simplify(K-reconstruit)

    print("\n", nom)
    sp.pprint(coord)
    print("Résidu nul :", residu == sp.zeros(3))
    assert residu == sp.zeros(3)

print("\nSTATUT : CALCUL EXACT TERMINE")
