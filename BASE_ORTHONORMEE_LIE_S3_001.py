import sympy as sp
import contextlib, io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list
C = [
    A1*A2-A2*A1,
    A2*A3-A3*A2,
    A3*A1-A1*A3
]

def produit(X,Y):
    return sp.trace(X.T*Y)

# Gram-Schmidt exact
E = []
for X in C:
    Y = X
    for Z in E:
        Y = sp.simplify(Y - produit(Y,Z)*Z)
    n2 = sp.factor(produit(Y,Y))
    assert n2 > 0
    E.append(Y / sp.sqrt(n2))

print("=== BASE ORTHONORMEE ===")
for i,X in enumerate(E,1):
    print(f"Norme E{i}² :", sp.simplify(produit(X,X)))

for i in range(3):
    for j in range(i):
        print(f"<E{i+1},E{j+1}> :", sp.simplify(produit(E[i],E[j])))

print("\n=== CROCHETS ===")
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
    K = E[i]*E[j]-E[j]*E[i]
    coeff = sp.simplify(produit(K,E[k]))
    residu = sp.simplify(K-coeff*E[k])
    print(f"[E{i+1},E{j+1}] =")
    print("coefficient sur E{} :".format(k+1), coeff)
    print("résidu nul :", residu == sp.zeros(3))
    assert residu == sp.zeros(3)

print("\nSTATUT : BASE ET CROCHETS EXACTS")
