import sympy as sp
import contextlib, io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list

C = [
    A1*A2 - A2*A1,
    A2*A3 - A3*A2,
    A3*A1 - A1*A3
]

def crochet(X, Y):
    return X*Y - Y*X

def matrice_vecteur(X):
    return sp.Matrix([
        X[2,1], X[0,2], X[1,0]
    ])

B = sp.Matrix.hstack(*[matrice_vecteur(X) for X in C])

print("Rang de la base des commutateurs :", B.rank())

for nom, X, Y in [
    ("[C1,C2]", C[0], C[1]),
    ("[C2,C3]", C[1], C[2]),
    ("[C3,C1]", C[2], C[0])
]:
    K = crochet(X,Y)
    v = matrice_vecteur(K)
    coord = B.inv()*v
    reconstruit = sum(
        (coord[i]*C[i] for i in range(3)),
        sp.zeros(3)
    )

    print("\n", nom)
    print("Coordonnées exactes :", coord)
    print("Résidu nul :", sp.simplify(K-reconstruit) == sp.zeros(3))
    assert sp.simplify(K-reconstruit) == sp.zeros(3)

print("\nSTATUT : CROCHETS EXACTS CALCULES")
