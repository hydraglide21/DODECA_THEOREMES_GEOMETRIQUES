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

def crochet(X,Y):
    return X*Y-Y*X

def vec(X):
    return sp.Matrix([X[2,1], X[0,2], X[1,0]])

B = sp.Matrix.hstack(*[vec(X) for X in C])
assert B.rank() == 3

def coord(X):
    return B.inv()*vec(X)

# Matrice de ad_Ci : colonnes = coordonnées de [Ci,Cj]
ad = []
for X in C:
    ad.append(sp.Matrix.hstack(*[
        coord(crochet(X,Y)) for Y in C
    ]))

K = sp.Matrix(3,3,lambda i,j:
    sp.factor(sp.trace(ad[i]*ad[j]))
)

print("=== MATRICE DE KILLING ===")
sp.pprint(K)

print("\nSymétrique :", K == K.T)
print("Déterminant :", sp.factor(K.det()))
print("Rang :", K.rank())

print("\nMineurs principaux :")
for k in range(1,4):
    print(k, sp.factor(K[:k,:k].det()))

print("\nValeurs propres exactes :")
print(K.eigenvals())

print("\nSTATUT : FORME DE KILLING CALCULEE EXACTEMENT")
