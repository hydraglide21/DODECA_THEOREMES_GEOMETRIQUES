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

def prod(X,Y):
    return sp.trace(X.T*Y)

# Base orthonormée exacte
E = []
for X in C:
    Y = X
    for Z in E:
        Y = sp.simplify(Y-prod(Y,Z)*Z)
    E.append(sp.simplify(Y/sp.sqrt(prod(Y,Y))))

S = sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
T = sp.Matrix([[1,0,0],[0,0,1],[0,1,0]])

def action(P,X):
    return P*X*P.T

def matrice_action(P):
    return sp.Matrix(3,3,lambda i,j:
        sp.simplify(prod(E[i],action(P,E[j]))))

MS = matrice_action(S)
MT = matrice_action(T)
R = sp.simplify(MS*MT)

print("=== MATRICE (12) ===")
sp.pprint(MS)
print("\n=== MATRICE (23) ===")
sp.pprint(MT)
print("\n=== PRODUIT (12)(23) ===")
sp.pprint(R)

print("\nOrthogonalité S :", MS.T*MS == sp.eye(3))
print("Orthogonalité T :", MT.T*MT == sp.eye(3))
print("S²=I :", MS**2 == sp.eye(3))
print("T²=I :", MT**2 == sp.eye(3))
print("(ST)³=I :", R**3 == sp.eye(3))
print("det(S), det(T), det(ST) :",
      sp.factor(MS.det()), sp.factor(MT.det()), sp.factor(R.det()))

print("\nTrace rotation :", sp.factor(sp.trace(R)))
print("Valeurs propres rotation :", R.eigenvals())

print("\nSTATUT : ACTION ORTHONORMEE EXACTE")
