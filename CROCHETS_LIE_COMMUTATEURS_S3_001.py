import sympy as sp
import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list

C = [
    A1*A2 - A2*A1,
    A2*A3 - A3*A2,
    A3*A1 - A1*A3
]

def crochet(X, Y):
    return X*Y - Y*X

def vec(X):
    return sp.Matrix([X[i,j] for i in range(3) for j in range(3)])

B = sp.Matrix.hstack(*[vec(X) for X in C])

print("Dimension de E_C :", B.rank())

for i, j in [(0,1), (1,2), (2,0)]:
    K = crochet(C[i], C[j])
    solution = sp.linsolve((B, vec(K)))

    print(f"\nCrochet [C{i+1}, C{j+1}]")
    print("Non nul :", K != sp.zeros(3))
    print("Rang :", K.rank())
    print("Appartient à E_C :", sp.Matrix.hstack(B, vec(K)).rank() == B.rank())

    if sp.Matrix.hstack(B, vec(K)).rank() == B.rank():
        print("Coordonnées dans (C1,C2,C3) :", solution)

print("\nSTATUT : CALCUL TERMINE")
