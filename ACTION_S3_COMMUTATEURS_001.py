import sympy as sp
import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list
C1 = A1*A2 - A2*A1
C2 = A2*A3 - A3*A2
C3 = A3*A1 - A1*A3

S = sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
T = sp.Matrix([[1,0,0],[0,0,1],[0,1,0]])

def conj(P, X):
    return P*X*P.T

print("(12) :", conj(S,C1)==-C1,
      conj(S,C2)==-C3, conj(S,C3)==-C2)
print("(23) :", conj(T,C1)==-C3,
      conj(T,C2)==-C2, conj(T,C3)==-C1)
