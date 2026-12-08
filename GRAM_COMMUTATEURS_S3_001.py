import sympy as sp
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list

C = [
    A1*A2 - A2*A1,
    A2*A3 - A3*A2,
    A3*A1 - A1*A3
]

print("=== COMMUTATEURS ===")
for i, X in enumerate(C, 1):
    print(f"C{i} antisymetrique :", X.T == -X)
    print(f"C{i} non nul :", X != sp.zeros(3))
    print(f"Rang C{i} :", X.rank())

G = sp.Matrix(3, 3, lambda i,j:
    sp.factor(sp.trace(C[i].T*C[j])))

print("\n=== MATRICE DE GRAM ===")
sp.pprint(G)

print("\nRang de Gram :", G.rank())
print("Determinant :", sp.factor(G.det()))

t = sp.symbols("t")
print("\nPolynome caracteristique :")
sp.pprint(sp.factor(G.charpoly(t).as_expr()))

print("\n=== ACTION DE S3 ===")
S = sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
T = sp.Matrix([[1,0,0],[0,0,1],[0,1,0]])

MS = sp.Matrix([
    [-1, 0, 0],
    [ 0, 0,-1],
    [ 0,-1, 0]
])

MT = sp.Matrix([
    [ 0, 0,-1],
    [ 0,-1, 0],
    [-1, 0, 0]
])

def conjugate(P, X):
    return P*X*P.T

print("(12) action exacte :",
      conjugate(S,C[0]) == -C[0]
      and conjugate(S,C[1]) == -C[2]
      and conjugate(S,C[2]) == -C[1])

print("(23) action exacte :",
      conjugate(T,C[0]) == -C[2]
      and conjugate(T,C[1]) == -C[1]
      and conjugate(T,C[2]) == -C[0])

print("S² = I :", MS**2 == sp.eye(3))
print("T² = I :", MT**2 == sp.eye(3))
print("(ST)³ = I :", (MS*MT)**3 == sp.eye(3))
print("Metrique preservee par S :",
      MS.T*G*MS == G)
print("Metrique preservee par T :",
      MT.T*G*MT == G)

assert MS.T*G*MS == G
assert MT.T*G*MT == G

print("\nSTATUT : ETUDE EXACTE TERMINEE")
