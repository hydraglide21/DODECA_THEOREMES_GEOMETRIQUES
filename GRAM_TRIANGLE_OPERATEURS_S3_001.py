import sympy as sp
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list
B = (A1 + A2 + A3) / 3
X = [A1-B, A2-B, A3-B]

G = sp.Matrix(3, 3, lambda i,j:
    sp.factor(sp.trace(X[i]*X[j]))
)

print("=== GRAM DES TROIS OPERATEURS CENTRES ===")
sp.pprint(G)

print("\nSomme des trois opérateurs centrés nulle :",
      X[0]+X[1]+X[2] == sp.zeros(3))

print("\nDiagonale égale :",
      G[0,0] == G[1,1] == G[2,2])

print("Hors-diagonale égale :",
      G[0,1] == G[0,2] == G[1,2])

print("\nRapport hors-diagonale / diagonale :",
      sp.factor(G[0,1]/G[0,0]))

print("\nRang de Gram :", G.rank())
print("Déterminant :", sp.factor(G.det()))

print("\nSTATUT : CALCUL EXACT TERMINE")
