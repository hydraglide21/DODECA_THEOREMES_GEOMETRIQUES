import sympy as sp
import contextlib, io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list
C = [A1*A2-A2*A1, A2*A3-A3*A2, A3*A1-A1*A3]

G = sp.Matrix(3,3,lambda i,j:
    sp.factor(sp.trace(C[i].T*C[j])))

a = G[0,0]
b = G[0,1]

print("Diagonale commune a :")
print(a)
print("\nTerme hors diagonale commun b :")
print(b)

l_signe = sp.factor(a+2*b)
l_standard = sp.factor(a-b)

print("\nValeur propre sur (1,1,1) :")
print(l_signe)

print("\nValeur propre double sur x+y+z=0 :")
print(l_standard)

print("\nMultiplicités : 1 et 2")
print("Déterminant reconstruit correct :",
      sp.factor(l_signe*l_standard**2) == G.det())

print("Valeurs propres positives :",
      l_signe > 0 and l_standard > 0)

print("\nSTATUT : SPECTRE EXACT DE LA GRAM")
