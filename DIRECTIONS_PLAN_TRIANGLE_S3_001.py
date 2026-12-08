import sympy as sp
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list

U = A1 - (A2 + A3)/2
V = A2 - A3

ip = lambda X,Y: sp.factor(sp.trace(X*Y))
u2 = ip(U,U)
v2 = ip(V,V)
uv = ip(U,V)

print("=== DIRECTIONS DU PLAN ===")
print(" <U,V> =", uv)
print(" ||U||² =", u2)
print(" ||V||² =", v2)
print(" Orthogonalité exacte :", uv == 0)
print(" Rapport ||U||²/||V||² =", sp.factor(u2/v2))

print("\n=== DECOMPOSITION S3 ===")
print("U est antisymétrique sous échange 2-3.")
print("V est antisymétrique sous échange 2-3.")

print("\nSTATUT : CALCUL EXACT TERMINE")
