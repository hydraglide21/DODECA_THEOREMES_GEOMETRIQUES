import sympy as sp
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list
B = (A1 + A2 + A3) / 3

print("=== CENTRE DU TRIANGLE ===")
print("B = (A1+A2+A3)/3")
sp.pprint(B)

print("\n=== DISTANCES AU CENTRE ===")
distances = []
for i, X in enumerate([A1, A2, A3], start=1):
    d2 = sp.factor(sp.trace((X-B)**2))
    distances.append(d2)
    print(f"D(B,A{i})² =", d2)

print("\n=== COMPARAISON ===")
print("Trois rayons égaux :",
      distances[0] == distances[1] == distances[2])
assert distances[0] == distances[1] == distances[2]

print("\n=== CENTRE ET SOMME ===")
print("3B = A1+A2+A3 :", 3*B == A1+A2+A3)

print("\nSTATUT : CALCUL EXACT TERMINE")
