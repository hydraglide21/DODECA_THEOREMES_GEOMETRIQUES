import sympy as sp
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list

distances = []

print("=== DISTANCES DE HILBERT-SCHMIDT ===")

for i, j, X, Y in [
    (1, 2, A1, A2),
    (1, 3, A1, A3),
    (2, 3, A2, A3)
]:
    d = sp.factor(sp.trace((X - Y)**2))
    distances.append(d)
    print(f"D({i},{j})² =", d)

print("\n=== COMPARAISON ===")
print("Trois distances égales :",
      distances[0] == distances[1] == distances[2])

assert distances[0] == distances[1] == distances[2]

print("\nSTATUT : CALCUL EXACT TERMINE")
