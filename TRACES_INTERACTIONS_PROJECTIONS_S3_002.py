import sympy as sp
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list
traces = []

print("=== TRACES DES INTERACTIONS ===")
for i, j, X, Y in [
    (1, 2, A1, A2),
    (1, 3, A1, A3),
    (2, 3, A2, A3)
]:
    v = sp.factor(sp.trace(X * Y))
    traces.append(v)
    print(f"tr(A{i} A{j}) = {v}")

print("\nTrois traces égales :", traces[0] == traces[1] == traces[2])

A = A1 + A2 + A3
lhs = sp.factor(sp.trace(A**2))
rhs = sp.factor(
    sum(sp.trace(X**2) for X in [A1, A2, A3])
    + 2 * sum(traces)
)

print("Identité tr(A²) vérifiée :", lhs == rhs)
assert lhs == rhs

print("\nSTATUT : CALCUL EXACT TERMINE")
