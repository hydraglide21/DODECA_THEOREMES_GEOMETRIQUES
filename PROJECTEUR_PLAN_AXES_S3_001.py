import sympy as sp

q = sp.sqrt(3)
I = sp.eye(3)

v12 = sp.Matrix([0, -sp.Rational(1,2), q/2])
v23 = sp.Matrix([0,  sp.Rational(1,2), q/2])
v13 = sp.Matrix([0, 1, 0])

V = sp.Matrix.hstack(v12, v23, v13)

# Projecteur orthogonal sur l'image de V
P = sp.simplify(V * (V.T*V).pinv() * V.T)

# Projecteur attendu sur U0 orthogonal
P0 = sp.diag(0, 1, 1)

print("=== PROJECTEUR DU PLAN DES TROIS AXES ===")
sp.pprint(P)

print("\n=== COMPARAISON AVEC U0 ORTHOGONAL ===")
print("P = diag(0,1,1) :", P == P0)

print("\n=== CONTROLES ===")
print("Symétrique :", P.T == P)
print("Idempotent :", P*P == P)
print("Trace :", sp.trace(P))
print("Rang :", P.rank())
print("P*U0 = 0 :", P*sp.Matrix([1,0,0]) == sp.zeros(3,1))

print("\n=== PROJECTEUR COMPLEMENTAIRE ===")
sp.pprint(I-P)

assert P == P0
assert P*P == P
assert P.T == P
assert sp.trace(P) == 2

print("\nSTATUT : PLAN IDENTIFIE EXACTEMENT")
