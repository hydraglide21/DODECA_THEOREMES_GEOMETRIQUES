import sympy as sp

q = sp.sqrt(3)

v12 = sp.Matrix([0, -sp.Rational(1,2), q/2])
v23 = sp.Matrix([0,  sp.Rational(1,2), q/2])
v13 = sp.Matrix([0, 1, 0])

V = [v12, v23, v13]

G = sp.Matrix(3, 3, lambda i,j:
    sp.simplify((V[i].T*V[j])[0])
)

print("=== MATRICE DE GRAM ===")
sp.pprint(G)

print("\n=== CONTROLES ===")
print("Diagonale unitaire :", all(G[i,i] == 1 for i in range(3)))
print("Déterminant :", sp.factor(G.det()))
print("Rang :", G.rank())
print("Valeurs propres :", G.eigenvals())

print("\n=== RELATION ENTRE LES AXES ===")
relation = sp.simplify(v12-v23+v13)
sp.pprint(relation)

print("\nSTATUT : GRAM CALCULE EXACTEMENT")

assert G.det() == 0
assert G.rank() == 2
assert relation == sp.zeros(3,1)
