import sympy as sp

k = -sp.sqrt(2)/2

def crochet(x, y):
    return k * sp.Matrix([
        x[1]*y[2] - x[2]*y[1],
        x[2]*y[0] - x[0]*y[2],
        x[0]*y[1] - x[1]*y[0]
    ])

E = sp.eye(3)

def ad(x):
    return sp.Matrix.hstack(
        crochet(x, E[:,0]),
        crochet(x, E[:,1]),
        crochet(x, E[:,2])
    )

B = sp.Matrix(3, 3, lambda i,j:
    sp.simplify(sp.trace(ad(E[:,i])*ad(E[:,j])))
)

print("=== MATRICE DE LA FORME DE KILLING ===")
sp.pprint(B)

print("\n=== COMPARAISON A LA METRIQUE EUCLIDIENNE ===")
print("B + I :", B + sp.eye(3) == sp.zeros(3))
print("B = -I :", B == -sp.eye(3))

print("\n=== VALEURS PROPRES ===")
print(B.eigenvals())

print("\n=== DETERMINANT ===")
print(sp.factor(B.det()))

assert B == -sp.eye(3)

print("\nSTATUT : FORME DE KILLING CALCULEE EXACTEMENT")
