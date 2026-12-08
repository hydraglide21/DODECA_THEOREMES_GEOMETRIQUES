import sympy as sp

k = -sp.sqrt(2)/2

R = sp.Matrix([
    [1, 0, 0],
    [0, -sp.Rational(1,2), -sp.sqrt(3)/2],
    [0, sp.sqrt(3)/2, -sp.Rational(1,2)]
])

def crochet(x, y):
    return k * sp.Matrix([
        x[1]*y[2] - x[2]*y[1],
        x[2]*y[0] - x[0]*y[2],
        x[0]*y[1] - x[1]*y[0]
    ])

e = sp.eye(3)

print("=== COMPATIBILITE DU CROCHET AVEC LE CYCLE ===")

tests = [
    (e[:,0], e[:,1]),
    (e[:,1], e[:,2]),
    (e[:,2], e[:,0])
]

for i, (x,y) in enumerate(tests, 1):
    gauche = sp.simplify(R * crochet(x,y))
    droite = sp.simplify(crochet(R*x, R*y))
    print("Test", i, ":", gauche == droite)

    assert gauche == droite

print("\nDéterminant de R :", R.det())
print("Orthogonalité :", R.T*R == sp.eye(3))
print("\nSTATUT : COMPATIBILITE EXACTE VERIFIEE")
