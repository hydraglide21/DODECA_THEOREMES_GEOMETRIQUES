import sympy as sp

s = sp.sqrt(3)

S = sp.Matrix([
    [-1, 0, 0],
    [0, -sp.Rational(1,2), -s/2],
    [0, -s/2, sp.Rational(1,2)]
])

T = sp.Matrix([
    [-1, 0, 0],
    [0, -sp.Rational(1,2), s/2],
    [0, s/2, sp.Rational(1,2)]
])

I = sp.eye(3)

def crochet(x, y):
    return -sp.sqrt(2)/2 * sp.Matrix([
        x[1]*y[2] - x[2]*y[1],
        x[2]*y[0] - x[0]*y[2],
        x[0]*y[1] - x[1]*y[0]
    ])

def verifie_crochet(M):
    E = sp.eye(3)
    for i in range(3):
        for j in range(3):
            assert sp.simplify(
                M*crochet(E[:,i], E[:,j])
                - crochet(M*E[:,i], M*E[:,j])
            ) == sp.zeros(3,1)
    return True

R = sp.simplify(S*T)

print("=== AUTOMORPHISMES DE L'ALGEBRE DE LIE ===")
for nom, M in [("(12)", S), ("(23)", T), ("(123)", R)]:
    print("\n", nom)
    print("Orthogonale :", M.T*M == I)
    print("Déterminant :", sp.factor(M.det()))
    print("Préserve le crochet :", verifie_crochet(M))

print("\n=== RELATIONS DE S3 ===")
print("S² = I :", S**2 == I)
print("T² = I :", T**2 == I)
print("(ST)³ = I :", R**3 == I)

print("\n=== CONCLUSION ===")
assert S.det() == 1
assert T.det() == 1
assert R.det() == 1
assert verifie_crochet(S)
assert verifie_crochet(T)
assert verifie_crochet(R)
assert S**2 == I and T**2 == I and R**3 == I

print("STATUT : AUTOMORPHISMES ORTHOGONAUX DE LIE VERIFIES")
