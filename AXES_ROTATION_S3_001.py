import sympy as sp

q = sp.sqrt(3)

S = sp.Matrix([
    [-1, 0, 0],
    [0, -sp.Rational(1,2), -q/2],
    [0, -q/2, sp.Rational(1,2)]
])

T = sp.Matrix([
    [-1, 0, 0],
    [0, -sp.Rational(1,2), q/2],
    [0, q/2, sp.Rational(1,2)]
])

R = sp.simplify(S*T)
I = sp.eye(3)

transformations = [
    ("(12) : rotation 180 degres", S),
    ("(23) : rotation 180 degres", T),
    ("(123) : rotation 120 degres", R),
    ("(132) : rotation -120 degres", R.T)
]

print("=== AXES DE ROTATION ===")

for nom, M in transformations:
    noyau = (M-I).nullspace()

    print("\n", nom)
    print("Dimension de l'axe :", len(noyau))
    print("Vecteur directeur :")
    for v in noyau:
        sp.pprint(v)

    assert len(noyau) == 1

print("\n=== ANGLES ===")
for nom, M in transformations:
    trace = sp.trace(M)
    cos_theta = sp.simplify((trace-1)/2)
    print(nom, " : cos(angle) =", cos_theta)

print("\nSTATUT : AXES CALCULES EXACTEMENT")
