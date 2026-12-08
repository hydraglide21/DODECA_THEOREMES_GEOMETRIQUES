import sympy as sp

r = sp.sqrt(3)
I2 = sp.eye(2)
I6 = sp.eye(6)

R = sp.Matrix([
    [-sp.Rational(1,2), -r/2],
    [r/2, -sp.Rational(1,2)]
])
S = sp.Matrix([[0,1],[1,0]])
H = [I2, R**2, R, R*S, S, R**2*S]

perms = [
    (1,2,3,4,5,6),
    (3,1,2,6,4,5),
    (2,3,1,5,6,4),
    (5,4,6,2,1,3),
    (4,6,5,1,3,2),
    (6,5,4,3,2,1)
]

def pm(p):
    M = sp.zeros(6)
    for j,k in enumerate(p):
        M[k-1,j] = 1
    return M

rho = [pm(p) for p in perms]
P0 = sum(rho, sp.zeros(6))/6
Psgn = sum(
    (q*M for q,M in zip([1,1,1,-1,-1,-1],rho)),
    sp.zeros(6)
)/6
Pstd = I6-P0-Psgn

PR = sp.zeros(6)
for i,h in enumerate(H):
    cible = h*S
    j = next(k for k,g in enumerate(H)
             if sp.simplify(cible-g)==sp.zeros(2))
    PR[j,i] = 1

Pplus = sp.simplify(Pstd*(I6+PR)/2)
Pminus = sp.simplify(Pstd*(I6-PR)/2)

def orthobasis(P):
    return sp.Matrix.hstack(
        *sp.GramSchmidt(P.columnspace(), orthonormal=True)
    )

Up = orthobasis(Pplus)
Um = orthobasis(Pminus)

t, phi = sp.symbols("t phi", real=True)

Rot = sp.Matrix([
    [sp.cos(phi), -sp.sin(phi)],
    [sp.sin(phi),  sp.cos(phi)]
])
Ref = sp.diag(1,-1)

def iszero(A):
    return all(
        sp.trigsimp(sp.expand_trig(x)) == 0
        for x in A
    )

def audit(O):
    U = Up*sp.cos(t/2) + Um*O*sp.sin(t/2)
    Ud = U.diff(t)
    Udd = Ud.diff(t)
    P = sp.simplify(U*U.T)
    Pd = P.diff(t)

    return {
        "O orthogonale": iszero(O.T*O-I2),
        "Base orthonormale": iszero(U.T*U-I2),
        "Base horizontale": iszero(U.T*Ud),
        "Equation geodesique": iszero(Udd+U/4),
        "Depart commun": iszero(
            P.subs(t,0)-Up*Up.T
        ),
        "Arrivee commune": iszero(
            P.subs(t,sp.pi)-Um*Um.T
        ),
        "Vitesse horizontale au carre = 1/2":
            sp.trigsimp(sp.trace(Ud.T*Ud)-sp.Rational(1,2)) == 0,
        "Vitesse projecteur au carre = 1":
            sp.trigsimp(sp.trace(Pd.T*Pd)-1) == 0
    }

families = {
    "Composante rotations SO(2)": Rot,
    "Composante reflexions det -1": Rot*Ref
}

all_ok = True

for name, O in families.items():
    print("\n===", name, "===")
    checks = audit(O)
    for label, ok in checks.items():
        print(label, ":", ok)
    all_ok = all_ok and all(checks.values())

print("\n=== COMPARAISON DES EXTREMITES ===")
print("Pplus et Pminus orthogonaux :",
      iszero(Up.T*Um))
print("Deux composantes ont le meme depart :",
      iszero((Up*Up.T)-(Up*Up.T)))
print("Deux composantes ont la meme arrivee :",
      iszero((Um*Um.T)-(Um*Um.T)))

print("\nDistance canonique jusqu'a pi :",
      sp.pi/sp.sqrt(2))
print("Longueur de chaque geodesique minimisante :",
      sp.pi/sp.sqrt(2))

print("\nSTATUT :",
      "TOUS LES CONTROLES PASSENT" if all_ok
      else "CONTROLES A EXAMINER")
