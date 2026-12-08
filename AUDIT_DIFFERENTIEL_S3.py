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
Psi = sp.Matrix([[0,-1],[1,0]])

t = sp.symbols("t", real=True)

U = Up*sp.cos(t/2) + Um*Psi*sp.sin(t/2)
Ud = U.diff(t)
Udd = Ud.diff(t)

P = sp.simplify(U*U.T)
Pd = sp.diff(P,t)
Pdd = sp.diff(Pd,t)
Pddd = sp.diff(Pdd,t)

Q = sp.simplify(P-Pstd/2)
Qd = sp.diff(Q,t)
Qdd = sp.diff(Qd,t)

def iszero(A):
    return all(
        sp.trigsimp(sp.expand_trig(x)) == 0
        for x in A
    )

def norm2(A):
    return sp.trigsimp(sp.trace(A.T*A))

inner = sp.trigsimp(sp.trace(Pd.T*Pdd))
v2 = norm2(Pd)
a2 = norm2(Pdd)

curvature_squared = sp.trigsimp(
    (v2*a2-inner**2)/v2**3
)

checks = {
    "U orthonormale": iszero(U.T*U-I2),
    "U.T Uprime = 0": iszero(U.T*Ud),
    "U seconde derivee = -U/4": iszero(Udd+U/4),
    "P symetrique": iszero(P.T-P),
    "P idempotent": iszero(P*P-P),
    "Trace(P)=2": sp.simplify(sp.trace(P)-2)==0,
    "P dans E_std": iszero(P*Pstd-P),
    "Q seconde derivee = -Q": iszero(Qdd+Q),
    "P seconde + P = Pstd/2":
        iszero(Pdd+P-Pstd/2),
    "P troisieme + P premiere = 0":
        iszero(Pddd+Pd),
    "Produit vitesse acceleration nul": inner==0,
    "Vitesse au carre = 1": sp.simplify(v2-1)==0,
    "Acceleration au carre = 1": sp.simplify(a2-1)==0,
    "Rayon au carre = 1": sp.simplify(norm2(Q)-1)==0,
    "Courbure au carre = 1":
        sp.simplify(curvature_squared-1)==0
}

print("=== AUDIT DIFFERENTIEL S3 ===")
for name, ok in checks.items():
    print(name, ":", ok)

print("\n||U'||² =", sp.simplify(norm2(Ud)))
print("||P'||² =", sp.simplify(v2))
print("||P''||² =", sp.simplify(a2))
print("<P',P''> =", inner)
print("||Q||² =", sp.simplify(norm2(Q)))
print("Courbure² =", curvature_squared)

print("\nSTATUT :",
      "TOUS LES CONTROLES PASSENT"
      if all(checks.values())
      else "CONTROLES A EXAMINER")
