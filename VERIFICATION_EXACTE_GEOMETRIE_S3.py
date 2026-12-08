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
K = sp.simplify(Pplus-Pminus)
J6 = sp.simplify(Um*Psi*Up.T+Up*Psi.T*Um.T)
L = sp.simplify(K*J6)

checks = {
    "K²=Pstd": K**2 == Pstd,
    "J6²=Pstd": J6**2 == Pstd,
    "L²=-Pstd": L**2 == -Pstd,
    "KJ6=L": K*J6 == L,
    "J6K=-L": J6*K == -L,
    "KL=J6": K*L == J6,
    "LK=-J6": L*K == -J6,
    "J6L=-K": J6*L == -K,
    "LJ6=K": L*J6 == K,
    "K symetrique": K.T == K,
    "J6 symetrique": J6.T == J6,
    "L antisymetrique": L.T == -L,
    "K commute S3": all(K*g == g*K for g in rho),
    "J6 commute S3": all(J6*g == g*J6 for g in rho),
    "L commute S3": all(L*g == g*L for g in rho)
}

print("=== AUDIT DES IDENTITES ===")
for nom, ok in checks.items():
    print(nom, ":", ok)

t,p = sp.symbols("t p", real=True)
M_t = sp.cos(t)*K + sp.sin(t)*J6
M_p = sp.cos(p)*K + sp.sin(p)*J6

Pt = sp.simplify((Pstd+M_t)/2)
Pp = sp.simplify((Pstd+M_p)/2)

Ut = sp.simplify(Up*sp.cos(t/2)+Um*Psi*sp.sin(t/2))
Uphi = sp.simplify(Up*sp.cos(p/2)+Um*Psi*sp.sin(p/2))

B = sp.simplify(Ut.T*Uphi)

checks2 = {
    "Pt Ut=Ut": sp.simplify(Pt*Ut-Ut)==sp.zeros(6,2),
    "Pp Uphi=Uphi": sp.simplify(Pp*Uphi-Uphi)==sp.zeros(6,2),
    "Ut orthonormale": sp.simplify(Ut.T*Ut-I2)==sp.zeros(2),
    "Uphi orthonormale": sp.simplify(Uphi.T*Uphi-I2)==sp.zeros(2),
    "B formule": all(sp.trigsimp(x)==0 for x in
        B-sp.cos((p-t)/2)*I2)
}

print("\n=== AUDIT DE LA FAMILLE DE PLANS ===")
for nom, ok in checks2.items():
    print(nom, ":", ok)

print("\nB =")
sp.pprint(B)

print("\nB.T B =")
sp.pprint(sp.simplify(B.T*B))

print("\nSTATUT :", "TOUS LES CONTROLES PASSENT"
      if all(checks.values()) and all(checks2.values())
      else "AU MOINS UN CONTROLE A EXAMINER")
