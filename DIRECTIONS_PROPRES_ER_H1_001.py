import sympy as sp
from pathlib import Path
import AUDIT_W_HMOINSPLUS_001 as a

print("\n=== DIRECTIONS PROPRES E_R / H1 ===")

x, y, z = sp.symbols("x y z")
VARS = (x, y, z)

def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i], i] = 1
    sub = {VARS[i]: VARS[p[i]] for i in range(3)}
    return (P*M.subs(sub, simultaneous=True)*P.T).applyfunc(sp.expand)

def integral_monomial(e):
    q = sp.Rational(1)
    for n in e:
        if n % 2:
            return sp.Rational(0)
        q /= (n+1)*2**n
    return q

def integral(expr):
    poly = sp.Poly(sp.expand(expr), x,y,z, domain=sp.QQ)
    return sp.factor(sum(
        c*integral_monomial(e) for e,c in poly.terms()
    ))

def inner(A,B):
    return sp.factor(sum(
        integral(A[i,j]*B[i,j])
        for i in range(3) for j in range(3)
    ))

BASIS = a.B
M12,M13,M23 = a.W

g = lambda M: transform(M,(1,0,2))
h = lambda M: transform(M,(2,0,1))

G1 = sp.Matrix(6,6,lambda i,j: inner(BASIS[i],BASIS[j]))
b = sp.Matrix([inner(v,M23) for v in BASIS])
coeffs = G1.LUsolve(b)

p = sum(
    (coeffs[i]*BASIS[i] for i in range(6)),
    sp.zeros(3)
).applyfunc(sp.expand)

R1 = (M23-p).applyfunc(sp.expand)
R2 = g(R1)
R3 = h(R1)
RES = [R1,R2,R3]

d = sp.Rational(3265450061,541776936960)

C = sp.Matrix(3,6,lambda i,j: inner(RES[i],BASIS[j]))
K = (C*G1.inv()*C.T/d).applyfunc(sp.factor)

assert K == K.T

print("\nMatrice K :")
sp.pprint(K)

print("\nCalcul des valeurs propres et espaces propres...")

eigen_data = K.eigenvects()
lines = [
    "DIRECTIONS PROPRES E_R / H1",
    "",
    "Matrice K :",
    str(K),
    "",
]

for index,(lam,mult,vectors) in enumerate(eigen_data,1):
    print(f"\nVALEUR PROPRE {index}")
    print("lambda =",sp.factor(lam))
    print("multiplicité =",mult)

    lines += [
        f"Valeur propre {index} : {sp.factor(lam)}",
        f"Multiplicite : {mult}"
    ]

    for j,v in enumerate(vectors,1):
        v = sp.Matrix(v)
        first = next((q for q in v if q != 0),None)
        assert first is not None
        v = (v/first).applyfunc(sp.factor)

        assert K*v == lam*v

        print("Direction",j,"dans (R1,R2,R3) :")
        sp.pprint(v)

        lines += [
            f"Direction {j} dans (R1,R2,R3) :",
            str(v),
            "Verification K*v = lambda*v : PASS"
        ]

lines += [
    "",
    "Toutes les relations propres sont verifiees exactement.",
    "STATUT : CALCUL EXACT TERMINE"
]

report = "\n".join(lines)+"\n"
out = Path("DIRECTIONS_PROPRES_ER_H1_001.txt")

with out.open("x",encoding="utf-8") as f:
    f.write(report)

print("\nRapport créé :",out)
print("Aucun ancien fichier modifié.")
