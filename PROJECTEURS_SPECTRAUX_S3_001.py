import sympy as sp
import OPERATEUR_TOTAL_PROJECTIONS_S3_001 as op

print("=== PROJECTEURS SPECTRAUX EXACTS ===")

# Reconstruction des données exactes
t = sp.symbols("t")

lm = sp.Rational(3265450061, 5696460160)
lp = sp.Rational(
    33393132333125486651836785361706066207495743997,
    52160168042443694205561902198347478288746758400
)

lt = 2*lp
ls = (3*lm + lp)/2

# Matrice de l'opérateur calculée dans le script précédent
A = op.A
I = sp.eye(3)

Pt = ((A-ls*I)/(lt-ls)).applyfunc(sp.factor)
Ps = (I-Pt).applyfunc(sp.factor)

print("\nPROJECTEUR TRIVIAL :")
sp.pprint(Pt)

print("\nPROJECTEUR STANDARD :")
sp.pprint(Ps)

print("\nVERIFICATIONS EXACTES")
print("Pt² = Pt :", Pt*Pt == Pt)
print("Ps² = Ps :", Ps*Ps == Ps)
print("Pt Ps = 0 :", Pt*Ps == sp.zeros(3))
print("Pt + Ps = I :", Pt+Ps == I)
print("Rang Pt :", Pt.rank())
print("Rang Ps :", Ps.rank())
print("Trace Pt :", sp.trace(Pt))
print("Trace Ps :", sp.trace(Ps))

assert Pt*Pt == Pt
assert Ps*Ps == Ps
assert Pt*Ps == sp.zeros(3)
assert Pt+Ps == I
assert Pt.rank() == 1
assert Ps.rank() == 2

print("\nSTATUT : DEUX PROJECTEURS SPECTRAUX CERTIFIES")
