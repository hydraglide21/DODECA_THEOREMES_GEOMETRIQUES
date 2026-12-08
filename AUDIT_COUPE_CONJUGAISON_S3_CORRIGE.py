import runpy
import sympy as sp

source = (
    "../SAUVEGARDE_DIFFERENTIELLE_S3_20261208/"
    "AUDIT_DIFFERENTIEL_S3.py"
)
ns = runpy.run_path(source)

t = ns["t"]
U = ns["U"]
P = ns["P"]

def at(M, value):
    return sp.simplify(M.subs(t, value))

def zero(M):
    return all(sp.simplify(x) == 0 for x in M)

U0 = at(U, 0)
Uhalf = at(U, sp.pi/2)
Upi = at(U, sp.pi)
U2pi = at(U, 2*sp.pi)

P0 = at(P, 0)
Ppi = at(P, sp.pi)
P2pi = at(P, 2*sp.pi)

checks = {
    "Base horizontale":
        zero(U0.T * at(sp.diff(U,t),0)),
    "Plans orthogonaux a pi":
        zero(U0.T * Upi),
    "Projecteurs orthogonaux a pi":
        zero(P0 * Ppi),
    "Retour projecteur a 2pi":
        zero(P2pi-P0),
    "Base opposee a 2pi":
        zero(U2pi+U0),
    "Angles egaux a pi/2":
        zero(U0.T*Uhalf-sp.eye(2)/sp.sqrt(2))
}

print("=== AUDIT COUPURE ET CONJUGAISON S3 ===")
for name, ok in checks.items():
    print(name, ":", ok)

print("\nU0.T U(pi) :")
sp.pprint(U0.T*Upi)

print("\nU0.T U(pi/2) :")
sp.pprint(U0.T*Uhalf)

print("\nDistance jusqu'a pi :", sp.pi/sp.sqrt(2))
print("Longueur de la periode :", sp.sqrt(2)*sp.pi)

print("\nSTATUT :",
      "TOUS LES CONTROLES PASSENT"
      if all(checks.values())
      else "CONTROLES A EXAMINER")
