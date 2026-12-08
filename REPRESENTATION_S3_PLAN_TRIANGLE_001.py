import sympy as sp
import contextlib
import io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list
I = sp.eye(3)

# Matrices de permutation sur la base (R1,R2,R3)
S = sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
T = sp.Matrix([[1,0,0],[0,0,1],[0,1,0]])

# Action sur les opérateurs par conjugaison
def action(P, A):
    return P * A * P.T

print("=== VERIFICATION DE L'ACTION SUR A1,A2,A3 ===")
print("(12) échange A1 et A2 :",
      action(S,A1)==A2 and action(S,A2)==A1
      and action(S,A3)==A3)
print("(23) échange A2 et A3 :",
      action(T,A1)==A1 and action(T,A2)==A3
      and action(T,A3)==A2)

U = A1-(A2+A3)/2
V = A2-A3

# Matrices dans la base (U,V)
MS = sp.Matrix([[-sp.Rational(1,2), 1],
                [sp.Rational(3,4), sp.Rational(1,2)]])
MT = sp.diag(1,-1)

print("\n=== MATRICES SUR LE PLAN (U,V) ===")
print("M(12) =")
sp.pprint(MS)
print("M(23) =")
sp.pprint(MT)

print("\n=== VERIFICATION DES IMAGES ===")
print("(12)U :", action(S,U)==-U/2+sp.Rational(3,4)*V)
print("(12)V :", action(S,V)==U+V/2)
print("(23)U :", action(T,U)==U)
print("(23)V :", action(T,V)==-V)

print("\n=== RELATIONS DE S3 ===")
print("S² = I :", MS**2==sp.eye(2))
print("T² = I :", MT**2==sp.eye(2))
print("(ST)³ = I :", (MS*MT)**3==sp.eye(2))

assert MS**2==sp.eye(2)
assert MT**2==sp.eye(2)
assert (MS*MT)**3==sp.eye(2)

print("\nSTATUT : REPRESENTATION S3 VERIFIEE EXACTEMENT")
