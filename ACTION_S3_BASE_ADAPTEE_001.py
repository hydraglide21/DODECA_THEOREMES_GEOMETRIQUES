import sympy as sp
import contextlib, io

with contextlib.redirect_stdout(io.StringIO()):
    import ETUDE_ALGEBRE_PROJECTIONS_S3_001 as e

A1, A2, A3 = e.A_list

C1 = A1*A2-A2*A1
C2 = A2*A3-A3*A2
C3 = A3*A1-A1*A3

def prod(X,Y):
    return sp.simplify(sp.trace(X.T*Y))

a = prod(C1,C1)
b = prod(C1,C2)

U0 = (C1+C2+C3)/sp.sqrt(3*(a+2*b))
U1 = (C1-C2)/sp.sqrt(2*(a-b))
U2 = (C1+C2-2*C3)/sp.sqrt(6*(a-b))
U = [U0,U1,U2]

S = sp.Matrix([[0,1,0],[1,0,0],[0,0,1]])
T = sp.Matrix([[1,0,0],[0,0,1],[0,1,0]])

def action(P,X):
    return P*X*P.T

def matrice_action(P):
    return sp.Matrix(3,3,lambda i,j:
        sp.simplify(prod(U[i],action(P,U[j]))))

MS = matrice_action(S)
MT = matrice_action(T)
R = sp.simplify(MS*MT)

print("=== ACTION DE (12) ===")
sp.pprint(MS)
print("\n=== ACTION DE (23) ===")
sp.pprint(MT)
print("\n=== PRODUIT DES ACTIONS ===")
sp.pprint(R)

print("\n=== CONTROLES EXACTS ===")
print("S orthogonale :", MS.T*MS == sp.eye(3))
print("T orthogonale :", MT.T*MT == sp.eye(3))
print("S² = I :", MS**2 == sp.eye(3))
print("T² = I :", MT**2 == sp.eye(3))
print("(ST)³ = I :", R**3 == sp.eye(3))

print("\n=== DECOMPOSITION ===")
print("U0 change de signe sous (12) :",
      sp.simplify(MS[:,0]) == sp.Matrix([-1,0,0]))
print("U0 change de signe sous (23) :",
      sp.simplify(MT[:,0]) == sp.Matrix([-1,0,0]))
print("Plan (U1,U2) invariant sous (12) :",
      MS[0,1:] == sp.zeros(1,2))
print("Plan (U1,U2) invariant sous (23) :",
      MT[0,1:] == sp.zeros(1,2))

print("\nDéterminants :",
      sp.factor(MS.det()), sp.factor(MT.det()))
print("Trace de ST :", sp.factor(sp.trace(R)))

assert MS.T*MS == sp.eye(3)
assert MT.T*MT == sp.eye(3)
assert MS**2 == sp.eye(3)
assert MT**2 == sp.eye(3)
assert R**3 == sp.eye(3)
assert MS[:,0] == sp.Matrix([-1,0,0])
assert MT[:,0] == sp.Matrix([-1,0,0])
assert MS[0,1:] == sp.zeros(1,2)
assert MT[0,1:] == sp.zeros(1,2)

print("\nSTATUT : DECOMPOSITION S3 VERIFIEE EXACTEMENT")
