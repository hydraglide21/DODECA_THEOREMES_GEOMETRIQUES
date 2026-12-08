import sympy as sp
from pathlib import Path
import runpy

ns = runpy.run_path("AUDIT_FAMILLE_GEODESIQUES_S3.py")

Up = ns["Up"]
Um = ns["Um"]
I2 = sp.eye(2)

phi = sp.symbols("phi", real=True)

Rot = sp.Matrix([
    [sp.cos(phi), -sp.sin(phi)],
    [sp.sin(phi),  sp.cos(phi)]
])
Ref = sp.diag(1,-1)

Oplus = Rot
Ominus = Rot*Ref

def zero(M):
    return all(sp.trigsimp(x) == 0 for x in M)

def audit(O):
    return {
        "Orthogonalite": zero(O.T*O-I2),
        "Determinant attendu": sp.trigsimp(O.det())
    }

print("\n=== DEUX COMPOSANTES DE O(2) ===")
print("SO(2) :", audit(Oplus))
print("Composante det -1 :", audit(Ominus))

print("\n=== MEME PLAN D'ARRIVEE ===")
print("Arrivee identique :",
      zero(Um*Oplus*(Um*Oplus).T -
           Um*Ominus*(Um*Ominus).T))

print("\n=== DIRECTIONS INITIALES ===")
def tangent(O):
    return (Um*O*Up.T + Up*O.T*Um.T)/2

Tplus = tangent(Oplus)
Tminus = tangent(Ominus)

print("Extraction de O depuis la tangente (+) :",
      zero(2*Um.T*Tplus*Up-Oplus))
print("Extraction de O depuis la tangente (-) :",
      zero(2*Um.T*Tminus*Up-Ominus))

print("\n=== SEPARATION DES COMPOSANTES ===")
print("Det(Oplus) =", sp.trigsimp(Oplus.det()))
print("Det(Ominus) =", sp.trigsimp(Ominus.det()))
print("Determinants de signes opposes :",
      sp.trigsimp(Oplus.det()*Ominus.det()) == -1)

print("\nUne deformation continue dans O(2) ne peut")
print("pas passer de determinant +1 a determinant -1.")

print("\nSTATUT : AUDIT TERMINE")
