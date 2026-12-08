
import sympy as sp

I2 = sp.eye(2)
E = [
    sp.Matrix([[1,0],[0,0]]),
    sp.Matrix([[0,1],[0,0]]),
    sp.Matrix([[0,0],[1,0]]),
    sp.Matrix([[0,0],[0,1]])
]

phi = sp.symbols("phi", real=True)
Rot = sp.Matrix([
    [sp.cos(phi), -sp.sin(phi)],
    [sp.sin(phi),  sp.cos(phi)]
])
Ref = sp.diag(1,-1)

def zero(M):
    return all(sp.trigsimp(x) == 0 for x in M)

def R(B,X,Z):
    return (
        B*X.T*Z - X*B.T*Z
        + Z*X.T*B - Z*B.T*X
    )

def coords(M):
    return sp.Matrix([M[0,0], M[0,1], M[1,0], M[1,1]])

def audit(O, label):
    A = O/2
    images = [sp.simplify(R(B,A,A)) for B in E]
    J = sp.Matrix.hstack(*[coords(M) for M in images])
    J = J.applyfunc(sp.trigsimp)

    checks = {
        "O orthogonale": zero(O.T*O-I2),
        "A = O/2": zero(2*A-O),
        "Jacobi idempotent": zero(J*J-J),
        "Trace Jacobi = 1": sp.trigsimp(sp.trace(J)-1)==0,
        "Jacobi diagonalizable": J.is_diagonalizable(),
        "Spectre {0:3, 1:1}":
            J.eigenvals() == {sp.Integer(0):3, sp.Integer(1):1}
    }

    print("\n===", label, "===")
    for name, ok in checks.items():
        print(name, ":", ok)
    print("Determinant O :", sp.trigsimp(O.det()))
    print("Matrice Jacobi :")
    sp.pprint(J)
    print("Valeurs propres :", J.eigenvals())
    return all(checks.values())

Oplus = Rot
Ominus = Rot*Ref

ok1 = audit(Oplus, "Composante SO(2)")
ok2 = audit(Ominus, "Composante det -1")

print("\n=== CONCLUSION ===")
print("Spectre invariant sur les deux composantes :", ok1 and ok2)
print("Multiplicite de la valeur propre 1 : 1")
print("Multiplicite de la valeur propre 0 : 3")
print("\nSTATUT :",
      "TOUS LES CONTROLES PASSENT" if ok1 and ok2
      else "CONTROLES A EXAMINER")
