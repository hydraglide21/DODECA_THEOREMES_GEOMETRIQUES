import sympy as sp

t, phi = sp.symbols("t phi", real=True)
I = sp.eye(2)
Z = sp.zeros(2)

def zero_matrix(M):
    return all(sp.trigsimp(sp.simplify(x)) == 0 for x in M)

def same(A, B):
    return zero_matrix(A - B)

R = sp.Matrix([
    [sp.cos(phi), -sp.sin(phi)],
    [sp.sin(phi),  sp.cos(phi)]
])
Dplus = I
Dminus = sp.diag(1, -1)

Up = sp.Matrix.vstack(I, Z)
Um = sp.Matrix.vstack(Z, I)

def audit(D, label):
    O = R * D
    Op = sp.diff(O, phi)

    U = Up * sp.cos(t/2) + Um * O * sp.sin(t/2)
    P = U * U.T

    Q = sp.diff(P, phi)
    H = Up * Op.T * Um.T + Um * Op * Up.T

    tests = {
        "O orthogonale": same(O.T * O, I),
        "Projecteur symetrique": same(P.T, P),
        "Projecteur idempotent": same(P * P, P),
        "Variation formule sin(t)/2": same(
            Q, sp.sin(t) * H / 2
        ),
        "Variation nulle en t=0": zero_matrix(Q.subs(t, 0)),
        "Variation nulle en t=pi": zero_matrix(Q.subs(t, sp.pi)),
        "Variation non nulle a t=pi/2": not zero_matrix(
            Q.subs({t: sp.pi/2, phi: 0})
        ),
        "Equation de Jacobi Q''+Q=0": zero_matrix(
            sp.diff(Q, t, 2) + Q
        ),
        "H symetrique": same(H.T, H),
    }

    print("\n===", label, "===")
    for k, v in tests.items():
        print(k + " :", v)

    print("Matrice H(phi) :")
    sp.pprint(H)

    print("Matrice Q(phi,t) :")
    sp.pprint(Q)

    return all(tests.values())

ok1 = audit(Dplus, "Composante det +1")
ok2 = audit(Dminus, "Composante det -1")

print("\n=== CONCLUSION ===")
print("Variation = sin(t)/2 * H sur les deux composantes :", ok1 and ok2)
print("STATUT :", "TOUS LES CONTROLES PASSENT" if ok1 and ok2 else "CONTROLES A EXAMINER")
