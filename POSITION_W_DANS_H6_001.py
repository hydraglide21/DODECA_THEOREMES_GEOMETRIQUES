import sympy as sp
import AUDIT_W_HMOINSPLUS_001 as a

B = a.B
W = a.W

tous = B + W
variables = sorted(
    set().union(*(M.free_symbols for M in tous)),
    key=str
)

monomes = [set() for _ in range(9)]

for M in tous:
    for k, expr in enumerate(list(M)):
        P = sp.Poly(expr, *variables, domain=sp.QQ)
        monomes[k].update(P.monoms())

monomes = [sorted(s) for s in monomes]

def vec(M):
    valeurs = []
    for k, expr in enumerate(list(M)):
        P = sp.Poly(expr, *variables, domain=sp.QQ)
        valeurs.extend(P.coeff_monomial(m) for m in monomes[k])
    return sp.Matrix(valeurs)

A = sp.Matrix.hstack(*[vec(M) for M in B])

print("\nRANG DE LA BASE H6 :", A.rank())
print("DIMENSION W :", sp.Matrix.hstack(*[vec(M) for M in W]).rank())

noms = ["M12", "M13", "M23"]

for nom, M in zip(noms, W):
    print("\n================================")
    print("TENSEUR :", nom)

    v = vec(M)
    rang_aug = A.row_join(v).rank()

    print("Rang de H6 :", A.rank())
    print("Rang après ajout :", rang_aug)

    if rang_aug != A.rank():
        print("CONCLUSION : tenseur hors de H6.")
        continue

    solution, parametres = A.gauss_jordan_solve(v)
    c = [sp.factor(q) for q in solution]

    print("CONCLUSION : tenseur dans H6.")
    print("Coordonnees (V1,...,V6) :")
    print(c)

    # Décomposition en secteurs
    hpp = [0, 0, c[3], c[4], 0, 0]
    hmp = [(c[0]+c[2])/2, c[1],
           (c[0]+c[2])/2, 0, 0, c[5]]
    hmm = [(c[0]-c[2])/2, 0,
           -(c[0]-c[2])/2, 0, 0, 0]

    print("Composante H++ :", hpp)
    print("Composante H-+ :", hmp)
    print("Composante H-- :", hmm)

print("\nAUDIT DE POSITION TERMINE")
