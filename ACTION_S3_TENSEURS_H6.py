import sympy as sp
from itertools import permutations

x, y, z = sp.symbols("x y z")
vars_ = (x, y, z)

def F(a, b):
    return (
        sp.Rational(5,2)*(a**4+b**4)
        - sp.Rational(65,72)*(a**2+b**2)
        + sp.Rational(2285,15552)
    )

M12, M13, M23 = [sp.zeros(3) for _ in range(3)]
M12[0,1] = M12[1,0] = F(x,y)
M13[0,2] = M13[2,0] = F(x,z)
M23[1,2] = M23[2,1] = F(y,z)

family = {
    (0,1): M12,
    (0,2): M13,
    (1,2): M23
}

def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i],i] = 1
    sub = {vars_[i]: vars_[p[i]] for i in range(3)}
    return P * M.subs(sub, simultaneous=True) * P.T

print("=== ACTION EXACTE DE S3 ===")

all_ok = True

for p in permutations(range(3)):
    print("\nPermutation :", p)
    transformed = []

    for pair, M in family.items():
        Mt = transform(M,p)
        new_pair = tuple(sorted((p[pair[0]],p[pair[1]])))

        expected = family[new_pair]
        ok = sp.simplify(Mt-expected) == sp.zeros(3)
        all_ok = all_ok and ok

        print(pair, "->", new_pair, "| égalité exacte :", ok)
        transformed.append(Mt)

print("\nToutes les égalités sont exactes :", all_ok)

assert all_ok
print("CONCLUSION : STABILITE SOUS S3 CONFIRMEE.")
