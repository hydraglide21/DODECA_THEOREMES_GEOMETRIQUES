import sympy as sp
import AUDIT_W_HMOINSPLUS_001 as a

# Base H6 : B = [V1, V2, V3, V4, V5, V6]
V1, V2, V3, V4, V5, V6 = a.B

# Generateurs de W
W = a.W

# Deux secteurs restants
Hpp = [V4, V5]
Hmm = [V1 - V3]

def vec(M):
    return sp.Matrix(list(M))

def intersection(A, B):
    # Colonnes : generateurs de A puis de B
    C = sp.Matrix.hstack(
        *[vec(M) for M in A],
        *[vec(M) for M in B]
    )

    N = C.nullspace()

    # Les relations donnent A*c = -B*d
    k = len(A)
    result = []

    for n in N:
        coeff_A = n[:k, :]
        X = sum(
            (coeff_A[i] * A[i] for i in range(k)),
            sp.zeros(3)
        )
        if X != sp.zeros(3):
            result.append(X)

    return C.rank(), N, result

print("\n========== W INTER H_++ ==========")
rang_pp, rel_pp, gen_pp = intersection(W, Hpp)

print("Dimension W :", sp.Matrix.hstack(
    *[vec(M) for M in W]
).rank())
print("Dimension H_++ :", sp.Matrix.hstack(
    *[vec(M) for M in Hpp]
).rank())
print("Dimension W + H_++ :", rang_pp)
print("Dimension intersection :", len(gen_pp))

for i, X in enumerate(gen_pp, 1):
    print(f"\nGENERATEUR {i} :")
    sp.pprint(X)

print("\n========== W INTER H_-- ==========")
rang_mm, rel_mm, gen_mm = intersection(W, Hmm)

print("Dimension W :", sp.Matrix.hstack(
    *[vec(M) for M in W]
).rank())
print("Dimension H_-- :", sp.Matrix.hstack(
    *[vec(M) for M in Hmm]
).rank())
print("Dimension W + H_-- :", rang_mm)
print("Dimension intersection :", len(gen_mm))

for i, X in enumerate(gen_mm, 1):
    print(f"\nGENERATEUR {i} :")
    sp.pprint(X)

print("\nAUDIT TERMINE.")
