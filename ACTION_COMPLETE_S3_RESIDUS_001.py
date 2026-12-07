import sympy as sp
from pathlib import Path
from itertools import permutations
import AUDIT_W_HMOINSPLUS_001 as a

OUT = Path("ACTION_COMPLETE_S3_RESIDUS_001.txt")
assert not OUT.exists(), "Rapport déjà existant : arrêt."

x, y, z = sp.symbols("x y z")
VARS = (x, y, z)

B1 = list(a.B)
M12, M13, M23 = list(a.W)

def transform(M, p):
    P = sp.zeros(3)
    for i in range(3):
        P[p[i], i] = 1
    sub = {VARS[i]: VARS[p[i]] for i in range(3)}
    return (P * M.subs(sub, simultaneous=True) * P.T).applyfunc(sp.expand)

def integral_monomial(exponents):
    q = sp.Rational(1)
    for n in exponents:
        if n % 2:
            return sp.Rational(0)
        q /= (n + 1) * 2**n
    return q

def integral(expr):
    poly = sp.Poly(sp.expand(expr), x, y, z, domain=sp.QQ)
    return sp.factor(sum(
        c * integral_monomial(e) for e, c in poly.terms()
    ))

def inner(A, C):
    return sp.factor(sum(
        integral(A[i,j] * C[i,j])
        for i in range(3) for j in range(3)
    ))

def project(M, basis):
    G = sp.Matrix(6, 6, lambda i,j: inner(basis[i], basis[j]))
    b = sp.Matrix([inner(basis[i], M) for i in range(6)])
    coeffs = G.LUsolve(b)
    P = sum((coeffs[i] * basis[i] for i in range(6)),
            sp.zeros(3)).applyfunc(sp.expand)
    R = (M - P).applyfunc(sp.expand)
    assert all(inner(v, R) == 0 for v in basis)
    return P, R

p12 = (1, 0, 2)
p132 = (2, 0, 1)

B2 = [transform(M, p12) for M in B1]
B3 = [transform(M, p132) for M in B1]

_, R1 = project(M23, B1)
_, R2 = project(M13, B2)
_, R3 = project(M12, B3)

residues = [R1, R2, R3]
labels = ["R1", "R2", "R3"]

results = []
all_ok = True

for p in permutations(range(3)):
    mapping = []
    used = set()

    for i, Ri in enumerate(residues):
        image = transform(Ri, p)
        matches = [
            j for j, Rj in enumerate(residues)
            if image == Rj
        ]

        if len(matches) != 1 or matches[0] in used:
            all_ok = False
            mapping.append(f"{labels[i]} : AUCUNE IMAGE UNIQUE")
        else:
            j = matches[0]
            used.add(j)
            mapping.append(f"{labels[i]} -> {labels[j]}")

    metric_ok = all(
        inner(transform(residues[i], p),
              transform(residues[j], p))
        == inner(residues[i], residues[j])
        for i in range(3) for j in range(3)
    )

    if len(used) != 3 or not metric_ok:
        all_ok = False

    results.append(
        f"Permutation {p} : " + " ; ".join(mapping)
        + f" | metrique_preservee = {metric_ok}"
    )

lines = [
    "ACTION COMPLETE DE S3 SUR LES TROIS RESIDUS",
    "",
    "Les residus sont reconstruits par projections exactes.",
    "Les six permutations de S3 sont examinees.",
    "",
    *results,
    "",
    f"Six actions verifiees : {all_ok}",
    "STATUT : " + (
        "ACTION COMPLETE VERIFIEE EXACTEMENT"
        if all_ok else "CONTROLE NON CONCLUANT"
    )
]

report = "\n".join(lines) + "\n"
OUT.write_text(report, encoding="utf-8")
print(report)
print("Rapport cree :", OUT)
print("Aucun fichier precedent modifie.")
