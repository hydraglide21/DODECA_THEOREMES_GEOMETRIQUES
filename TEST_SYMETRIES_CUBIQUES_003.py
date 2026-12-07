
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
TEST_SYMETRIES_CUBIQUES_003

Test exact de stabilité des familles Eg (20 champs)
et T2g (39 champs) sous le groupe cubique complet.

Aucune modification des fichiers sources.
Calculs avec SymPy et coefficients rationnels exacts.
"""

import re
import hashlib
import sympy as sp
from pathlib import Path
from itertools import permutations, product

print("=" * 65)
print("TEST EXACT DES SYMETRIES CUBIQUES - VERSION 003")
print("=" * 65)
print("SymPy :", sp.__version__)

# ------------------------------------------------------------
# 1. SOURCE
# ------------------------------------------------------------

SOURCE = Path("bases_cubiques_Eg_T2g_exactes.txt")

if not SOURCE.is_file():
    raise FileNotFoundError("Base source absente : " + str(SOURCE))

BASIS = SOURCE.read_text(encoding="utf-8")

print("Source :", SOURCE.name)
print("Taille :", SOURCE.stat().st_size)
print("SHA256 :", hashlib.sha256(BASIS.encode()).hexdigest())

x, y, z = sp.symbols("x y z")
xyz = (x, y, z)
r2 = x**2 + y**2 + z**2


# ------------------------------------------------------------
# 2. LECTURE DES BASES POLYNOMIALES
# ------------------------------------------------------------

def parse_basis(label):
    pattern = (
        r"=== " + re.escape(label)
        + r" ===\n(.*?)(?=\n=== |\Z)"
    )

    m = re.search(pattern, BASIS, re.S)

    if not m:
        raise ValueError("Base absente : " + label)

    result = []

    for line in m.group(1).splitlines():
        a = re.match(r"\d+\. \((.*)\)$", line.strip())

        if a:
            components = tuple(
                sp.sympify(
                    value,
                    locals={"x": x, "y": y, "z": z}
                )
                for value in a.group(1).split(", ")
            )

            if len(components) != 3:
                raise ValueError("Champ incorrect : " + line)

            result.append(components)

    return result


def lift(p):
    degree = sp.Poly(p, x, y, z).total_degree()

    return tuple(
        sp.expand(a * p / (degree + 3))
        for a in xyz
    )


# ------------------------------------------------------------
# 3. RECONSTRUCTION DES 20 CHAMPS Eg
# ------------------------------------------------------------

E = (
    parse_basis("Eg, degré 1, dimension 2")
    + parse_basis("Eg, degré 3, dimension 4")
    + parse_basis("Eg, degré 5, dimension 8")
)

pE = [
    x**2-y**2,
    x**2+y**2-2*z**2,
    r2*(x**2-y**2),
    r2*(x**2+y**2-2*z**2),
    x**4-y**4,
    x**4+y**4-2*z**4
]

E += [lift(p) for p in pE]


# ------------------------------------------------------------
# 4. RECONSTRUCTION DES 39 CHAMPS T2g
# ------------------------------------------------------------

T = (
    parse_basis("T2g, degré 1, dimension 3")
    + parse_basis("T2g, degré 3, dimension 9")
    + parse_basis("T2g, degré 5, dimension 18")
)

pT = [
    x*y,
    y*z,
    z*x,
    r2*x*y,
    r2*y*z,
    r2*z*x,
    x*y*(x**2+y**2-2*z**2),
    y*z*(y**2+z**2-2*x**2),
    z*x*(z**2+x**2-2*y**2)
]

T += [lift(p) for p in pT]

assert len(E) == 20
assert len(T) == 39

print()
print("Reconstruction Eg :", len(E))
print("Reconstruction T2g :", len(T))


# ------------------------------------------------------------
# 5. ACTION D'UNE MATRICE SUR UN CHAMP VECTORIEL
# ------------------------------------------------------------

def transform_field(U, Q):
    Q = sp.Matrix(Q)

    # Q^{-1} x
    inverse = Q.inv()

    substitutions = {
        xyz[i]: sum(
            inverse[i, j] * xyz[j]
            for j in range(3)
        )
        for i in range(3)
    }

    # Substitution simultanée indispensable
    V = [
        sp.expand(
            U[i].subs(substitutions, simultaneous=True)
        )
        for i in range(3)
    ]

    # Multiplication du vecteur par Q
    result = tuple(
        sp.expand(
            sum(Q[i, j] * V[j] for j in range(3))
        )
        for i in range(3)
    )

    return result


# ------------------------------------------------------------
# 6. REPRESENTATION EXACTE DES POLYNOMES
# ------------------------------------------------------------

def monomial_list(max_degree):
    result = []

    for degree in range(max_degree + 1):
        for a in range(degree + 1):
            for b in range(degree - a + 1):
                c = degree - a - b
                result.append((a, b, c))

    return result


def vectorize_field(U, monomials):
    result = []

    for component in U:
        poly = sp.Poly(
            sp.expand(component),
            x, y, z
        )

        for a, b, c in monomials:
            result.append(
                poly.coeff_monomial(x**a * y**b * z**c)
            )

    return sp.Matrix(result)


# ------------------------------------------------------------
# 7. PREPARATION D'UNE FAMILLE
# ------------------------------------------------------------

def prepare_family(family):
    degrees = []

    for U in family:
        component_degrees = [
            sp.Poly(component, x, y, z).total_degree()
            for component in U
            if component != 0
        ]

        degrees.append(max(component_degrees))

    maximum = max(degrees)
    monomials = monomial_list(maximum)

    B = sp.Matrix.hstack(*[
        vectorize_field(U, monomials)
        for U in family
    ])

    rank = B.rank()

    return B, monomials, rank


# ------------------------------------------------------------
# 8. TEST D'APPARTENANCE A L'ESPACE
# ------------------------------------------------------------

def belongs_to_family(B, vector, rank):
    augmented = B.row_join(vector)

    return augmented.rank() == rank


def test_matrix(name, Q, family, B, monomials, rank):
    failures = []

    for index, U in enumerate(family):
        transformed = transform_field(U, Q)

        vector = vectorize_field(
            transformed,
            monomials
        )

        if not belongs_to_family(B, vector, rank):
            failures.append(index + 1)

    return failures


# ------------------------------------------------------------
# 9. GENERATEURS
# ------------------------------------------------------------

GENERATORS = {
    "Sx": sp.diag(-1, 1, 1),

    "Sy": sp.diag(1, -1, 1),

    "Pxy": sp.Matrix([
        [0, 1, 0],
        [1, 0, 0],
        [0, 0, 1]
    ])
}


# ------------------------------------------------------------
# 10. GROUPE CUBIQUE : 48 MATRICES
# ------------------------------------------------------------

def cubic_group():
    matrices = []

    for perm in permutations(range(3)):
        for signs in product([-1, 1], repeat=3):
            Q = sp.zeros(3)

            for i in range(3):
                Q[i, perm[i]] = signs[i]

            matrices.append(Q)

    return matrices


GROUP = cubic_group()

assert len(GROUP) == 48
assert len({tuple(Q) for Q in GROUP}) == 48


# ------------------------------------------------------------
# 11. TEST COMPLET
# ------------------------------------------------------------

def run_family(name, family):

    print()
    print("=" * 65)
    print("FAMILLE :", name)
    print("=" * 65)

    B, monomials, rank = prepare_family(family)

    print("Nombre de champs :", len(family))
    print("Rang exact initial :", rank)

    if rank != len(family):
        print("ALERTE : famille initialement dépendante")

    generator_ok = True

    for gname, Q in GENERATORS.items():

        failures = test_matrix(
            gname, Q, family, B, monomials, rank
        )

        print()
        print(gname, ":", len(failures), "échec(s)")

        if failures:
            generator_ok = False
            print("Champs hors espace :", failures)

    print()
    print("--- TEST DES 48 ELEMENTS ---")

    group_failures = 0

    for index, Q in enumerate(GROUP, 1):

        failures = test_matrix(
            "Q" + str(index),
            Q,
            family,
            B,
            monomials,
            rank
        )

        if failures:
            group_failures += 1

    print("Matrices testées :", len(GROUP))
    print("Matrices avec échec :", group_failures)

    if generator_ok and group_failures == 0:
        print("RESULTAT : STABILITE EXACTE CONFIRMEE")
    else:
        print("RESULTAT : STABILITE NON CONFIRMEE")

    return generator_ok, group_failures


# ------------------------------------------------------------
# 12. EXECUTION
# ------------------------------------------------------------

result_E = run_family("Eg - 20 champs", E)
result_T = run_family("T2g - 39 champs", T)

print()
print("=" * 65)
print("BILAN GENERAL")
print("=" * 65)

print("Eg :", result_E)
print("T2g :", result_T)

if (
    result_E[0] and result_E[1] == 0
    and result_T[0] and result_T[1] == 0
):
    print("LES DEUX FAMILLES SONT STABLES SOUS LE GROUPE CUBIQUE.")
else:
    print("AU MOINS UNE FAMILLE N'EST PAS CERTIFIEE STABLE.")

print("FIN DU TEST 003")

