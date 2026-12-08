import sympy as sp
import OPERATEUR_TOTAL_PROJECTIONS_S3_001 as op

print("=== ALGEBRE DES TROIS PROJECTIONS ===")

A_list = []

for k, Hk in enumerate(op.H, start=1):
    Ak = sp.zeros(3)
    for i in range(3):
        for j in range(3):
            Ak[i,j] = sp.factor(
                op.inner(op.R[i], op.projection(Hk, op.R[j])) / op.d
            )
    A_list.append(Ak)

    print(f"\nA{k} :")
    sp.pprint(Ak)

    print("Symétrique :", Ak == Ak.T)
    print("Polynôme caractéristique :")
    t = sp.symbols("t")
    sp.pprint(sp.factor(Ak.charpoly(t).as_expr()))

Atotal = sum(A_list, sp.zeros(3))

print("\n=== SOMME ===")
sp.pprint(Atotal)
print("Somme égale à A :", Atotal == op.A)
assert Atotal == op.A

print("\n=== COMMUTATEURS ===")
for i in range(3):
    for j in range(i+1, 3):
        C = (A_list[i]*A_list[j] -
             A_list[j]*A_list[i]).applyfunc(sp.factor)

        print(f"\n[A{i+1}, A{j+1}] :")
        sp.pprint(C)
        print("Commutateur nul :", C == sp.zeros(3))
        print("Rang exact :", C.rank())

print("\n=== PRODUITS SYMETRIQUES ===")
for i in range(3):
    for j in range(i+1, 3):
        S = (A_list[i]*A_list[j] +
             A_list[j]*A_list[i]).applyfunc(sp.factor)

        print(f"\nA{i+1}A{j+1} + A{j+1}A{i+1} :")
        sp.pprint(S)

print("\nSTATUT : CALCUL EXACT TERMINE")
