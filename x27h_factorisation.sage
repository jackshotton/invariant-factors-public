"""
Verify the factorisation of the universal cubic in the Weierstrass model of the universal
elliptic curve for the modular curve X27h, as given in Gonzalez-Jimenez--Lozano-Robledo Section 6.3.
Also verify its discriminant, and find the nonzero rational t giving curves with CM.
"""

R.<t, y> = PolynomialRing(QQ)

A = -432*t^4 + 1512*t^2 - 27
B = 3456*t^6 + 28512*t^4 - 7128*t^2 - 54
f = y^3 + A*y + B

factorisation = f.factor()
linear_factor = factorisation[0][0]
quadratic_factor = factorisation[1][0]

print("Universal cubic:")
print(f)
print()

print("Factorization over Q(t):")
print(factorisation)
print()

assert linear_factor.degree(y) == 1
assert quadratic_factor.degree(y) == 2

disc_quad = quadratic_factor.discriminant(y)
print("Discriminant of quadratic factor:")
print(disc_quad)
print()

assert disc_quad == -5184*t^2

U.<u> = PolynomialRing(QQ)
K.<i> = NumberField(u^2 + 1)
R_K = R.change_ring(K)
t, y = R_K.gens()

A_K = R_K(A)
B_K = R_K(B)
f_K = R_K(f)
factorisation_K = f_K.factor()
roots = [-(factor.subs(y=0)) / factor.monomial_coefficient(y) for factor, _ in factorisation_K]

# The order in which Sage returns the factors depends on the version, so we fix
# the labelling of the roots: root1 is the root defined over Q(t), and root2 is
# the one of the two conjugate roots with root1 - root2 = 9*(1 - 2*t*i)^2.
root1 = R_K(-linear_factor.subs(y=0) / linear_factor.monomial_coefficient(R.gen(1)))
assert root1 in roots
root2, root3 = [root for root in roots if root != root1]
if root1 - root2 != 9 * (1 - 2*t*i)^2:
    root2, root3 = root3, root2

print("Factorization over Q(i)(t):")
print(factorisation_K)
print()

assert f_K == (y - root1) * (y - root2) * (y - root3)

d12 = root1 - root2
d13 = root1 - root3
d23 = root2 - root3

print("Root differences:")
print("root1 - root2 =", d12)
print("root1 - root3 =", d13)
print("root2 - root3 =", d23)
print()

assert d12 == 9 * (1 - 2*t*i)^2
assert d13 == 9 * (1 + 2*t*i)^2
assert d23 == 72 * t * i

print("Verified identities:")
print("root1 - root2 = 9*(1 - 2*t*i)^2")
print("root1 - root3 = 9*(1 + 2*t*i)^2")
print("root2 - root3 = 72*t*i")
print()

# The discriminant of E_t, and the nonzero rational t for which E_t has complex multiplication
S.<t> = PolynomialRing(QQ)
A = -432*t^4 + 1512*t^2 - 27
B = 3456*t^6 + 28512*t^4 - 7128*t^2 - 54

assert -16*(4*A^3 + 27*B^2) == -2^10 * 3^12 * t^2 * (1 + 4*t^2)^4

cm_j_invariants = [j for D, f, j in cm_j_invariants_and_orders(QQ)]
assert len(cm_j_invariants) == 13

# For nonzero rational t, j(E_t) = c if and only if 1728*4*A^3 = c*(4*A^3 + 27*B^2)
cm_t = {r for c in cm_j_invariants
        for r in (1728*4*A^3 - c*(4*A^3 + 27*B^2)).roots(multiplicities=False) if r != 0}
assert cm_t == {1/2, -1/2}

print("The discriminant of E_t is -2^10 * 3^12 * t^2 * (1 + 4*t^2)^4")
print("The nonzero rational t for which E_t has CM:", sorted(cm_t))
