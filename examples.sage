"""
Verify the examples in Section 4.2, using the indices of the mod-m images from the LMFDB.
"""

# Pairs (m, index of the mod-m image), from the LMFDB field modm_images.
# The index only changes at these m.
images = {
    "198.c1": [(2,3), (5,12), (8,6), (10,36), (15,24), (30,72), (40,72), (66,6), (110,72),
               (120,144), (264,12), (330,144), (440,144), (1320,288)],
    "196.a1": [(2,2), (3,4), (6,8), (9,12), (12,16), (14,6), (18,72), (21,8), (28,12),
               (36,144), (42,48), (63,72), (84,96), (126,432), (252,864)],
    "300.b1": [(3,4), (6,8), (15,8), (18,24), (30,16), (90,48)],
    "300.b2": [(3,4), (6,24), (15,8), (30,48)],
    "1680.g2": [(2,6), (3,4), (4,12), (6,24), (12,96), (20,24), (60,192), (84,192), (420,384)],
    "106134.cy4": [(2,3), (3,12), (6,36), (12,72), (28,6), (42,72), (84,144), (114,72), (228,144),
                   (399,24), (798,144), (1197,72), (1596,288), (2394,432), (4788,864)],
}

def degree(label, n):
    """[Q(E[n]) : Q]"""
    index = max([i for m, i in images[label] if n % m == 0], default=1)
    return GL(2, Zmod(n)).order() // index

def contained(label, a, b):
    """Is Q(E[a]) contained in Q(E[b])?"""
    return degree(label, lcm(a, b)) == degree(label, b)

# (1)
E = EllipticCurve([1, -1, 0, -90585, 10516473])
assert E.division_field(2).is_isomorphic(QuadraticField(33))
assert contained("198.c1", 2, 33) and contained("198.c1", 2, 55)

# (2)
E = EllipticCurve([0, -1, 0, -142, 701])
K = E.division_field(2)
assert K.degree() == 3 and K.discriminant() == 7^2
assert contained("196.a1", 2, 7) and contained("196.a1", 2, 9)

# (3)
assert degree("300.b1", 2) == 6
assert contained("300.b1", 2, 9)

# (4)
assert degree("300.b2", 3) == 12
assert contained("300.b2", 2, 3) and contained("300.b2", 3, 10)

# (5)
E = EllipticCurve([0, -1, 0, -351240, 80233200])
G = E.division_field(4).galois_group()
assert G.order() == 8 and G.exponent() == 2
assert contained("1680.g2", 4, 105)

# (6)
E = EllipticCurve([1, 0, 0, -197683788, 32867610768])
K.<a> = QuadraticField(57)
assert E.division_field(2).is_isomorphic(K)
x = polygen(QQ)
K.<a, b> = NumberField([x^2 + 3, x^2 - 133])
assert E.division_field(3).is_isomorphic(K.absolute_field("c"))
assert E.division_field(4)(7).is_square()
assert contained("106134.cy4", 2, 21) and contained("106134.cy4", 2, 57)
assert contained("106134.cy4", 3, 76) and contained("106134.cy4", 3, 266)
# These are the only primitive coincidences
coincidences = [(j, p) for j in divisors(4788) for p in prime_divisors(4788 // j)
                if contained("106134.cy4", j*p, j)]
primitive = [(j, p) for j, p in coincidences
             if not any(q == p and d < j and j % d == 0 and (j // d) % p != 0 for d, q in coincidences)]
assert primitive == [(21, 2), (57, 2), (76, 3), (266, 3)]

print("All examples verified.")
