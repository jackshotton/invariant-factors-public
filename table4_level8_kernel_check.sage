"""
Check, for the level-8 Rouse--Zureick-Brown curves appearing in Table 4 of
Gonzalez-Jimenez--Lozano-Robledo (excluding the X58* level-4 families), whether

    ker(im(rho_{E,8}) -> GL_2(Z/4Z)) <= SL_2(Z/8Z).

Usage:
    sage table4_level8_kernel_check.sage [GL2FINEDATA]

This script does not scrape webpages. Instead it reads the published Rouse--
Zureick-Brown data file gl2finedata and extracts the relevant matrix
generators directly from that file. The path to the data file may be given as
an argument; the default is data/gl2finedata, relative to the current
directory. We recover the maximal groups X183, X187, X189 by adjoining -I to
any corresponding subgroup X183[a-z], X187[a-z], X189[a-z].

The compressed source is:
    https://users.wfu.edu/rouseja/2adic/gl2finedata.gz
"""

import re
import sys
from pathlib import Path


# We do not locate the data relative to __file__, as recent versions of Sage do
# not set this to the location of the script.
FINE_DATA_FILE = Path(sys.argv[1] if len(sys.argv) > 1 else "data/gl2finedata").resolve()

if not FINE_DATA_FILE.exists():
    raise FileNotFoundError(
        "Missing data file {}. Download and decompress gl2finedata.gz, and either "
        "put it in data/ or give its path as an argument.".format(FINE_DATA_FILE)
    )

# gl2finedata entries look like
#   <ambient_index, subgroup_index, level,
#    MatrixGroup<2, IntegerRing(level) | generators>, "name">
# Here ambient_index is the ambient RZB family label, subgroup_index is the
# group-theoretic index in GL_2(Z/level), and the final quoted string is the
# human-readable label. The generator block is a comma-separated list of
# Matrix(...) and/or DiagonalMatrix(...) expressions.
ENTRY_RE = re.compile(
    r"""
    <
        \s*(\d+)\s*,            # ambient RZB family index
        \s*(\d+)\s*,            # subgroup index in GL_2(Z/level)
        \s*(\d+)\s*,            # level
        \s*MatrixGroup<2,\s*IntegerRing\((\d+)\)\s*\|
        (.*?)                   # generator list
        >\s*,
        \s*"([^"]+)"            # subgroup label
    \s*>
    """,
    re.S | re.X,
)

# The fine data mixes ordinary Matrix(...) generators with occasional
# DiagonalMatrix(...) generators, so we parse those two formats separately.
MATRIX_RE = re.compile(
    r"Matrix\(IntegerRing\(\d+\),\s*2,\s*2,\s*\[\s*([^\]]+?)\s*\]\)"
)
DIAG_RE = re.compile(r"DiagonalMatrix\(IntegerRing\(\d+\),\s*\[\s*([^,\]]+)\s*,\s*([^\]]+)\s*\]\)")

# These are exactly the level-8 families from Table 4 that we want to test.
NAME_RE = re.compile(r"^(X183|X187|X189)([a-z])?$")

R8 = Integers(8)
R4 = Integers(4)
M8 = MatrixSpace(R8, 2)
M4 = MatrixSpace(R4, 2)
I8 = identity_matrix(R8, 2)
I8.set_immutable()
I4 = identity_matrix(R4, 2)

def matrix_from_coeffs(coeffs):
    # The source files list entries row-by-row, so [a,b,c,d] means [[a,b],[c,d]].
    g = matrix([[R8(c) for c in coeffs[:2]], [R8(c) for c in coeffs[2:]]])
    g.set_immutable()
    return g


def parse_generator_block(gen_text):
    # Extract every explicit 2x2 matrix generator listed in one fine-data entry.
    matrices = []
    for matrix_match in MATRIX_RE.finditer(gen_text):
        coeffs = [Integer(x.strip()) for x in matrix_match.group(1).split(",")]
        if len(coeffs) != 4:
            raise ValueError("Unexpected matrix entry: {}".format(coeffs))
        matrices.append(matrix_from_coeffs(coeffs))

    # Turn a diagonal generator DiagonalMatrix(...,[a,d]) into [[a,0],[0,d]].
    for diag_match in DIAG_RE.finditer(gen_text):
        a = Integer(diag_match.group(1).strip())
        d = Integer(diag_match.group(2).strip())
        matrices.append(matrix_from_coeffs([a, 0, 0, d]))

    return matrices


def parse_fine_entries():
    text = FINE_DATA_FILE.read_text(encoding="utf-8", errors="ignore")
    entries = {}

    # Each match gives one subgroup record from gl2finedata. We keep only the
    # level-8 families X183*, X187*, X189* that appear in the table.
    for match in ENTRY_RE.finditer(text):
        ambient_index, subgroup_index, level, ring_level, gen_text, name = match.groups()
        level = Integer(level)
        ring_level = Integer(ring_level)
        if level != 8 or ring_level != 8 or not NAME_RE.match(name):
            continue

        entries[name] = {
            "ambient_index": Integer(ambient_index),
            "subgroup_index": Integer(subgroup_index),
            "level": level,
            "generators": parse_generator_block(gen_text),
        }

    return entries


def build_maximal_entries(fine_entries):
    entries = {}

    # The maximal group X183, X187, or X189 is obtained by adjoining -I to the
    # corresponding subgroup X183a, X187a, or X189a.
    for subgroup_number in [183, 187, 189]:
        prefix = "X{}".format(subgroup_number)
        source_name = prefix + "a"
        if source_name not in fine_entries:
            raise ValueError("Could not find {} in gl2finedata".format(source_name))

        source = fine_entries[source_name]
        entries[prefix] = {
            "ambient_index": source["ambient_index"],
            "subgroup_index": source["subgroup_index"],
            "level": source["level"],
            "generators": list(source["generators"]) + [-I8],
        }

    return entries

def ker_in_SL(generators):
    G = MatrixGroup(generators)
    # ker(G -> GL_2(Z/4Z)) consists of the matrices reducing to the identity.
    ker = {g for g in G if M4(g) == I4}
    return all(M8(g).det() == 1 for g in ker)


entries = parse_fine_entries()
entries.update(build_maximal_entries(entries))

# Print the level-8 families in numerical order, with suffixes a,b,c,... after
# the corresponding maximal group X183, X187, X189.
print("Using data files:")
print("  ", FINE_DATA_FILE)

positive = [name for name, entry in entries.items() if ker_in_SL(entry["generators"])]

print()
print("Curves with ker(im(rho_{E,8}) -> GL_2(Z/4Z)) contained in SL_2(Z/8Z):")
print(", ".join(positive))
