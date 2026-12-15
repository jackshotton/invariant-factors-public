#!/usr/bin/env python
"""Process LMFDB elliptic-curve CSV files into coincidence dictionaries.

Usage (with the Python of a Sage installation; see README.md):
    python process_curvedata.py [--output OUTPUT] CSV [CSV ...]
    python process_curvedata.py CSV [CSV ...] > curve_coincidences.txt

Input:
    One or more CSV files downloaded from the LMFDB elliptic-curve data.
    Each row is expected to contain at least the columns listed in
    ``CURVE_KEYS``:
    ``lmfdb_label``, ``conductor``, ``disc``, ``nonmax_primes``,
    ``elladic_images``, ``modell_images``, ``adelic_level``,
    ``adelic_index``, ``adelic_genus``, ``ainvs``, and ``modm_images``.
    The list-valued columns are expected to be in the same bracketed string format
    used by the LMFDB export, for example ``[2, 3]`` or
    ``['2B', '3B.1.2']``.

Computations:
    For each curve, the script parses the selected fields, builds a dictionary
    of known mod-m image data from ``modm_images``, extends this to a
    ``complete_image_list`` on all divisors of the adelic level, computes the
    corresponding image orders, and evaluates the inclusion-exclusion quantity
    ``C_E,j`` for each divisor ``j`` of the adelic level. When ``C_E,j = 0``,
    it records ``j`` in ``zero_js`` and searches for primitive coincidence
    pairs ``[j, p]`` with the same image order at levels ``j`` and ``jp``.

Output:
    The script writes one Python-literal dictionary per line. Each output
    record contains the parsed input fields, the derived ``modm_images_dict``,
    ``complete_image_list``, ``zero_js``, and ``j_coincidences``. Only curves
    with at least one vanishing ``C_E,j`` are written.
"""

import argparse
import csv
import os
import sys
from functools import lru_cache
from pathlib import Path

# Lines only required when codex is running the script from sandbox
# os.environ.setdefault("TMPDIR", "/tmp")
# os.environ.setdefault("DOT_SAGE", "/tmp/.sage")

from sage.all import divisors, factor, gcd, moebius


CURVE_KEYS = [
    "lmfdb_label",
    "conductor",
    "disc",
    "nonmax_primes",
    "elladic_images",
    "modell_images",
    "adelic_level",
    "adelic_index",
    "adelic_genus",
    "ainvs",
    "modm_images",
]

INTEGER_KEYS = [
    "conductor",
    "disc",
    "adelic_level",
    "adelic_index",
    "adelic_genus",
]

INTEGER_LIST_KEYS = [
    "nonmax_primes",
    "ainvs",
]

STRING_LIST_KEYS = [
    "elladic_images",
    "modell_images",
    "modm_images",
]


def parse_args():
    """Parse command-line arguments for CSV inputs and optional output path."""
    parser = argparse.ArgumentParser(
        description="Process LMFDB curvedata CSV files into coincidence dictionaries."
    )
    parser.add_argument(
        "--output",
        help="Output file for processed curve records. Defaults to stdout.",
    )
    parser.add_argument(
        "inputs",
        metavar="CSV",
        nargs="*",
        help="Input CSV files.",
    )
    return parser.parse_args()


def write_curve(handle, curve):
    """Write one processed curve record as a single Python-literal line."""
    handle.write(repr(curve))
    handle.write("\n")


def log(message):
    """Print a progress message to stderr."""
    print(message, file=sys.stderr)


def parse_int_list(value):
    """Parse an LMFDB-style bracketed list of integers."""
    inner = value[1:-1].strip()
    if not inner:
        return []
    return [int(part) for part in inner.split(", ")]


def parse_str_list(value):
    """Parse an LMFDB-style bracketed list of quoted strings."""
    inner = value[1:-1].strip()
    if not inner:
        return []
    return inner[1:-1].split("', '")


def parse_curve_row(row):
    """Convert one CSV row into a typed curve dictionary."""
    if len(row) != len(CURVE_KEYS):
        raise ValueError("Expected {} columns, found {}".format(len(CURVE_KEYS), len(row)))

    curve = dict(zip(CURVE_KEYS, row))
    for key in INTEGER_KEYS:
        curve[key] = int(curve[key])
    for key in INTEGER_LIST_KEYS:
        curve[key] = parse_int_list(curve[key])
    for key in STRING_LIST_KEYS:
        curve[key] = parse_str_list(curve[key])
    curve["modm_images_dict"] = mod_m_images_to_dict(curve["modm_images"])
    return curve


def mod_m_images_to_dict(mod_m_images):
    """Index mod-m image strings by level, keeping order, index, and label."""
    return {
        int(s.split(".")[0]): [int(s.split(".")[1]), int(s.split(".")[2].split("-")[0]), s]
        for s in mod_m_images
    }


def all_mod_m_images(mod_m_images, level_divisors):
    """Extend known mod-m image data to all divisors of the adelic level, 
    as LMFDB only stores these for m such that the index jumps."""
    known_images = dict(mod_m_images)
    known_images[1] = [1, 0, "1"]
    complete_image_list = {}

    for d in sorted(known_images):
        for e in level_divisors:
            if e % d == 0:
                complete_image_list[e] = known_images[d][0]

    return complete_image_list


@lru_cache(maxsize=None)
def gl2_order(n):
    result = 1
    for p, e in factor(n):
        result *= p**(4*e-4)*(p**2-1)*(p**2-p)
    return result


def image_order(j, index):
    """Recover an image order from its index in GL_2(Z/jZ)."""
    return gl2_order(j) // index


def divisors_list(n):
    """Return the positive divisors of n as a list of ints."""
    return [int(d) for d in divisors(n)]


def Cej_inc_exc(j, image_orders, divisor_lookup, moebius_lookup, top_order):
    """Evaluate the inclusion-exclusion quantity C_E,j."""
    return sum(
        moebius_lookup[k] * top_order // image_orders[j * k]
        for k in divisor_lookup[j]
    )


def find_coincident_primes(j, image_orders, prime_lookup):
    """Return primes p for which the image orders at j and jp agree."""
    target_order = image_orders[j]
    return [p for p in prime_lookup[j] if image_orders[j * p] == target_order]


def analyze_curve(curve):
    """Compute zero_js and primitive coincidence pairs for one curve.

    Returns the augmented curve dictionary, or None if no divisor j has C_E,j = 0.
    """
    level = curve["adelic_level"]
    level_divisors = divisors_list(level)
    level_primes = [int(p) for p, _ in factor(level)]
    # For performance we precompute various data requiring factoring of divisors of n
    # and pass these to the other functinos we need.
    moebius_lookup = {k: moebius(k) for k in level_divisors}
    divisor_lookup = {
        j: [e // j for e in level_divisors if e % j == 0]
        for j in level_divisors
    }
    prime_lookup = {
        j: [p for p in level_primes if (level // j) % p == 0]
        for j in level_divisors
    }
    complete_image_list = all_mod_m_images(curve["modm_images_dict"], level_divisors)
    image_orders = {j: image_order(j, complete_image_list[j]) for j in level_divisors}
    top_order = image_orders[level]
    js = []
    zero_js = []
    js_by_prime = {}
    rel = False

    for j in level_divisors:
        if Cej_inc_exc(j, image_orders, divisor_lookup, moebius_lookup, top_order) == 0:
            rel = True
            zero_js.append(j)
            for p in find_coincident_primes(j, image_orders, prime_lookup):
                primitive = True
                for d in js_by_prime.get(p, []):
                    if j % d == 0 and (j // d) % p != 0:
                        primitive = False
                        break
                if primitive:
                    js.append([j, p])
                    js_by_prime.setdefault(p, []).append(j)

    if not rel:
        return None

    curve["complete_image_list"] = complete_image_list
    curve["zero_js"] = zero_js
    curve["j_coincidences"] = js
    return curve


def process_file(input_path, output_handle):
    """Process one CSV file and write any matching curve records."""
    total_rows = 0
    added_examples = 0

    log("Processing {}".format(input_path))

    with input_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            total_rows += 1
            curve = parse_curve_row(row)
            analyzed_curve = analyze_curve(curve)
            if analyzed_curve is not None:
                write_curve(output_handle, analyzed_curve)
                added_examples += 1

            if total_rows % 1000 == 0:
                log(
                    "  rows: {}  stored: {}  added this run: {}".format(
                        total_rows, added_examples, added_examples
                    )
                )

    log("  wrote {} records from {}".format(added_examples, input_path))
    log("  total rows: {}  added this run: {}".format(total_rows, added_examples))


def main():
    args = parse_args()
    input_paths = [Path(path).resolve() for path in args.inputs]
    if not input_paths:
        raise SystemExit("No input CSV files found.")

    missing = [path for path in input_paths if not path.exists()]
    if missing:
        raise SystemExit("Missing input files: {}".format(", ".join(str(path) for path in missing)))

    if args.output:
        output_path = Path(args.output).resolve()
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with output_path.open("w", encoding="utf-8") as output_handle:
            for input_path in input_paths:
                process_file(input_path, output_handle)
        log("Wrote combined output to {}".format(output_path))
        return

    for input_path in input_paths:
        process_file(input_path, sys.stdout)


if __name__ == "__main__":
    main()
