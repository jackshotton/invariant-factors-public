#!/usr/bin/env python
"""Check two coincidence claims against processed curve data.

Usage:
    python verifications.py INPUT

The processed data file is expected to contain one Python-literal dictionary per
line, as written by process_curvedata.py.

The claims checked are:
1. If C_E,j = 0, then there is some coincidence prime.
2. If C_E,j = 0, then every coincidence prime is 2 or 3.

The script also counts the curves with a coincidence, and the primitive
coincidences.
"""

import argparse
import ast
from collections import Counter
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Verify coincidence claims using processed curve data."
    )
    parser.add_argument(
        "input",
        help="Processed data file to read.",
    )
    return parser.parse_args()


def coincidence_primes(j, primitive_coincidences):
    return {
        p
        for d, p in primitive_coincidences
        if j % d == 0 and j % (p * d) != 0
    }


def analyze_curve(curve):
    primitive_coincidences = [tuple(pair) for pair in curve.get("j_coincidences", [])]
    zero_js = curve["zero_js"]
    coincidences = {j: coincidence_primes(j, primitive_coincidences) for j in zero_js}

    return zero_js, coincidences

def main():
    args = parse_args()
    input_path = Path(args.input).resolve()
    if not input_path.exists():
        raise SystemExit("Missing input file: {}".format(input_path))

    total_curves = 0
    no_coincidence_counterexamples = []
    bad_prime_counterexamples = []
    curves_by_prime = Counter()  # p -> number of curves with a p-coincidence
    primitive_by_prime = Counter()  # p -> number of primitive p-coincidences
    curves_by_number = Counter()  # n -> number of curves with n primitive coincidences

    with input_path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            curve = ast.literal_eval(line)

            total_curves += 1

            if total_curves % 1000 == 0:
                print("Read {} curves".format(total_curves))

            primes = [p for _, p in curve["j_coincidences"]]
            curves_by_number[len(primes)] += 1
            primitive_by_prime.update(primes)
            curves_by_prime.update(set(primes))

            zero_js, coincidences = analyze_curve(curve)
            if not zero_js:
                continue

            for j in zero_js:
                primes = coincidences[j]
                if not primes:
                    no_coincidence_counterexamples.append((curve["lmfdb_label"], j))
                bad_primes = [p for p in primes if p not in (2, 3)]
                if bad_primes:
                    bad_prime_counterexamples.append((curve["lmfdb_label"], j, bad_primes))

    print("Input file: {}".format(input_path))
    print("Read curves: {}".format(total_curves))
    print()

    if no_coincidence_counterexamples:
        print("Claim 1 falsified: there is E, j with C_E,j = 0 but no coincidence prime.")
        for item in no_coincidence_counterexamples:
            print(item)
    else:
        print("Claim 1 verified on this processed dataset: if C_E,j = 0, then there is some coincidence prime.")
    print()

    if bad_prime_counterexamples:
        print("Claim 2 falsified: not every coincidence prime is 2 or 3.")
        for item in bad_prime_counterexamples:
            print(item)
    else:
        print("Claim 2 verified on this processed dataset: every coincidence prime is 2 or 3.")
    print()

    print("Curves with a coincidence: {}".format(total_curves - curves_by_number[0]))
    for p in sorted(curves_by_prime):
        print("Curves with a {}-coincidence: {}".format(p, curves_by_prime[p]))
    print("Curves with multiple primitive coincidences: {}".format(
        sum(count for n, count in curves_by_number.items() if n > 1)))
    for n in sorted(curves_by_number):
        print("Curves with exactly {} primitive coincidence(s): {}".format(n, curves_by_number[n]))
    print("Primitive coincidences: {}".format(sum(primitive_by_prime.values())))
    for p in sorted(primitive_by_prime):
        print("Primitive {}-coincidences: {}".format(p, primitive_by_prime[p]))


if __name__ == "__main__":
    main()
