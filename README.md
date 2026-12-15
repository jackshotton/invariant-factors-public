# Code

This folder contains the computational scripts used in the project on adelic
images of Galois representations attached to elliptic curves and the constant
$C_{E,j}$ that arises in the study of their invariant factors.

Paper: [arXiv:2604.21601](https://arxiv.org/abs/2604.21601)

Authors: Alexander Milner and Jack Shotton 

The second author used GPT-5.4 in OpenAI Codex to generate initial versions of `verifications.py`,
`table4_level8_kernel_check.sage`, `x27h_factorisation.sage` (and this README),
for refactoring, and for performance improvements. Claude Opus 5.5 was used to update
the scripts to run under Sage 10.9, and to write `examples.sage`, the counts in
`verifications.py`, and the discriminant and CM checks in `x27h_factorisation.sage`.

## Overview

- `process_curvedata.py`
  Reads LMFDB elliptic-curve CSV exports, computes the quantities $C_{E,j}$,
  identifies primitive coincidence pairs $[j,p]$, and writes one processed
  record per line to a text file or to `stdout`.

- `verifications.py`
  Reads the processed output from `process_curvedata.py` and checks two basic
  claims:
  1. If $C_{E,j} = 0$, then there is some coincidence prime.
  2. If $C_{E,j} = 0$, then every coincidence prime is $2$ or $3$.

  It also counts the curves with a coincidence, and the primitive coincidences.

- `table4_level8_kernel_check.sage`
  Verifies, for the relevant level-8 Rouse--Zureick-Brown families from Table 4
  of Gonzalez-Jimenez--Lozano-Robledo, whether
  $\ker(\mathrm{im}(\rho_{E,8}) \to \mathrm{GL}_2(\mathbb{Z}/4\mathbb{Z}))$
  is contained in $\mathrm{SL}_2(\mathbb{Z}/8\mathbb{Z})$.

- `x27h_factorisation.sage`
  Verifies the factorisation of the universal cubic attached to `X27h`, first
  over $\mathbb{Q}(t)$ and then over $\mathbb{Q}(i)(t)$. Also verifies the
  discriminant of the family, and finds the $t$ giving curves with CM.

- `examples.sage`
  Verifies the examples in Section 4.2.

## Data

The commands below assume that external data files are in `data/`. These are not
intended to be committed to a public repository.

In particular:

- `process_curvedata.py` expects one or more LMFDB elliptic-curve CSV exports (see
  below).
- `table4_level8_kernel_check.sage` expects the Rouse--Zureick-Brown
  `gl2finedata` file, obtainable from:
  `https://users.wfu.edu/rouseja/2adic/gl2finedata.gz`

### Downloading the elliptic curve data

The CSV files are downloaded by hand from the beta version of the LMFDB:

1. Go to <https://beta.lmfdb.org/EllipticCurve/Q/> and search for elliptic curves with
   "Complex multiplication" set to "no potential CM" and "Adelic index" set to `3-`
   (that is, at least 3; the non-CM curves of adelic index 2 are the Serre curves,
   which do not need to be checked).
2. Choose the columns to display. The script requires exactly the following columns,
   in this order (which is the order in which the LMFDB displays them):

   | LMFDB column | Name in CSV file |
   | --- | --- |
   | Label | `lmfdb_label` |
   | Conductor | `conductor` |
   | Discriminant | `disc` |
   | Nonmax $\ell$ | `nonmax_primes` |
   | $\ell$-adic images | `elladic_images` |
   | mod-$\ell$ images | `modell_images` |
   | Adelic level | `adelic_level` |
   | Adelic index | `adelic_index` |
   | Adelic genus | `adelic_genus` |
   | Weierstrass coefficients | `ainvs` |
   | mod-$m$ images | `modm_images` |

   The other columns, including those displayed by default, must be deselected.
3. Download all the results as CSV.

The search can be split into several files, for example by restricting the range of
conductors, as `process_curvedata.py` accepts more than one CSV file. The data used in
the paper were downloaded on 17 April 2026, and contain 1,593,332 curves.

## Typical Usage

Run these from the folder containing the scripts:

```bash
mkdir -p processed_data
python process_curvedata.py data/<lmfdb-export>.csv > processed_data/curve_coincidences.txt
python verifications.py processed_data/curve_coincidences.txt
sage table4_level8_kernel_check.sage data/gl2finedata
sage x27h_factorisation.sage
sage examples.sage
```

Here `python` must be the Python of a Sage installation, for example that of an
activated conda environment containing Sage. With some installations of Sage
this is instead run as `sage -python` or `sage --python`; these options are not
available in the conda-forge version of Sage 10.9.

The scripts were tested with SageMath 10.9.
