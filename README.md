# Code

This folder contains the computational scripts used in the project on adelic
images of Galois representations attached to elliptic curves and the constant
$C_{E,j}$ that arises in the study of their invariant factors.

Paper: `[arXiv link to be added]`

Authors: Alexander Milner and Jack Shotton 

The second author used GPT-5.4 in OpenAI Codex to generate initial versions of `verification.py`, 
`table4_level8_kernel_check.sage`, `x27h_factorisation.sage` (and this README),
for refactoring, and for performance improvements.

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

- `table4_level8_kernel_check.sage`
  Verifies, for the relevant level-8 Rouse--Zureick-Brown families from Table 4
  of Gonzalez-Jimenez--Lozano-Robledo, whether
  $\ker(\operatorname{im}(\rho_{E,8}) \to \mathrm{GL}_2(\mathbb{Z}/4\mathbb{Z}))$
  is contained in $\mathrm{SL}_2(\mathbb{Z}/8\mathbb{Z})$.

- `x27h_factorisation.sage`
  Verifies the factorisation of the universal cubic attached to `X27h`, first
  over $\mathbb{Q}(t)$ and then over $\mathbb{Q}(i)(t)$.

## Data

The code expects external data files in `code/data/`. These are not intended to
be committed to a public repository.

In particular:

- `process_curvedata.py` expects one or more LMFDB elliptic-curve CSV exports (see the file for       
  fields it expects to be present).
- `table4_level8_kernel_check.sage` expects the Rouse--Zureick-Brown
  `gl2finedata` file, obtainable from:
  `https://users.wfu.edu/rouseja/2adic/gl2finedata.gz`

## Typical Usage

```bash
sage -python process_curvedata.py data/<lmfdb-export>.csv > processed_data/curve_coincidences.txt
sage -python verifications.py processed_data/curve_coincidences.txt
sage table4_level8_kernel_check.sage
sage x27h_factorisation.sage
```
