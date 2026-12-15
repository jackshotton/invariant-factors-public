# Code

This folder contains the computational scripts used in the project on adelic
images of Galois representations attached to elliptic curves and the constant
$C_{E,j}$ that arises in the study of their invariant factors.

Paper: `[arXiv link to be added]`

Authors: Alexander Milner and Jack Shotton 

The second author used GPT-5.4 in OpenAI Codex to generate initial versions of `verifications.py`,
`table4_level8_kernel_check.sage`, `x27h_factorisation.sage` (and this README),
for refactoring, and for performance improvements. Claude Opus 5.5 was used to update
the scripts to run under Sage 10.9 and to write `examples.sage`.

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
  $\ker(\mathrm{im}(\rho_{E,8}) \to \mathrm{GL}_2(\mathbb{Z}/4\mathbb{Z}))$
  is contained in $\mathrm{SL}_2(\mathbb{Z}/8\mathbb{Z})$.

- `x27h_factorisation.sage`
  Verifies the factorisation of the universal cubic attached to `X27h`, first
  over $\mathbb{Q}(t)$ and then over $\mathbb{Q}(i)(t)$.

- `examples.sage`
  Verifies the examples in Section 4.2.

## Data

The commands below assume that external data files are in `data/`. These are not
intended to be committed to a public repository.

In particular:

- `process_curvedata.py` expects one or more LMFDB elliptic-curve CSV exports (see the file for       
  fields it expects to be present).
- `table4_level8_kernel_check.sage` expects the Rouse--Zureick-Brown
  `gl2finedata` file, obtainable from:
  `https://users.wfu.edu/rouseja/2adic/gl2finedata.gz`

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
