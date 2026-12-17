# A rank-313 scheme for 7×7×9 matrix multiplication over Q

This repository contains an explicit bilinear scheme that multiplies a 7×7 matrix by a 7×9 matrix
with **313 multiplications**, using rational coefficients. As usual, only the products of two linear
combinations of matrix entries are counted; additions and multiplications by constants are not.

The best scheme listed for this format in the public catalogues we checked on 17 December 2026
has 314 multiplications (see [Context](#context)). To the best of our knowledge a scheme with 313
multiplications over Q is new. We cannot rule out unpublished results.

## The result

| | |
|---|---|
| Format | ⟨7,7,9⟩ (and, by symmetry, ⟨7,9,7⟩ and ⟨9,7,7⟩) |
| Rank | 313 |
| Coefficients | integers and fractions with denominator 3 or 9, i.e. the ring Z[1/3] |
| Nonzero coefficients | 9,923, of which 852 are not integers |
| Products with a non-integer coefficient | 41 of 313 |
| Products that cannot be made integral by rescaling their three factors (by constants with product 1) | 38 of 313 |
| Largest coefficient in absolute value | 12 |
| Best rank previously listed over Q | 314 |

The scheme is valid over any ring in which 3 is invertible: Q, R, C,
and Z/m for every m not divisible by 3. It is not defined in characteristic 3.

What this is **not**:

- It is not an integer scheme. The best listed rank over Z, including with coefficients in {−1, 0, 1},
  is still 314.
- It is not a new result modulo 2. A rank-313 scheme for 7×7×9 over GF(2) was already public
  (A. Perminov, FastMatrixMultiplication, commit `30ca877f`, 26 November 2025,
  `schemes/results/improved_Z2/7x7x9_m313_Z2.json`). That scheme has no lift modulo 4, so it is not the
  reduction of an integer scheme or of a rational scheme with odd denominators; ours was lifted from a
  different scheme modulo 2, not equivalent to it
  (see [Perminov's GF(2) scheme does not lift modulo 4](#perminovs-gf2-scheme-does-not-lift-modulo-4)).
- It is not a combination of schemes for smaller formats. The best such combination we found in the
  catalogues (a 2×2×2 block recombination of smaller schemes, listed by the Lille catalogue and by
  MatMulCatalog) has rank 315 over Q. The scheme here comes from a search modulo 2 followed by lifting.
- It is not a claim of optimality. We do not know whether 312 is possible.
- It is not a claim about the number of additions, running time or numerical stability.

## Files

| File | Content |
|---|---|
| `7x7x9_m313_Q.json` | The scheme, in the JSON format of the FastMatrixMultiplication catalogue |
| `verify.py` | A standalone exact verifier (Python standard library only) |
| `7x7x9_m313_Z2.json` | The rank-313 scheme over GF(2) from which the rational scheme was lifted |
| `lift/` | The code that lifts the GF(2) scheme to the rational one (see [How to reproduce](#how-to-reproduce)) |
| `search/` | The settings and the patch used for the search modulo 2 (see [`search/README.md`](search/README.md)) |
| `certificates/` | A certificate that Perminov's rank-313 GF(2) scheme does not lift modulo 4 |
| `SHA256SUMS` | Checksums of the data and code files |
| `LICENSE` | Apache License 2.0 |

## How to verify

```
python3 verify.py 7x7x9_m313_Q.json
```

Expected output, after a few seconds:

```
rank 313 format (7, 7, 9) equations 194481 violated 0
10 random products correct
readable formulas match the coefficients
```

The verifier does three things, in exact rational arithmetic:

1. It checks all 194,481 Brent equations, which hold if and only if the scheme computes the matrix
   product for all inputs.
2. It multiplies ten random pairs of integer matrices with the 313 products and compares the result
   with the ordinary product.
3. It reads the formulas written out in the file (`multiplications` and `elements`) and checks that they
   state exactly the coefficients that were verified.

The scheme over GF(2) can be checked in the same way (this file has no readable formulas, so only the
first two checks apply):

```
python3 verify.py 7x7x9_m313_Z2.json --mod 2
```

The verifier needs Python 3.8 or later. Its exit status is 0 only if every check passes.

The file `7x7x9_m313_Q.json` was also loaded and validated with `Scheme.load` and `FractionalScheme.load` from the
FastMatrixMultiplication repository, using its code as of 15 December 2026.

## Perminov's GF(2) scheme does not lift modulo 4

A scheme modulo 2 can be the reduction of a rational scheme with odd denominators (in particular of an
integer scheme) only if it first lifts to a scheme modulo 4. For a scheme S over GF(2) with entries 0 and 1,
the lifts S + 2X are the solutions of one linear system J x = b over GF(2). If a set of its equations adds up
to 0 = 1, the system has no solution and S does not lift modulo 4.

`certificates/perminov_7x7x9_m313_Z2_mod4.txt` lists 5,850 such equations for Perminov's published scheme.
That scheme is no longer in the master branch of FastMatrixMultiplication (the file was moved to
`schemes/results/Z2/` on 5 February 2026 and the GF(2) schemes were removed on 29 March 2026, UTC), but it
is in the repository history:

https://github.com/dronperminov/FastMatrixMultiplication/blob/30ca877f/schemes/results/improved_Z2/7x7x9_m313_Z2.json

(sha256 `319d96e58d7cea1117947f028fc5ab330b94e36ef6baa5a8b01523698e4037bf`). To check the certificate,
download that file, save it as `7x7x9_m313_Z2_perminov.json` and run:

```
python3 verify.py 7x7x9_m313_Z2_perminov.json --mod 2
python3 verify.py 7x7x9_m313_Z2_perminov.json --cert certificates/perminov_7x7x9_m313_Z2_mod4.txt
```

The first command checks that the file is a scheme of rank 313 modulo 2. The second checks the certificate;
its expected output is `... nonzero coefficients in the sum 0 right-hand side 1 -> valid: no lift modulo 4`.
So the published GF(2) scheme is not the reduction of any scheme over Z, or over Q with odd denominators.
The same holds for every scheme equivalent to it under the symmetries of the format (changes of basis,
permutations of the products, and the transposition symmetry of the format), because every
invertible matrix over GF(2) is the reduction of an invertible matrix modulo 4. This is not a defect of that
scheme: schemes over GF(2) often do not lift.

The scheme in this repository was lifted from a different GF(2) scheme, `7x7x9_m313_Z2.json`, found by a
separate search (see `search/`). The two have no product in common, and they are not equivalent: among the
313 left factors, read as 7×7 matrices over GF(2), 172 have rank one in our scheme and 146 in Perminov's,
and the symmetries preserve these ranks.

## How to reproduce

The path from the scheme over GF(2) to the rational scheme is deterministic and can be re-run:

```
lift/reproduce.sh WORKDIR
```

This compiles `lift/mod8.c` and `lift/hensel.c`, lifts `7x7x9_m313_Z2.json` to a scheme valid modulo 8
and then up to modulo 2^11, reconstructs the fractions, verifies the result and compares it with
`7x7x9_m313_Q.json`. It needs Linux on x86-64 with AVX2, gcc 11 or later with OpenMP, Python 3 with numpy
and the [M4RI](https://github.com/malb/m4ri) library, release 20240729 (tag `release-20240729`) or later (not included); about
20 GB of RAM and about 35 minutes on 16 threads. The script stops with an error if an intermediate result
differs from the expected one. The raw output has sha256
`291f12d53b6b4b233e53667cf7e2e05fd87d3e618304a92ac7ad03ee552f427e`; `7x7x9_m313_Q.json` is the same scheme
with the readable fields of the catalogue format added.

The search modulo 2 that produced `7x7x9_m313_Z2.json` is a randomised GPU search. Its settings and
the patch we applied to the search tool are in [`search/`](search/README.md), but running it again is not
guaranteed to return the same scheme.

## File format

`n` is the format `[7, 7, 9]` and `m` the rank. `u`, `v`, `w` have one row per product `r`:

- `u[r][i*7 + j]` is the coefficient of `a[i][j]` in the left factor,
- `v[r][j*9 + k]` is the coefficient of `b[j][k]` in the right factor,
- `w[r][k*7 + i]` is the coefficient of product `r` in the output entry `c[i][k]`.

Entries are integers or strings `"p/q"`. The fields `multiplications` and `elements` give the same
scheme in readable form, and `z2` and `complexity` follow the catalogue format. The verifier checks
`n`, `m`, `u`, `v` and `w`, and also checks `multiplications` and `elements` against them when
present.

## How it was obtained

1. **Starting point.** The public rank-314 scheme for 7×7×9 with coefficients in {−1, 0, 1} by
   Merlijn S. Witteveen ([MerlijnW70/fmm-schemes](https://github.com/MerlijnW70/fmm-schemes)), as distributed in
   FastMatrixMultiplication (`schemes/known/MerlijnW70_fmm_schemes/7x7x9_m314_ZT.json`, as of commit `17eeaf7e`),
   reduced modulo 2.
2. **Search modulo 2.** A flip-graph search over GF(2) with
   [FlipGraphGPU](https://github.com/dronperminov/FlipGraphGPU) by A. Perminov (commit `ca8ac1c0`,
   built for GF(2), with a small patch that adds checkpoint and restart). The run used 16,384 schemes
   in parallel, reduce probability 1 and `--plus-iterations 1000`; at every restart the 2,048 lowest-rank
   schemes were reloaded. A scheme of rank 313 modulo 2 appeared on 11 December 2026. None of its 313
   products coincides with a product of the rank-313 scheme over GF(2) mentioned above.
3. **Lifting.** The scheme modulo 2 was lifted 2-adically. The correction modulo 4 is a solution of a
   linear system with 1,277 free variables. In our runs the solution with all free variables set to zero did
   not extend to modulo 8, and neither did two random ones. Solving the conditions modulo 4 and modulo 8
   jointly (`lift/mod8.c`) gives a scheme valid modulo 8; modulo 4 it differs from the solution with all
   free variables zero in the value of a single free variable. From modulo 8 on there is one linear system
   per step, up to modulo 2^11 = 2048, with all Brent equations holding at every level. These steps and the
   reconstruction are in `lift/hensel.c`, our implementation of the algorithm of the `BinaryLifter` of
   [ternary_flip_graph](https://github.com/dronperminov/ternary_flip_graph) by A. Perminov (commit `1ab814b3`):
   free variables set to zero, plus the constraints of that lifter that keep reconstructible coefficients
   reconstructible. In this run the constraints take effect only at the last step, from 2^10 to 2^11, where
   they fix 54,773 of the 54,775 coefficients. We did not run the original `BinaryLifter` program on this scheme.
4. **Rational reconstruction.** Each coefficient modulo M was matched to a fraction with numerator and
   denominator at most ⌊√(M/2)⌋ in absolute value (32 for M = 2048). In this run M = 2048 is the first
   modulus at which the reconstructed fractions form a valid scheme. The denominators that appear are 1, 3 and 9.
5. **Exact check.** The resulting rational scheme satisfies all Brent equations exactly. This last step is
   the proof: it does not depend on how the scheme was found.

Obtained with Discovery Wells, [Paradigma](https://paradigma.inc)'s bespoke system for
autonomous discovery. The full research graph (the mathematics, failed routes, controls, and checks)
is on [Flywheel](https://flywheel.paradigma.inc/g/5869db46-6c69-454f-a725-3d14efd1ef2d).

## Context

Catalogues consulted on 17 December 2026, all listing 314 as the best rank for 7×7×9 over Q:

- [FastMatrixMultiplication](https://github.com/dronperminov/FastMatrixMultiplication) (A. Perminov)
- [FMM catalogue, University of Lille](https://fmm.univ-lille.fr) (A. Sedoglavic): 314 in the index and in
  the machine-readable digest; the page of the format still showed a construction of rank 315
- [MatMulCatalog](https://www.solven.eu/matmulcatalog/) (solven-eu)

For reference, rank 313 for ⟨7,7,9⟩ gives the bound ω ≤ 3·log 313 / log 441 ≈ 2.8311
(2.8327 for rank 314). This does not improve the best known bounds on the exponent of matrix multiplication.

## Credits

This result builds directly on the rank-314 scheme by Merlijn S. Witteveen (*New fast matrix multiplication
schemes*, version 1.3, 2026, [doi:10.5281/zenodo.22943995](https://doi.org/10.5281/zenodo.22943995)) and on the FlipGraphGPU
search tool by A. Perminov. The lifting code follows the `BinaryLifter` of ternary_flip_graph, also by
A. Perminov. The rank-313 scheme over GF(2) by A. Perminov is the closest earlier result.
The flip-graph method is due to M. Kauers and J. Moosbauer (Flip graphs for matrix multiplication,
ISSAC 2023, [arXiv:2212.01175](https://arxiv.org/abs/2212.01175)). Lifting schemes found modulo 2 by Hensel
lifting and rational reconstruction is established practice in this area; we do not claim the method as new.
The public catalogues listed above are our reference for the state of the art.

## Licence

Except as noted below, the contents of this repository are released by Paradigma under the
[Apache License 2.0](LICENSE).

`lift/hensel.c` is adapted from the `BinaryLifter` of ternary_flip_graph (Copyright (c) 2025 Andrew Perminov),
which is distributed under the MIT License; the notice is reproduced at the top of that file.

The two scheme files and `search/7x7x9_m314_Z2_start.txt` are derived from the rank-314 scheme by
Merlijn S. Witteveen (Copyright 2026 Merlijn S. Witteveen), which is licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); that licence continues to apply to them.
Changes: reduction modulo 2, flip-graph search and lifting, as described above.

M4RI (GPL-2.0-or-later) and FlipGraphGPU are not included in this repository. `search/patch_ckpt.py`
contains only the lines we added to FlipGraphGPU, not its source. The programs built by `lift/reproduce.sh`
link against M4RI.

## Contact

Paradigma. Maintained by [alemorosini](https://github.com/alemorosini).
For questions or corrections, please open an issue in this repository.
