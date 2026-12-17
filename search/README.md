# The search modulo 2

This folder documents how the rank-313 scheme over GF(2) (`../7x7x9_m313_Z2.json`) was found.
It is a randomised GPU search: the files here show what was run, but running it again is not
guaranteed to return the same scheme. The result itself can be checked directly, from the repository root:

```
python3 verify.py 7x7x9_m313_Z2.json --mod 2
```

## Files

| File | Content |
|---|---|
| `7x7x9_m314_Z2_start.txt` | The starting scheme: the public rank-314 scheme by Merlijn S. Witteveen reduced modulo 2, in the text format read by FlipGraphGPU |
| `patch_ckpt.py` | A patch for [FlipGraphGPU](https://github.com/dronperminov/FlipGraphGPU) at commit `ca8ac1c0` that adds checkpoint and restart options. It does not change the search itself |

FlipGraphGPU is by A. Perminov and is not included here. `patch_ckpt.py` does not reproduce its source: it
locates each edit by line number in the pinned files, writes out only the inserted or modified lines, and checks the SHA-256 of the files before and after
patching.

## What was run

Build, on Linux (the `sed` lines use GNU sed), from a clean copy of FlipGraphGPU at commit `ca8ac1c0`:

```
sed -i 's/^#pragma once$/#pragma once\n#include <cstdint>/' src/config.cuh
sed -i '/^#define SCHEME_INTEGER$/d' src/config.cuh          # GF(2) build
python3 patch_ckpt.py .
make flip-graph
```

Run, restarted several times from the last checkpoint:

```
./flip_graph -n1 7 -n2 7 -n3 9 --schemes 16384 --block-size 128 \
    --reduce-probability 1 --resize-probability 0 --plus-iterations 1000 \
    --input-path 7x7x9_m314_Z2_start.txt --seed 861000 --path OUT \
    --dump-path pop.txt --dump-period 2 --dump-count 2048
```

Each restart read `pop.txt` (the 2,048 schemes of lowest rank at the last checkpoint) with
`--input-path`, used the next seed (861001, 861002, ...) and passed the cumulative iteration count
and elapsed time with `--start-iteration` and `--start-elapsed` (these two only label the log and the checkpoint metadata). The other settings were the defaults of the tool (expand probability 0.01).

The rank-313 scheme appeared at cumulative iteration 177, in the run with seed 861006, on
11 December 2026. The checkpoint that run started from was not kept, so that run cannot be replayed exactly.
