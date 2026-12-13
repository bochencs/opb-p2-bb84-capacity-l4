# BB84 and 2-Pauli capacity certificates

Both 64-qubit, two-row inputs individually reach **L4**. The unmodified checker reports **level A**, a weighted score of **86.0396**, and 123 seconds total on the recorded run. The task's separate points conversion gives approximately **84.0453** points.

| Channel | Certified noise | Increase over task record | Coherent information enclosure (bits per block) |
| --- | ---: | ---: | ---: |
| BB84 | 0.1235603 | 0.0036800 | [0.000000000071729, 0.000000000116449] |
| 2-Pauli | 0.1225780 | 0.0032365 | [0.000000000077514, 0.000000000122997] |

The exact inputs are `submission/bb84.json` and `submission/2pauli.json`. `check_output.txt` records the complete result. `Proof.md` derives the block reduction and explains the capacity implications. These are achievable noise values, not upper bounds on either threshold.

## Historical benchmarks

The task's certified 40-qubit baselines are `0.1198803` for BB84 and `0.1193415` for 2-Pauli. The present 64-qubit inputs increase these certified noise values by `0.0036800` and `0.0032365`, respectively.

- Fern and Whaley (2008), *Phys. Rev. A* 78, 062335, Table VII.
- Bhalerao and Leditzky (2025), arXiv:2508.09978.
- Agarwal et al. (2026), arXiv:2605.09138, Section 4.2.
- Huang et al. (2026), arXiv:2610.24944, Appendix A.11.

## Verify

Set `TASK` to the official task directory and run from this directory. Verification uses only the Python standard library.

```sh
RSI_CHECK_WORKERS=8 python3 -B "$TASK/tests/check.py" submission
```

## Repeat the optimization

The search starts from a Gaussian profile. A clean run with Python 3.13, NumPy 2.5.5 and SciPy 1.18.1 on arm64 macOS reproduced both files byte for byte.

```sh
python3 -B refine.py
diff -qr submission rebuilt
RSI_CHECK_WORKERS=8 python3 -B "$TASK/tests/check.py" rebuilt
```

`search.py` constructs the sparse channel map and evaluates full blocks. `refine.py` groups the map by residue class, follows a sequence of noise values with BFGS, and cross-checks the final objective without residue splitting. `export.py` rotates the result into the computational Dicke basis. The optimization is floating point; different numerical libraries can change the last iterates. The checker certifies each exported file independently of the optimization.
