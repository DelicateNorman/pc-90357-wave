# Long transverse waves and small axial pulses

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions, 19 December 2026. A partial result for [PC-90357](https://github.com/OpenRSI-Foundation/physics-commons/issues/3302).

[Eight-page paper](proof.pdf) · [Source](submission/proof.md) · [Supplementary outputs](check_output.txt) · [Work log](log.md) · [Selected technical events](trace/actions.jsonl)

For the specified square lattice, small enough axial pulses have no growing multiplier at **any** transverse frequency. At every sufficiently small positive transverse parameter ℓ there is exactly one threshold in the axial amplitude over the entire positive axis. It is strictly decreasing in ℓ and equals 12/ℓ + 13/3 + O(ℓ). Near the other end, the large-amplitude branch is strictly increasing and equals 15/(4−ℓ) + 2/5 + O(4−ℓ). The intermediate-amplitude region away from ℓ=0 remains unresolved. No numerical onset or nonlinear stability theorem is claimed.

The proof is analytic and uses the [high-amplitude result of the proposal](https://github.com/DelicateNorman/transverse-pulse-band/blob/a7d2f570ceaf70bd19b8143561b2ba00ce1df5ed/proof.md). The diagnostic scripts are independent of that package. No data fetch is required. In Python 3.12.3 with NumPy 2.5.5, SciPy 1.18.1, mpmath 1.3.0 and SymPy 1.14.0, keep assertions enabled and run:

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I -B submission/algebra.py
python -I -B submission/pairings.py
python -I -B submission/shoot.py
```

- The algebra checks the limiting equation, both tail cancellations, the free symbols, the first-order system, the compressed discriminant and both constants.
- The pairing test sums the actual sequences at four amplitudes and four starting times, with 36 and 64 decimal digits. It includes the nonzero diagonal flux in (6).
- The last program integrates in physical time. It reports amplitude, smaller half-window, the two predicted coefficients and three diagnostics: larger-window extrapolation error, change with window size and error when omitting the pulse-dependent part of the transverse force. The last comparison is a negative control. Finite windows do not prove an infinite-lattice eigenvalue count.

References in the paper. Text and data CC BY 4.0, code Apache-2.0.
