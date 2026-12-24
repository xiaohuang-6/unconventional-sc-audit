# Verification Log — PC-001895

- Compressed 6 clean source artifacts (`problem.json`, `solve.py`, `results_0.json`–`results_3.json`) into `data/` using deterministic `gzip -9 -n` (`mtime = 0`) and recorded SHA-256 digests in `data/manifest.json`.
- Excluded internal batch-scheduler scripts (`run.sbatch`), empty sentinel files (`spin`), stage markers (`stage.txt`), and internal logs.
- Audited the `solve.py` hopping matrix construction and confirmed `B = B + B.T` gives effective amplitudes `tx = 1.0`, `ty = 1.0` (`2 * 0.5`), and `tp in {0.0, -0.25}`, matching the closed-form dispersion to `<= 9.437e-16`.
- Proved and verified on the full Hilbert space the exact $\mathrm{SU}(2)$ spin-singlet PDM trace identity $\sum_{0 \le i \le k < L} O_{ik}^\dagger O_{ik} = \frac{m(m+1)}{2}\mathbf{1} - \frac{1}{2}\mathbf{S}^2$ (`4.441e-16` for $m=2$, `dim=225`; `8.882e-16` for $m=3$, `dim=400`).
- Built `verify.py` (Python stdlib + `numpy`, no `scipy`) to independently re-diagonalize all 128 distinct $(m, t', U)$ Hamiltonians and check all 1,024 thermal records (`max_dE = 3.797e-14`, `max_dTr = 7.905e-14`, `max_dw = 8.857e-14`), plus 12/12 fail-closed tamper tests.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256: `e5f93d6a11963acd64924f9df835eeb4a6a65f61975ced398b31bb2726e0f840`).
- Verified all 4 citations (Boeri et al. 2022, Schmid et al. 2023, Cui et al. 2025, Yang 1962) against web metadata.
