# PC-001895: Exact SU(2) Pair-Density-Matrix Trace Identity, Hopping Audit, and Full 1,024-Record Verification on a 6-Site Hubbard Ladder

Partial, machine-verified model-level diagnostic contribution to Physics Commons problem **`PC-001895`** (*Unbiased non-perturbative first-principles prediction of unconventional superconductivity*).

## Summary of Verified Results

1. **Exact hopping-convention audit & closed-form single-particle dispersion:**
   - Symmetrization (`B = B + B.T`) in `solve.py` yields undirected hopping amplitudes $t_x = 1.0$ (legs), **$t_y = 2 \times 0.5 = 1.0$** (rungs, doubled by symmetrization), and $t' \in \{0, -0.25\}$ (both diagonals of every plaquette).
   - Closed-form dispersion $\varepsilon(k_x, k_y) = -2\cos k_x - \cos k_y - 2t'\cos k_x \cos k_y$ matches numerical eigenvalues to `8.882e-16` ($t'=0$) and `9.437e-16` ($t'=-0.25$).
2. **Exact $\mathrm{SU}(2)$ spin-singlet pair-density-matrix trace identity:**
   - On any $L$-site lattice at balanced filling $N_\uparrow = N_\downarrow = m$ ($S_z = 0$), $\sum_{0 \le i \le k < L} O_{ik}^\dagger O_{ik} = \frac{m(m+1)}{2}\,\mathbf{1} - \frac{1}{2}\,\mathbf{S}^2$, yielding exact thermal bounds $\frac{m}{2} \le \mathrm{Tr}(\rho_{\mathrm{pair}}) \le \frac{m(m+1)}{2}$ and an exact spin thermometer $\langle\mathbf{S}^2\rangle = m(m+1) - 2\,\mathrm{Tr}(\rho_{\mathrm{pair}})$.
   - Verified on the full Hilbert space to `4.441e-16` ($m=2$, $\dim=225$) and `8.882e-16` ($m=3$, $\dim=400$).
3. **Complete independent ED verification of all 1,024 thermal records (`results_0.json.gz`–`results_3.json.gz`):**
   - Verified all 6 SHA-256 digests in `data/manifest.json` and re-diagonalized all 128 distinct $(m, t', U)$ Hamiltonians across all 8 temperatures $T \in [0.03, 1.0]$ (`max_dE = 3.797e-14`, `max_dTr = 7.905e-14`, `max_dw = 8.857e-14`).
   - Doped ladder ($N=4$): $S=0$ throughout at $T=0.03$; $\lambda_1$ exceeds `1.0` in `37/256` samples ($t'=0$, peak `1.016976`) and `52/256` samples ($t'=-0.25$, peak `1.026799`).
   - Half-filled ladder ($N=6$): $\lambda_1 \le 1.000000$ in all `512/512` samples; exact trace thermometer exposes the $S=0/1$ crossover at $U \in [0, 4.645]$ ($t'=0$) and $[0, 5.419]$ ($t'=-0.25$) into a rung-singlet-dominated $S=0$ regime.
   - **Scope limit:** This short-cluster single-orbital model audit does **not** perform *ab initio* downfolding or predict thermodynamic-limit pairing symmetry or $T_c$.

## Reproduction

Requires Python 3 and `numpy` (no `scipy` needed):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `e5f93d6a11963acd64924f9df835eeb4a6a65f61975ced398b31bb2726e0f840`

## Repository Contents

- `proof.md` — full derivation, hopping audit, exact $\mathrm{SU}(2)$ trace proof, 1,024-record audit table, limitations, and verified references
- `verify.py` / `verify.sh` — independent ED verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
