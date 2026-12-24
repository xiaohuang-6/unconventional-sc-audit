# PC-001895: Exact SU(2) Pair-Density-Matrix Trace Identity, Hopping Convention Audit, and Complete 1,024-Record Verification on a Periodic $3 \times 2$ Hubbard Ladder

## 1. Scope and Relationship to PC-001895

Physics Commons problem **`PC-001895`** (*Unbiased non-perturbative first-principles prediction of unconventional superconductivity*) asks for a computationally tractable, non-perturbative *ab initio* framework capable of predicting superconducting pairing symmetries and transition temperatures $T_c$ in realistic multi-orbital correlated solids directly from crystal structure and composition, without assuming a pairing glue or adjustable model parameters.

**What this partial result proves and verifies:**
This contribution does **not** solve `PC-001895`. It provides a self-contained, independently machine-verified **model-level diagnostic benchmark and exact algebraic audit** for the unbiased spin-singlet pair-density-matrix (PDM) method on a periodic $3 \times 2$ (6-site) single-orbital Hubbard ladder (`solve.py`), covering all **1,024** archived thermal exact-diagonalization (ED) records (`results_0.json.gz`–`results_3.json.gz`). Specifically, we establish:

1. **Exact hopping-convention audit & closed-form single-particle dispersion** (Section 2), showing explicitly that symmetrization `B = B + B.T` yields isotropic leg and rung hoppings $t_x = t_y = 1$ (since rung hopping `0.5` is visited in both directions) and diagonal hopping $t' \in \{0, -0.25\}$ across every plaquette diagonal.
2. **SU(2) spin-singlet PDM trace identity (known relation, reproduced for audit) & universal bounds** (Section 3), verifying that in every fixed-$N$ sector with $m = N/2$ (including balanced filling $N_\uparrow = N_\downarrow = m$), ($S_z = 0$) on any $L$-site lattice,
   $$\sum_{0 \le i \le k < L} O_{ik}^\dagger O_{ik} = \frac{m(m+1)}{2}\,\mathbf{1} - \frac{1}{2}\,\mathbf{S}^2,$$
   giving exact thermal bounds $\frac{m}{2} \le \mathrm{Tr}(\rho_{\mathrm{pair}}) \le \frac{m(m+1)}{2}$ and an exact linear spin thermometer $\langle \mathbf{S}^2 \rangle = m(m+1) - 2\,\mathrm{Tr}(\rho_{\mathrm{pair}})$.
3. **Full independent ED verification of all 1,024 records** (Section 4), matching $E_0$, $\mathrm{Tr}(\rho_{\mathrm{pair}})$, and all 21 sorted PDM eigenvalues to $< 10^{-13}$ (`max_dE = 3.797e-14`, `max_dTr = 7.905e-14`, `max_dw = 8.857e-14`), together with **12/12 fail-closed tamper tests**.
4. **Short-cluster pairing and spin-crossover diagnostics** (Section 5), documenting where the leading PDM eigenvalue exceeds the non-interacting ceiling $\lambda_1 = 1$ in the doped ladder ($N = 4$) and how the exact trace thermometer exposes the $S = 0/1$ crossover at half-filling ($N = 6$).

**What remains explicitly open:**
No first-principles downfolding (e.g. cRPA), no multi-orbital or electron–phonon coupling, no thermodynamic-limit extrapolation or off-diagonal long-range order (ODLRO) certificate, and no superconducting transition temperature $T_c$ or material-specific prediction are obtained here.

---

## 2. Hamiltonian and Hopping-Convention Audit

The cluster is a periodic $3 \times 2$ ladder with sites indexed by $i = 3r + c$ ($r \in \{0, 1\}$, $c \in \{0, 1, 2\}$). The single-orbital Hubbard Hamiltonian in the fixed balanced-filling sector $N_\uparrow = N_\downarrow = m \in \{2, 3\}$ ($N = 2m \in \{4, 6\}$, Hilbert-space dimensions $\binom{6}{2}^2 = 225$ and $\binom{6}{3}^2 = 400$) is
$$H = \sum_{\sigma \in \{\uparrow,\downarrow\}} \sum_{i,k=0}^{5} h_{ik}^{(1)}\, c_{i\sigma}^\dagger c_{k\sigma} + U \sum_{i=0}^{5} n_{i\uparrow} n_{i\downarrow}.$$

In `solve.py`, the single-particle matrix is constructed by looping over $i = 3r + c$ and adding directed terms $-t\, c_{i\sigma}^\dagger c_{k\sigma}$ for:
- Leg neighbor $k = 3r + (c + 1) \bmod 3$ with $t = 1.0$. On a 3-site periodic ring, no directed leg edge is visited in reverse, so symmetrization $h^{(1)} = B_{\text{raw}} + B_{\text{raw}}^T$ sets the undirected leg amplitude to **$t_x = 1.0$**.
- Rung neighbor $k = 3(1-r) + c$ with $t = 0.5$. Each undirected rung $\{(0,c),(1,c)\}$ is visited twice (from $r=0$ and from $r=1$), so symmetrization **doubles** it to **$t_y = 2 \times 0.5 = 1.0$**.
- Diagonal neighbor $k = 3(1-r) + (c + 1) \bmod 3$ with $t = t' \in \{0, -0.25\}$. Neither directed diagonal edge is visited in reverse, so symmetrization connects both diagonals of every plaquette with undirected amplitude **$t'$**.

Because the resulting graph is translation-invariant along the 3-site legs ($k_x \in \{0, \pm 2\pi/3\}$) and symmetric under rung exchange ($k_y \in \{0, \pi\}$), the exact single-particle eigenvalues are
$$\varepsilon(k_x, k_y) = -2\cos k_x - \cos k_y - 2t'\cos k_x \cos k_y.$$

Evaluating over the 6 momenta gives:

| $t'$ | Exact dispersion $\varepsilon(k_x, k_y)$ | Sorted spectrum | Max numeric error vs `h1` |
|---:|---|---|---:|
| `0.00` | $-2\cos k_x - \cos k_y$ | $\{-3, -1, 0, 0, 2, 2\}$ | `8.882e-16` |
| `-0.25` | $-2\cos k_x - \cos k_y + \frac{1}{2}\cos k_x \cos k_y$ | $\{-2.5, -1.5, -0.25, -0.25, 2.25, 2.25\}$ | `9.437e-16` |

At $U = 0$, this immediately gives the exact ground-state energies:
- $N = 4$ ($m = 2$): $E_0 = 2(-3 - 1) = -8.0$ ($t'=0$) and $E_0 = 2(-2.5 - 1.5) = -8.0$ ($t'=-0.25$), identically independent of $t'$.
- $N = 6$ ($m = 3$): $E_0 = 2(-3 - 1 + 0) = -8.0$ ($t'=0$) and $E_0 = 2(-2.5 - 1.5 - 0.25) = -8.5$ ($t'=-0.25$).

---

## 3. Exact $\mathrm{SU}(2)$ Spin-Singlet Pair-Density-Matrix Trace Identity

For all $L(L+1)/2$ unordered site pairs $0 \le i \le k < L$ (here $L = 6$, so $21$ pairs), `solve.py` defines the spin-singlet pair annihilation operators
$$O_{ik} = \frac{c_{i\uparrow} c_{k\downarrow} + c_{k\uparrow} c_{i\downarrow}}{\sqrt{2 + 2\delta_{ik}}},$$
where the relative plus sign follows from the tensor-product ordering `np.kron(A[i], A[k]) + np.kron(A[k], A[i])` and fermionic anticommutation ($c_{k\uparrow} c_{i\downarrow} = -c_{i\downarrow} c_{k\uparrow}$), so for $i < k$, $O_{ik} = (c_{i\uparrow}c_{k\downarrow} - c_{i\downarrow}c_{k\uparrow})/\sqrt{2}$, and for $i = k$, $O_{ii} = c_{i\uparrow}c_{i\downarrow}$.

For a thermal state $\rho_{\mathrm{th}} = Z^{-1} \sum_n e^{-\beta E_n} |n\rangle\langle n|$ (retaining weights $P_n > 10^{-13}$ in `solve.py`), the matrix $F$ has entries $F_{(ik),(n,\alpha)} = \sqrt{P_n}\,\langle \alpha | O_{ik} | n \rangle$, so the reduced pair density matrix (cf. Yang, 1962) is
$$\rho_{\mathrm{pair}} = F F^T, \qquad (\rho_{\mathrm{pair}})_{(ik),(jl)} = \mathrm{Tr}\!\left(\rho_{\mathrm{th}}\, O_{jl}^\dagger O_{ik}\right).$$

**Proposition (Known $\mathrm{SU}(2)$ spin-singlet trace identity and thermal spin thermometer).** *Note: This relation is a known consequence of the two-site singlet projector $\frac{1}{4} - \mathbf{s}_a \cdot \mathbf{s}_b$ and is equivalent to the standard $\mathbf{S}^2$ trace condition on the spin blocks of the 2-RDM (see, e.g., DePrince, `arXiv:2310.10746`, Eq. 16 and references therein). It holds in every fixed-$N$ sector with $m = N/2$ (not only at balanced filling $N_\uparrow = N_\downarrow = m$); the proof below is included solely to keep the diagnostic self-contained.*

*On any $L$-site lattice in the balanced sector $N_\uparrow = N_\downarrow = m$ ($S_z = 0$) — and more generally in any fixed-$N$ sector with $m = N/2$ —*
$$\sum_{0 \le i \le k < L} O_{ik}^\dagger O_{ik} = \frac{m(m+1)}{2}\,\mathbf{1} - \frac{1}{2}\,\mathbf{S}^2.$$

*Proof.* Symmetrizing over all ordered pairs $(i,k) \in \{0,\dots,L-1\}^2$ accounts for the factor $\delta_{ik}$ in the denominator:
$$\sum_{0 \le i \le k < L} O_{ik}^\dagger O_{ik} = \frac{1}{4}\sum_{i,k=0}^{L-1} \left(c_{k\downarrow}^\dagger c_{i\uparrow}^\dagger + c_{i\downarrow}^\dagger c_{k\uparrow}^\dagger\right)\left(c_{i\uparrow} c_{k\downarrow} + c_{k\uparrow} c_{i\downarrow}\right).$$
Expanding the four terms and relabeling $i \leftrightarrow k$ where needed yields
$$= \frac{1}{2}\sum_{i,k} n_{i\uparrow} n_{k\downarrow} + \frac{1}{2}\sum_{i,k} c_{k\downarrow}^\dagger c_{i\uparrow}^\dagger c_{k\uparrow} c_{i\downarrow}.$$
The first sum equals $N_\uparrow N_\downarrow = m^2$. For the second sum, using the canonical anticommutation relations and $S^+ = \sum_i c_{i\uparrow}^\dagger c_{i\downarrow}$, $S^- = \sum_k c_{k\downarrow}^\dagger c_{k\uparrow}$,
$$S^+ S^- = \sum_{i,k} c_{i\uparrow}^\dagger c_{i\downarrow} c_{k\downarrow}^\dagger c_{k\uparrow} = \sum_{i,k} c_{i\uparrow}^\dagger c_{k\uparrow}\!\left(\delta_{ik} - c_{k\downarrow}^\dagger c_{i\downarrow}\right) = N_\uparrow - \sum_{i,k} c_{k\downarrow}^\dagger c_{i\uparrow}^\dagger c_{k\uparrow} c_{i\downarrow}.$$
Since $S_z = \frac{1}{2}(N_\uparrow - N_\downarrow) = 0$, we have $\mathbf{S}^2 = S^+ S^- + S_z^2 - S_z = S^+ S^-$. Substituting back gives
$$\sum_{0 \le i \le k < L} O_{ik}^\dagger O_{ik} = \frac{m^2}{2} + \frac{m - \mathbf{S}^2}{2} = \frac{m(m+1)}{2}\,\mathbf{1} - \frac{1}{2}\,\mathbf{S}^2. \qquad \square$$

**Immediate consequences:**
1. **Universal thermal bounds:** Since $\mathbf{S}^2$ has eigenvalues $S(S+1)$ with $0 \le S \le m$,
   $$\frac{m}{2} \le \mathrm{Tr}(\rho_{\mathrm{pair}}) \le \frac{m(m+1)}{2},$$
   with the upper bound saturated if and only if the thermal state has pure singlet weight ($S = 0$).
2. **Exact spin thermometer:** $\langle \mathbf{S}^2 \rangle = m(m+1) - 2\,\mathrm{Tr}(\rho_{\mathrm{pair}})$.
3. **Positivity:** $\rho_{\mathrm{pair}} = F F^T \succeq 0$, so every eigenvalue satisfies $0 \le \lambda_\alpha \le \mathrm{Tr}(\rho_{\mathrm{pair}})$.
4. **Full-space matrix verification:** In `verify.py`, the operator identity holds to machine precision on both full sectors:
   - $m = 2$ ($\dim = 225$): max entrywise error `4.441e-16`.
   - $m = 3$ ($\dim = 400$): max entrywise error `8.882e-16`.

---

## 4. Complete 1,024-Record Verification Summary

All 6 source files (`problem.json`, `solve.py`, `results_0.json`–`results_3.json`) are stored losslessly in `data/` via deterministic `gzip -9 -n` (`mtime = 0`) with SHA-256 digests recorded in `data/manifest.json`. The parameter grid spans $U = \frac{12}{31}\,i_U$ ($i_U = 0,\dots,31$) and $T = 0.03 + \frac{0.97}{7}\,i_T$ ($i_T = 0,\dots,7$), giving $4 \times 32 \times 8 = 1{,}024$ records.

`verify.py` independently constructs and diagonalizes all 128 distinct $(m, t', U)$ Hamiltonians, evaluates the thermal PDM at all 8 temperatures, verifies the $\mathrm{SU}(2)$ spin-thermometer identity against $\langle\mathbf{S}^2\rangle$, and checks every stored field:
- **Records verified:** `1024/1024`
- **Maximum deviations:** `max_dE = 3.797e-14`, `max_dTr = 7.905e-14`, `max_dw = 8.857e-14`
- **Fail-closed tamper tests:** `12/12` rejected (`manifest_sha256`, `corrupted_eigenvalue`, `negative_eigenvalue`, `unsorted_eigenvalues`, `trace_mismatch`, `trace_above_su2_bound`, `altered_U`, `altered_T`, `altered_N`, `altered_tp`, `nonunit_leading`, `corrupted_E0`).

| File | $N$ ($m$) | $t'$ | $\max \lambda_1$ | Location $(U, T)$ | $\lambda_2$ at peak | $\#(\lambda_1 > 1)$ | $\mathrm{Tr}(\rho_{\mathrm{pair}})$ range | $T=0.03$ spin / pair diagnostic |
|---|---:|---:|---:|---|---:|---:|---|---|
| `results_0.json.gz` | 4 (2) | `0.00` | `1.016976` | `(6.1935, 0.03)` | `0.950631` | `37/256` | `[2.255818, 3.000000]` | $\max\langle\mathbf{S}^2\rangle = 0$; leg-dominated |
| `results_1.json.gz` | 4 (2) | `-0.25` | `1.026799` | `(7.7419, 0.03)` | `0.955263` | `52/256` | `[2.162928, 3.000000]` | $\max\langle\mathbf{S}^2\rangle = 0$; leg-dominated |
| `results_2.json.gz` | 6 (3) | `0.00` | `1.000000` | `(0.0000, 0.03)` | `1.000000` | `0/256` | `[4.879181, 5.999907]` | $\langle\mathbf{S}^2\rangle > 0.2$ for $U \in [0.000, 4.645]$ (13 pts); rung $>0.5$ for $U \in [5.032, 12.000]$ (19 pts) |
| `results_3.json.gz` | 6 (3) | `-0.25` | `1.000000` | `(0.0000, 0.03)` | `1.000000` | `0/256` | `[4.899471, 5.999870]` | $\langle\mathbf{S}^2\rangle > 0.2$ for $U \in [0.000, 5.419]$ (15 pts); rung $>0.5$ for $U \in [5.806, 12.000]$ (17 pts) |

---

## 5. Physical Diagnostics and Limitations

1. **Doped ladder ($N = 4$, $m = 2$):** The ground state remains a pure spin singlet ($\langle \mathbf{S}^2 \rangle = 0$, $\mathrm{Tr}(\rho_{\mathrm{pair}}) = 3.0$) across all $U \in [0, 12]$. At low temperature ($T \le 0.1686$), the leading PDM eigenvalue modestly exceeds the non-interacting ceiling $\lambda_1 = 1$ (reaching `1.016976` for $t'=0$ and `1.026799` for $t'=-0.25$), with dominant intra-leg pair weight ($\approx 0.91$–$0.95$ for $U \ge 6$). However, the spectral gap to the second eigenvalue is small ($\lambda_2 \approx 0.95$–$0.96$), and on a 6-site cluster this cannot be interpreted as ODLRO or $T_c$.
2. **Half-filled ladder ($N = 6$, $m = 3$):** $\lambda_1 \le 1.000000$ in all 512/512 records. At $U = 0, T = 0.03$, the two degenerate orbitals at $\varepsilon = 0$ ($t'=0$) or $-0.25$ ($t'=-0.25$) yield four $S_z = 0$ ground states (three singlets and one triplet), giving $\langle \mathbf{S}^2 \rangle = \frac{1}{4}\cdot 2 = 0.5$ and exact trace $\mathrm{Tr} = 6 - 0.5/2 = 5.75$. As $U$ increases, the trace thermometer reveals a triplet-dominated intermediate window (peaking at $\langle\mathbf{S}^2\rangle \approx 1.99$) followed by a crossover to a rung-singlet-dominated $S = 0$ ground state ($\mathrm{Tr} \to 6.0$, rung weight up to `0.965`).
3. **Why this does not resolve PC-001895:** Even with an unbiased pair-eigenvalue diagnostic, a 6-site single-orbital cluster lacks finite-size scaling, realistic multi-orbital *ab initio* Hamiltonians, long-range Coulomb/phonon interactions, and any extrapolation to thermodynamic pairing order or $T_c$—the core open requirements highlighted by Boeri et al. (2022), Schmid et al. (2023), and Cui et al. (2025).

---

## 6. References

1. L. Boeri, R. Hennig, P. Hirschfeld, G. Profeta, A. Sanna, E. Zurek, et al., *The 2021 room-temperature superconductivity roadmap*, J. Phys.: Condens. Matter **34**, 183002 (2022), https://doi.org/10.1088/1361-648x/ac2864.
2. M. T. Schmid, J.-B. Morée, R. Kaneko, Y. Yamaji, and M. Imada, *Superconductivity studied by solving ab initio low-energy effective Hamiltonians for carrier doped $\mathrm{CaCuO}_2$, $\mathrm{Bi}_2\mathrm{Sr}_2\mathrm{CuO}_6$, $\mathrm{Bi}_2\mathrm{Sr}_2\mathrm{CaCu}_2\mathrm{O}_8$, and $\mathrm{HgBa}_2\mathrm{CuO}_4$*, Phys. Rev. X **13**, 041036 (2023), https://arxiv.org/abs/2303.06672.
3. Z.-H. Cui, J. Yang, J. Tölle, H.-Z. Ye, S. Yuan, H. Zhai, G. Park, R. Kim, X. Zhang, L. Lin, T. C. Berkelbach, and G. K.-L. Chan, *Ab initio quantum many-body description of superconducting trends in the cuprates*, Nature Communications (2025), https://doi.org/10.1038/s41467-025-56883-x.
4. C. N. Yang, *Concept of Off-Diagonal Long-Range Order and the Quantum Phases of Liquid He and of Superconductors*, Rev. Mod. Phys. **34**, 694–704 (1962), https://doi.org/10.1103/RevModPhys.34.694.
5. A. E. DePrince, *Variational Determination of the Two-Electron Reduced Density Matrix: A Tutorial Review*, [arXiv:2310.10746](https://arxiv.org/abs/2310.10746) (2023).
