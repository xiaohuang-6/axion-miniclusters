# Exact Analytical Moments, Discretization Audit, and 4,096-Replica Verification of the Conditional Axion Minicluster Stream-Overlap Model (PC-013786)

## 1. Scope and Relationship to PC-013786

Problem **`PC-013786`** (*Axion density available to haloscopes after minicluster disruption*) asks for the redshift-$z=0$, Solar-circle ($R_0 = 8.1\,\mathrm{kpc}$, midplane) median ambient axion dark-matter density fraction
$$f_{\mathrm{amb}} = \frac{\rho_{\mathrm{amb}}}{\bar{\rho}_{\mathrm{DM}}(R_0)}$$
averaged along a 1-year ($\approx 0.2\,\mathrm{mpc}$) terrestrial trajectory (excluding direct transits through intact bound minicluster cores), decomposed into unstripped inter-minicluster minivoids (pristine component) and overlapping tidally disrupted minicluster streams, in the full post-inflationary QCD axion scenario ($N_{\mathrm{DW}} = 1$, $\Omega_a = \Omega_{\mathrm{DM}}$).

This submission provides a **partial, self-contained, machine-verified result**:
1. **Exact analytical derivation** of the mass-budget moments, exact periodic unbiasedness, and exact closed-form two-node covariance / variance $\operatorname{Var}(\bar{Y}_n) = \operatorname{Var}(Y_1)/n$ for the conditional periodic Gaussian-sheet stream-overlap ensemble implemented in `data/solve.cpp.gz`.
2. **Mechanism proof of the median-versus-mean deficit**: showing quantitatively why finite overlap number $n$ and log-uniform stream widths produce a strongly right-skewed path-averaged density distribution with constant unbiased mean $\mathbb{E}[f_{\mathrm{amb}}] = 0.775$ but monotonically rising median ($0.3953 \to 0.6331$ as $n$ grows from $32$ to $256$).
3. **Discretization audit**: showing that the $K=32$ midpoint grid resolves the narrowest stream width ($D/K = 0.625\,w_{\min}$) and that the off-diagonal intra-stream covariance dominates $95.17\%$ of the single-stream second moment.
4. **Full 4,096-replica archive audit**: verifying SHA-256 digests and byte lengths for all 6 compressed artifacts in `data/manifest.json` and auditing all $4 \times 1{,}024 = 4{,}096$ synthetic trajectories (`0` schema errors, `0` bound violations, `0` seed mismatches).

**What is NOT claimed:** The ensemble in `data/solve.cpp.gz` is a **synthetic conditional stream-overlap model**. Minicluster abundances, pristine/bound fractions, and stream widths are imposed externally rather than evolved from string–domain-wall decay, hierarchical merging, and Galactic tidal plus stellar-encounter stripping. It does **not** settle the astrophysical value of $f_{\mathrm{amb}}$ in the Milky Way posed by `PC-013786`.

---

## 2. Exact Model Specification (`data/solve.cpp.gz`)

In `streams(idx)` inside `data/solve.cpp.gz`, each replica $i \in \{0, \dots, 1023\}$ at shard $s \in \{0, 1, 2, 3\}$ uses deterministic seed
$$\text{seed} = 13786 \times 10^9 + s \times 10^6 + i$$
and overlap count $n = 32 \cdot 2^s \in \{32, 64, 128, 256\}$.

Parameters:
- Periodic local patch length: $L = 0.05\,\mathrm{pc}$.
- Trajectory length (1-year Earth displacement proxy): $D = 0.0002\,\mathrm{pc} = 0.2\,\mathrm{mpc}$.
- Trajectory midpoint nodes: $K = 32$, with $t_k = (k + \tfrac{1}{2})/K$ for $k = 0, \dots, K-1$.
- Stream width range (log-uniform): $w_{\min} = 10^{-5}\,\mathrm{pc}$, $w_{\max} = 10^{-3}\,\mathrm{pc}$.

Random draws per replica:
1. Pristine (minivoid) mass fraction: $f_p \sim \mathrm{Uniform}(0.10, 0.45)$.
2. Surviving bound-core mass fraction: $f_b \sim \mathrm{Uniform}(0.05, 0.40)$.
3. Stripped-stream mass fraction: $f_d = 1 - f_p - f_b \in [0.15, 0.85]$.
4. For each stream $j = 1, \dots, n$, draw independently:
   - center $x_j \sim \mathrm{Uniform}(-L/2, L/2)$,
   - direction cosine $\mu_j \sim \mathrm{Uniform}(-1, 1)$,
   - log-uniform width $w_j = w_{\min} (w_{\max}/w_{\min})^{U_j}$ with $U_j \sim \mathrm{Uniform}(0, 1)$, so $p(w) = \frac{1}{w \ln(w_{\max}/w_{\min})}$ on $[w_{\min}, w_{\max}]$.

The wrapped periodic displacement from stream $j$ at node $k$ is
$$u_{j,k} = \operatorname{wrap}_L\!\left(x_j + D \mu_j t_k\right) \in [-L/2, L/2],$$
and the normalized single-stream path-averaged density factor is
$$Y_j = \frac{1}{K} \sum_{k=0}^{K-1} L\,\phi_{w_j}(u_{j,k}), \qquad \phi_w(u) = \frac{1}{\sqrt{2\pi}\,w} \exp\!\left(-\frac{u^2}{2w^2}\right).$$
The stripped-stream average, normalized overlap factor, and total ambient fraction are
$$s_{\mathrm{avg}} = f_d\,\bar{Y}_n, \qquad \bar{Y}_n = \frac{1}{n} \sum_{j=1}^{n} Y_j, \qquad f_{\mathrm{amb}} = f_p + s_{\mathrm{avg}}.$$

---

## 3. Exact Analytical Theorems

### Theorem 1 (Mass-Budget Conservation and Exact Moments)

Since $f_p$ and $f_b$ are independent uniform random variables of width $\Delta = 0.35 = \frac{7}{20}$:
- $\mathbb{E}[f_p] = \frac{11}{40} = 0.275$, $\mathbb{E}[f_b] = \frac{9}{40} = 0.225$, $\mathbb{E}[f_d] = \frac{1}{2} = 0.500$.
- $\operatorname{Var}(f_p) = \operatorname{Var}(f_b) = \frac{\Delta^2}{12} = \frac{49}{4800} \approx 0.01020833$.
- $\operatorname{Var}(f_d) = \frac{\Delta^2}{6} = \frac{49}{2400} \approx 0.02041667$, with $\mathbb{E}[f_d^2] = \frac{1}{4} + \frac{49}{2400} = \frac{649}{2400} \approx 0.27041667$.
- $\operatorname{Cov}(f_p, f_d) = -\operatorname{Var}(f_p) = -\frac{49}{4800}$.
- Exact pointwise conservation: $f_p + f_b + f_d = 1$, and $f_d \in [\frac{3}{20}, \frac{17}{20}] = [0.15, 0.85]$ has a symmetric triangular distribution peaking at $\frac{1}{2}$.

---

### Theorem 2 (Exact Periodic Unbiasedness and Tail-Truncation Bound)

Because $x_j$ is uniform on the circle $\mathbb{R}/L\mathbb{Z}$, for every fixed $(\mu_j, w_j, t_k)$ the shifted coordinate $u_{j,k} = \operatorname{wrap}_L(x_j + D\mu_j t_k)$ is **identically uniform** on $[-L/2, L/2]$. Hence
$$\mathbb{E}[Y_j \mid w] = \frac{1}{K} \sum_{k=0}^{K-1} \int_{-L/2}^{L/2} \phi_w(u)\,du = \operatorname{erf}\!\left(\frac{L}{2\sqrt{2}\,w}\right).$$
The worst-case periodic truncation defect occurs at $w = w_{\max} = 10^{-3}\,\mathrm{pc}$:
$$0 < 1 - \mathbb{E}[Y_j] \le \operatorname{erfc}\!\left(\frac{L}{2\sqrt{2}\,w_{\max}}\right) = \operatorname{erfc}\!\left(\frac{25}{\sqrt{2}}\right) < 10^{-137}.$$
Thus in IEEE-754 double precision $\mathbb{E}[Y_j] = 1$ identically, and for every $n \ge 1$:
$$\mathbb{E}[\bar{Y}_n] = 1, \qquad \mathbb{E}[s_{\mathrm{avg}} \mid f_d] = f_d, \qquad \mathbb{E}[s_{\mathrm{avg}}] = \frac{1}{2}, \qquad \mathbb{E}[f_{\mathrm{amb}}] = \frac{31}{40} = 0.775.$$

---

### Theorem 3 (Exact Closed-Form Two-Node Covariance and Variance Decomposition)

For any two nodes $k, \ell \in \{0, \dots, K-1\}$ with $\Delta t = |t_\ell - t_k| = |k - \ell|/K$, we have $u_{j,\ell} - u_{j,k} \equiv D\mu_j (t_\ell - t_k) \pmod L$. Integrating over $x_j \sim \mathrm{Uniform}(-L/2, L/2)$ yields the exact Gaussian convolution (up to periodic wrapping error $< 10^{-100}$ since $D/L = 4\times 10^{-3}$ and $L/(2w_{\max}) = 25$):
$$\mathbb{E}\!\left[L^2 \phi_w(u_{j,k})\,\phi_w(u_{j,\ell}) \;\middle|\; w, \mu\right] = \frac{L}{2\sqrt{\pi}\,w} \exp\!\left(-\frac{(D\mu\,\Delta t)^2}{4w^2}\right).$$
Averaging over $\mu \sim \mathrm{Uniform}(-1, 1)$ gives the exact closed-form kernel:
$$C_w(\Delta t) = \mathbb{E}\!\left[L^2 \phi_w(u_{j,k})\,\phi_w(u_{j,\ell}) \;\middle|\; w\right] = \begin{cases} \dfrac{L}{2\sqrt{\pi}\,w}, & \Delta t = 0, \\[8pt] \dfrac{L}{2 D\,\Delta t}\,\operatorname{erf}\!\left(\dfrac{D\,\Delta t}{2w}\right), & \Delta t > 0. \end{cases}$$

Averaging over $U = \ln(w/w_{\min}) \in [0, \ln(w_{\max}/w_{\min})]$:
- **Exact diagonal term ($\Delta t = 0$):**
  $$\mathbb{E}\!\left[\frac{1}{w}\right] = \frac{w_{\min}^{-1} - w_{\max}^{-1}}{\ln(w_{\max}/w_{\min})} \implies \mathbb{E}\!\left[C_w(0)\right] = \frac{L}{2\sqrt{\pi}} \frac{w_{\min}^{-1} - w_{\max}^{-1}}{\ln(w_{\max}/w_{\min})} = 303.217723\ldots$$
  Its contribution to $\mathbb{E}[Y_1^2]$ is $\frac{1}{K}\mathbb{E}[C_w(0)] = 9.475554$ ($4.83\%$).
- **Exact off-diagonal contribution ($\Delta t = m/K$, $m = 1, \dots, K-1$):**
  $$\mathbb{E}[Y_1^2] = \frac{1}{K}\mathbb{E}[C_w(0)] + \frac{2}{K^2} \sum_{m=1}^{K-1} (K - m)\,\mathbb{E}\!\left[C_w(m/K)\right].$$
  Evaluating the 1D smooth integrals in $u = \ln w$ by composite Simpson quadrature (`M=200` vs `M=800` agree to `2.411e-08`):
  $$\mathbb{E}[Y_1^2] = 196.180571, \qquad \operatorname{Var}(Y_1) = \mathbb{E}[Y_1^2] - 1 = 195.180571.$$
  The off-diagonal intra-stream correlation accounts for $186.705017 / 196.180571 = \mathbf{95.17\%}$ of $\mathbb{E}[Y_1^2]$.
- **Exact scaling with overlap number $n$:** Since streams are independent,
  $$\operatorname{Var}(\bar{Y}_n) = \frac{\operatorname{Var}(Y_1)}{n} = \frac{195.180571}{n}.$$
- **Exact ambient variance decomposition:** Rewriting $f_{\mathrm{amb}} = (1 - f_b) + f_d(\bar{Y}_n - 1)$ and noting $\mathbb{E}[\bar{Y}_n - 1 \mid f_p, f_b] = 0$, the cross-covariance vanishes identically, giving
  $$\operatorname{Var}(f_{\mathrm{amb}}) = \operatorname{Var}(f_b) + \mathbb{E}[f_d^2]\,\frac{\operatorname{Var}(Y_1)}{n} = \frac{49}{4800} + \frac{649}{2400}\,\frac{195.180571}{n}.$$

---

### Theorem 4 (Discretization Resolution and Mechanism of the Median Deficit)

1. **Grid resolution:** The trajectory step size is $\Delta x = D/K = 6.25 \times 10^{-6}\,\mathrm{pc} = 0.625\,w_{\min}$. Because $\Delta x < w_{\min}$, the $K=32$ midpoint rule resolves even the narrowest Gaussian sheets in the ensemble; this is corroborated by the fact that $95.17\%$ of $\mathbb{E}[Y_1^2]$ comes from off-diagonal correlations rather than single-node aliasing spikes.
2. **Intersection sparsity and right skew:** The expected width is
   $$\mathbb{E}[w] = \frac{w_{\max} - w_{\min}}{\ln(w_{\max}/w_{\min})} = 2.149758 \times 10^{-4}\,\mathrm{pc},$$
   and the characteristic crossing probability per stream is
   $$p_{\mathrm{cross}} = \frac{D/2 + 2\mathbb{E}[w]}{L} = 0.010599.$$
   Hence at $n=32$ a typical path intersects only $\sim 0.34$ streams within $\pm 2\mathbb{E}[w]$ (and indeed $231/1024 = 22.6\%$ of replicas record $\bar{Y}_{32} < 10^{-6}$). Meanwhile a single hit on a narrow stream produces a peak of height up to $L/(\sqrt{2\pi}\,w_{\min}) \approx 1994.7$ at one node. Consequently, the path-averaged estimator has a heavy right tail: the mean stays anchored at $\mathbb{E}[\bar{Y}_n] = 1$ ($\mathbb{E}[f_{\mathrm{amb}}] = 0.775$) while the median rises slowly toward it as $n$ increases.

---

## 4. Audited 4,096-Replica Dataset Summary

All 4 shard files (`data/results_0.json.gz`–`data/results_3.json.gz`, 1,024 replicas each, 4,096 total) were verified against `data/manifest.json` (SHA-256 and exact byte count), deterministic seed formula, parameter bounds, conservation $|f_p + f_b + f_d - 1| \le 10^{-6}$, and ambient identity $|f_{\mathrm{amb}} - (f_p + s_{\mathrm{avg}})| \le 4.1 \times 10^{-5}$ (consistent with C++ `ostringstream` default 6-significant-digit serialization; relative residual $\le 7.073 \times 10^{-6}$).

| Shard | $n$ | $\bar{Y}_n$ mean ($z$-score vs $1$) | $\bar{Y}_n$ median | $\operatorname{Var}(\bar{Y}_n)$ emp. / exact | $P(\bar{Y}_n < 10^{-6})$ | $f_{\mathrm{amb}}$ mean (theo $0.775$) | $f_{\mathrm{amb}}$ median | $f_{\mathrm{amb}}$ IQR ($q_{25}$–$q_{75}$) | $f_{\mathrm{amb}}$ max | Median $f_p / f_{\mathrm{amb}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 32 | `0.9062` (`-1.22`) | `0.0827` | `4.6174` / `6.0994` | `231/1024` | `0.7360` | `0.3953` | `0.2694`–`0.6912` | `14.9455` | `0.8775` |
| 1 | 64 | `1.0566` (`+1.04`) | `0.4268` | `3.5251` / `3.0497` | `37/1024` | `0.8172` | `0.5015` | `0.3505`–`0.8457` | `14.4795` | `0.6003` |
| 2 | 128 | `0.9943` (`-0.15`) | `0.5941` | `1.4062` / `1.5248` | `4/1024` | `0.7762` | `0.5855` | `0.4182`–`0.9065` | `6.0433` | `0.4914` |
| 3 | 256 | `0.9580` (`-1.54`) | `0.7329` | `0.6680` / `0.7624` | `0/1024` | `0.7484` | `0.6331` | `0.4748`–`0.8983` | `3.3056` | `0.4269` |

Key verified trends:
- Every shard mean of $\bar{Y}_n$ agrees with the exact theoretical mean $1$ within $|z| \le 1.54$.
- Every shard empirical variance agrees with $\operatorname{Var}(Y_1)/n$ within expected heavy-tail sampling fluctuation (ratios `0.757`, `1.156`, `0.922`, `0.876`).
- Zero-hit trajectories ($\bar{Y}_n < 10^{-6}$) vanish completely between $n=32$ (`22.6%`) and $n=256$ (`0.0%`).
- The median pristine share $f_p / f_{\mathrm{amb}}$ drops from `87.75%` ($n=32$) to `42.69%` ($n=256$) as stream overlap fills in the ambient field.

---

## 5. Open Limitations Relative to PC-013786

This analysis characterizes and verifies the conditional stream-overlap mechanism, but does **not** resolve the full physical question in `PC-013786`. In particular, it does not determine from first-principles cosmological and Galactic evolution:
1. The true $z=0$ Solar-neighborhood bound minicluster fraction $f_b$ and pristine minivoid fraction $f_p$ under combined NFW + disk + bulge potentials and cumulative stellar encounters (cf. D'Souza, Gordon, & Forbes 2025; Gordon & Kamionkowski 2026).
2. The physically evolved stream-width and surface-density distributions under anisotropic free expansion and orbital shear (cf. Visinelli & Naydenov 2026).
3. The true local overlap multiplicity $n$ and resulting velocity/frequency substructure (spiky lineshape) at Earth (cf. O'Hare, Pierobon, & Redondo 2024).

---

## 6. Verified Literature References

1. C. A. J. O'Hare, G. Pierobon, and J. Redondo, *Axion minicluster streams in the Solar neighbourhood*, Phys. Rev. Lett. **133**, 081001 (2024), [`arXiv:2311.17367`](https://arxiv.org/abs/2311.17367). (Posed `PC-013786`.)
2. COST Action CA21106 / COSMIC WISPers Collaboration, *The COSMIC WISPers White Paper: The physics case for Weakly Interacting Slim Particles* (2026), [`arXiv:2603.03433`](https://arxiv.org/abs/2603.03433). (Restated as open.)
3. I. D'Souza, C. Gordon, and J. C. Forbes, *Enhanced Disruption of Axion Minihalos by Multiple Stellar Encounters in the Milky Way*, Phys. Rev. D **111**, 123023 (2025), [`arXiv:2411.16166`](https://arxiv.org/abs/2411.16166).
4. L. Visinelli and M. Naydenov, *Transient axion streams from disrupted miniclusters*, Phys. Rev. D **114**, 055056 (2026), [`arXiv:2605.28005`](https://arxiv.org/abs/2605.28005).
5. C. Gordon and M. Kamionkowski, *Axion Minihalo Disruption in the Milky Way: Effects of Disk and Bulge Gravity* (2026), [`arXiv:2611.35263`](https://arxiv.org/abs/2611.35263).
