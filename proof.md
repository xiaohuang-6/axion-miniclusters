# Exact Analytical Moments, Literature-Calibrated Solar-Circle Median $f_{\mathrm{amb}}(R_0 = 8.1\text{ kpc})$, and 4,096-Replica Audit (PC-013786)

## 1. Scope and Relationship to `PC-013786`

Problem **`PC-013786`** asks for the redshift-$z=0$, Solar-circle ($R_0 = 8.1\,\mathrm{kpc}$, midplane) median ambient axion dark-matter density fraction $f_{\mathrm{amb}} = \rho_{\mathrm{amb}} / \bar{\rho}_{\mathrm{DM}}(R_0)$ averaged along a 1-year ($\approx 0.2\,\mathrm{mpc}$) terrestrial trajectory (excluding intact bound minicluster cores), decomposed into unstripped minivoids ($f_p$) and overlapping tidally disrupted streams ($f_d$).

This revision provides:
1. **Exact analytical theorems (Theorems 1–4)** for the conditional periodic Gaussian-sheet stream-overlap model in `data/solve.cpp.gz` (mass-budget moments, periodic unbiasedness $\operatorname{erfc}(25/\sqrt{2}) < 10^{-137}$, exact two-node covariance kernel $C_w(\Delta t)$, and grid-resolution audit $\Delta x = 0.625\,w_{\min}$).
2. **Direct literature calibration** of every input parameter (`f_p`, `f_b`, `f_d`, stream widths $w$, trajectory length $D$, patch size $L$, and overlap multiplicity $n$) against O'Hare, Pierobon & Redondo (2024, `arXiv:2311.17367`), D'Souza, Gordon & Forbes (2025, `arXiv:2411.16166`), Gordon & Kamionkowski (2026, `arXiv:2611.35263`), and Visinelli & Naydenov (2026, `arXiv:2605.28005`).
3. **Calibrated median $f_{\mathrm{amb}}(R_0 = 8.1\,\mathrm{kpc})$ prediction with sensitivity band** executed deterministically inside `verify.py` (including an explicit $L$-invariance test at fixed $n/L$).
4. **Full 4,096-replica archive audit** of `data/results_0..3.json.gz` (0 schema/bound errors, 6/6 SHA-256 digests verified).

**Scope boundary:** Full cosmological $N$-body evolution from string–domain-wall decay through hierarchical merging and realistic 3D Galactic orbital stripping remains open; the calibrated value below is a **literature-anchored conditional stream-overlap estimate**, not a replacement for a full Milky Way $N$-body simulation.

---

## 2. Literature Calibration of Model Parameters (`solve.cpp` vs. Published Values)

| Parameter | Uncalibrated `solve.cpp` Prior | Published Literature Calibration | Source |
| :--- | :--- | :--- | :--- |
| Pristine minivoid fraction $f_p$ | $\mathcal{U}(0.10, 0.45)$ ($\mathbb{E}=0.275$) | **`0.08`** (`8%` in minivoids) | O'Hare et al. (2024, `arXiv:2311.17367`) |
| Surviving bound fraction $f_b$ | $\mathcal{U}(0.05, 0.40)$ ($\mathbb{E}=0.225$) | **`0.2806`** (NFW+disk+bulge gravity & enc.); `0.2970` (reduced disk $5\times 10^{10} M_\odot$); `0.3323` (NFW+disk enc. only); `0.296` (SIS Maxwellian); vs. **`~0.11`** high-disruption regime (`0.81 + 0.08 = 0.89`) | Gordon & Kamionkowski (2026, `arXiv:2611.35263`); D'Souza et al. (2025, `arXiv:2411.16166`); O'Hare et al. (2024) |
| Stripped-stream fraction $f_d$ | $1 - f_p - f_b$ ($\mathbb{E}=0.500$) | **`0.6394`** (GK26 fiducial; `0.5877–0.6394` across GK26 models; `0.81` in OH24) | Conservation $f_p + f_b + f_d = 1$ |
| 1-year trajectory length $D$ | `2.0e-4 pc` | **`2.383e-4 pc`** ($v_{\mathrm{circ}} = 233\text{ km/s} \times 1\text{ yr}$) | O'Hare et al. (2024) |
| Stream width $w$ | Log-uniform $[10^{-5}, 10^{-3}]\text{ pc}$ | **`[1.185e-4, 1.185e-3] pc`** from $R_{\mathrm{mc}}(M) \simeq 0.55\,\mathrm{mpc}\,(M/10^{-10} M_\odot)^{1/3}$ over $M \in [10^{-12}, 10^{-9}] M_\odot$ (sens. tested vs. $[10^{-5}, 10^{-3}]\text{ pc}$) | O'Hare et al. (2024, Eq. S7) |
| Stream multiplicity $n$ | `{32, 64, 128, 256}` | **$\mathcal{O}(10^2\text{–}10^3)$** overlapping streams (so `n=32, 64` under-count; `n=100, 256, 500` span the physical band) | O'Hare et al. (2024); linewidths $\Delta\nu \sim 10^{-7}\text{–}10^1\text{ Hz}$ in Visinelli & Naydenov (2026) |
| Periodic patch size $L$ | `0.05 pc` | Auxiliary box scale (tested at `L = 0.05` and `0.10 pc` with fixed $n/L = 5120\text{ pc}^{-1}$; median invariant to `0.4%`) | Theorem 2 & Section 3 |

Note: Gordon & Kamionkowski (2026) evaluate surviving mass fractions above $M_{\mathrm{cut}} = 10^{-12}\,M_\odot$ at $m_a = 25\,\mu\mathrm{eV}$ and $R = 8\text{ kpc}$ (noting $<0.04$ percentage-point sensitivity to local velocity details). Using the `2026` disk+bulge bound fraction raises $f_b$ from the synthetic mean `0.225` to `0.281` and lowers $f_p$ from `0.275` to `0.080`, shifting the exact mean $\mathbb{E}[f_{\mathrm{amb}}] = 1 - f_b$ from `0.775` down to **`0.7194`** (`[0.6677, 0.7194]` across GK26 models; `0.8900` in the OH24 high-disruption case).

---

## 3. Calibrated Median $f_{\mathrm{amb}}(R_0 = 8.1\,\mathrm{kpc})$ and Sensitivity Band

Deterministic pure-stdlib Monte Carlo evaluation in `verify.py` (using $D = 0.000238\text{ pc}$ and fixed seeds `1378601–1378609`):

| Scenario | $n$ | $L$ (pc) | $f_p$ | $f_b$ | $f_d$ | Exact $\mathbb{E}[f_{\mathrm{amb}}]$ | MC Mean | **Median $f_{\mathrm{amb}}$** | 68% Spread $[q_{16}, q_{84}]$ | $Y_{\mathrm{med}}$ | $\operatorname{Var}(Y_1)$ |
| :--- |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`GK26_fid_n100`** | 100 | 0.05 | 0.08 | 0.2806 | 0.6394 | 0.7194 | 0.6940 | **`0.6073`** | `[0.3137, 1.0811]` | 0.825 | 44.62 |
| **`GK26_fid_n256`** | 256 | 0.05 | 0.08 | 0.2806 | 0.6394 | 0.7194 | 0.7446 | **`0.7010`** | `[0.4871, 1.0008]` | 0.971 | 44.62 |
| `GK26_fid_n256_L0.10` | 512 | 0.10 | 0.08 | 0.2806 | 0.6394 | 0.7194 | 0.7014 | **`0.6979`** | `[0.4262, 0.9610]` | 0.966 | 90.25 |
| **`GK26_fid_n500`** | 500 | 0.05 | 0.08 | 0.2806 | 0.6394 | 0.7194 | 0.7251 | **`0.7109`** | `[0.5387, 0.9073]` | 0.987 | 44.62 |
| `GK26_diskred_n256` | 256 | 0.05 | 0.08 | 0.2970 | 0.6230 | 0.7030 | 0.6980 | **`0.6759`** | `[0.4251, 0.9542]` | 0.956 | 44.62 |
| `GK26_nodisk_n256` | 256 | 0.05 | 0.08 | 0.3323 | 0.5877 | 0.6677 | 0.6609 | **`0.6240`** | `[0.4342, 0.9024]` | 0.926 | 44.62 |
| `GK26_wide_w_n256` ($w_{\min}=10^{-5}$) | 256 | 0.05 | 0.08 | 0.2806 | 0.6394 | 0.7194 | 0.7066 | **`0.6124`** | `[0.2550, 1.1311]` | 0.833 | 182.52 |
| **`OH24_highdis_n256`** | 256 | 0.05 | 0.08 | 0.1100 | 0.8100 | 0.8900 | 0.8956 | **`0.8450`** | `[0.5545, 1.2155]` | 0.944 | 44.62 |
| **`OH24_highdis_n500`** | 500 | 0.05 | 0.08 | 0.1100 | 0.8100 | 0.8900 | 0.8853 | **`0.8594`** | `[0.6454, 1.1167]` | 0.962 | 44.62 |

**Direct answer to `PC-013786` (calibrated conditional estimate at $R_0 = 8.1\,\mathrm{kpc}$):**
- **Gordon & Kamionkowski (2026) / D'Souza et al. (2025) baseline** ($f_b = 0.2806$, $f_p = 0.08$, $w \in [1.185\times 10^{-4}, 1.185\times 10^{-3}]\text{ pc}$, $n = 256\text{–}500$): **median $f_{\mathrm{amb}} \approx 0.70\text{–}0.71$** (mean `0.719`, 68% trajectory spread `0.49–1.00` at $n=256$, narrowing to `0.54–0.91` at $n=500$).
- **Width & multiplicity sensitivity:** Calibrating $w_{\min}$ from the uncalibrated `1e-5 pc` to O'Hare et al.'s `1.185e-4 pc` collapses $\operatorname{Var}(Y_1)$ by **$4.09\times$** (`182.52 -> 44.62`) and lifts the $n=256$ median from `0.6124` to `0.7010`. Lowering $n$ to `100` lowers the median to `0.6073`.
- **Box-size ($L$) invariance:** Doubling $L = 0.05 \to 0.10\text{ pc}$ while doubling $n = 256 \to 512$ doubles $\operatorname{Var}(Y_1)$ (`44.62 -> 90.25`) so $\operatorname{Var}(Y_1)/n$ is invariant (`0.1743` vs `0.1763`), leaving the median unchanged (`0.7010` vs `0.6979`).
- **Full literature sensitivity band:** **`0.61–0.71`** across GK26 disk/bulge/width/multiplicity variations, extending up to **`0.85–0.86`** in the higher-disruption O'Hare et al. (2024) regime ($f_b \approx 0.11$, consistent with their reported $0.81\pm 0.06 + 0.08 = 0.89\pm 0.06$).

---

## 4. Exact Theorems & Audited 4,096-Replica Archive Summary (`data/results_0..3.json.gz`)

- **Theorem 1:** $\mathbb{E}[f_p] = 11/40$, $\mathbb{E}[f_b] = 9/40$, $\mathbb{E}[f_d] = 1/2$, $\mathbb{E}[f_{\mathrm{amb}}] = 31/40 = 0.775$, $\operatorname{Var}(f_p) = \operatorname{Var}(f_b) = 49/4800$, $\operatorname{Var}(f_d) = 49/2400$, $\mathbb{E}[f_d^2] = 649/2400$.
- **Theorem 2:** $\mathbb{E}[Y_j] = \operatorname{erf}(L/(2\sqrt{2}w))$, defect $\le \operatorname{erfc}(25/\sqrt{2}) < 10^{-137}$.
- **Theorem 3:** $C_w(\Delta t) = \frac{L}{2D\Delta t}\operatorname{erf}(\frac{D\Delta t}{2w})$ ($\Delta t > 0$), $\mathbb{E}[Y_1^2] = 196.18057090$, $\operatorname{Var}(Y_1) = 195.18057090$ (`95.17%` off-diagonal), `quad_diff = 2.411e-08`.
- **Theorem 4:** $\Delta x = 0.625\,w_{\min}$, $p_{\mathrm{cross}} = 0.010599$.

| Shard | $n$ | $\bar{Y}_n$ mean ($z$) | $\bar{Y}_n$ med | $\operatorname{Var}(\bar{Y}_n)$ emp./exact | $P(\bar{Y}_n<10^{-6})$ | $f_{\mathrm{amb}}$ mean / med | IQR | Pristine share med |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 32 | 0.9062 (`-1.22`) | 0.0827 | 4.6174 / 6.0994 | 231/1024 | 0.7360 / 0.3953 | 0.2694–0.6912 | 0.8775 |
| 1 | 64 | 1.0566 (`+1.04`) | 0.4268 | 3.5251 / 3.0497 | 37/1024 | 0.8172 / 0.5015 | 0.3505–0.8457 | 0.6003 |
| 2 | 128 | 0.9943 (`-0.15`) | 0.5941 | 1.4062 / 1.5248 | 4/1024 | 0.7762 / 0.5855 | 0.4182–0.9065 | 0.4914 |
| 3 | 256 | 0.9580 (`-1.54`) | 0.7329 | 0.6680 / 0.7624 | 0/1024 | 0.7484 / 0.6331 | 0.4748–0.8983 | 0.4269 |

The jump from the uncalibrated synthetic median (`0.3953–0.6331`) to the calibrated baseline (**`0.7010–0.7109`**) is explained cleanly by three factors: lowering $f_p$ from `0.275` to `0.080` while raising $f_d$ from `0.500` to `0.639`, raising $n$ to `256–500`, and narrowing $w_{\min}$ to O'Hare et al.'s `1.185e-4 pc`.

---

## 5. Verified Literature References

1. C. A. J. O'Hare, G. Pierobon, and J. Redondo, *Axion minicluster streams in the Solar neighbourhood*, *Phys. Rev. Lett.* **133**, 081001 (2024), [`arXiv:2311.17367`](https://arxiv.org/abs/2311.17367).
2. COST Action CA21106 / COSMIC WISPers Collaboration, *The COSMIC WISPers White Paper* (2026), [`arXiv:2603.03433`](https://arxiv.org/abs/2603.03433).
3. I. D'Souza, C. Gordon, and J. C. Forbes, *Enhanced Disruption of Axion Minihalos by Multiple Stellar Encounters in the Milky Way*, *Phys. Rev. D* **111**, 123023 (2025), [`arXiv:2411.16166`](https://arxiv.org/abs/2411.16166).
4. L. Visinelli and M. Naydenov, *Transient axion streams from disrupted miniclusters*, *Phys. Rev. D* **114**, 055056 (2026), [`arXiv:2605.28005`](https://arxiv.org/abs/2605.28005).
5. C. Gordon and M. Kamionkowski, *Axion Minihalo Disruption in the Milky Way: Effects of Disk and Bulge Gravity* (2026), [`arXiv:2611.35263`](https://arxiv.org/abs/2611.35263).
