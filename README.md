# PC-013786: Exact Moments, Discretization Audit, and 4,096-Replica Verification of the Conditional Axion Minicluster Stream-Overlap Model

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-013786`** (*Axion density available to haloscopes after minicluster disruption*).

## Summary of Verified Results

1. **Theorems 1–2 (Exact mass-budget moments & periodic unbiasedness):**
   - Pointwise conservation $f_p + f_b + f_d = 1$ with exact rational moments $\mathbb{E}[f_p] = 11/40 = 0.275$, $\mathbb{E}[f_b] = 9/40 = 0.225$, $\mathbb{E}[f_d] = 1/2 = 0.500$, $\operatorname{Var}(f_p) = \operatorname{Var}(f_b) = 49/4800$, $\operatorname{Var}(f_d) = 49/2400$, and $\mathbb{E}[f_d^2] = 649/2400$.
   - Exact periodic wrap uniformity implies $\mathbb{E}[Y_j] = \operatorname{erf}(L/(2\sqrt{2}\,w))$, with worst-case truncation defect $\operatorname{erfc}(25/\sqrt{2}) < 10^{-137}$. Thus $\mathbb{E}[\bar{Y}_n] = 1$ and $\mathbb{E}[f_{\mathrm{amb}}] = 31/40 = 0.775$ identically across all overlap counts $n$.
2. **Theorem 3 (Exact closed-form two-node covariance & variance scaling):**
   - Gaussian convolution and uniform-cosine averaging yield the exact kernel $C_w(\Delta t) = \frac{L}{2D\Delta t}\operatorname{erf}\!\left(\frac{D\Delta t}{2w}\right)$ for $\Delta t > 0$ and $C_w(0) = \frac{L}{2\sqrt{\pi}w}$.
   - Composite Simpson integration (`M=200` vs `M=800` agree to `2.411e-08`) yields $\mathbb{E}[Y_1^2] = 196.180571$ and $\operatorname{Var}(Y_1) = 195.180571$, with off-diagonal intra-stream correlations accounting for **95.17%** of $\mathbb{E}[Y_1^2]$.
   - Exact scaling: $\operatorname{Var}(\bar{Y}_n) = 195.180571 / n$ and $\operatorname{Var}(f_{\mathrm{amb}}) = \frac{49}{4800} + \frac{649}{2400}\,\frac{195.180571}{n}$.
3. **Theorem 4 (Discretization resolution & median-deficit mechanism):**
   - Trajectory spacing $\Delta x = D/K = 6.25 \times 10^{-6}\,\mathrm{pc} = 0.625\,w_{\min}$ resolves the narrowest Gaussian sheets.
   - Intersection sparsity ($p_{\mathrm{cross}} \approx 0.0106$) produces a heavy right tail: the mean stays anchored at $\mathbb{E}[f_{\mathrm{amb}}] = 0.775$, while the median rises from `0.3953` ($n=32$, `231/1024` near-zero paths) to `0.6331` ($n=256$, `0/1024` near-zero paths) and the median pristine share $f_p/f_{\mathrm{amb}}$ falls from `0.8775` to `0.4269`.
4. **Full 4,096-replica audit (`data/results_0.json.gz`–`data/results_3.json.gz`):**
   - Verified SHA-256 digests and exact byte lengths for all 6 compressed artifacts in `data/manifest.json`.
   - Checked all **4,096** replicas (`0` schema errors, `0` seed mismatches, `0` bound violations, max $|f_p+f_b+f_d-1| = 1.0\times 10^{-6}$, max relative $|f_{\mathrm{amb}}-(f_p+s_{\mathrm{avg}})| = 7.07\times 10^{-6}$).
   - **Scope limit:** This is a synthetic conditional stream-overlap model with imposed abundances and widths; it does not claim to solve the full cosmological and Galactic evolution in `PC-013786`.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `7cd87f18cff1f9f3d9944edef4316456c91c5c31f8c6de71753ee189683d436c`

## Repository Contents

- `proof.md` — complete derivations of Theorems 1–4, 4,096-replica audit table, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — deterministically compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
