# Verification Log — PC-013786

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and exact byte counts in `data/manifest.json`.
- Omitted batch-scheduler scripts, compiled binaries, and internal logs from the repository.
- Derived Theorems 1–4: exact rational mass-budget moments, periodic wrap unbiasedness ($\operatorname{erfc}(25/\sqrt{2}) < 10^{-137}$), exact closed-form two-node covariance kernel $C_w(\Delta t) = \frac{L}{2D\Delta t}\operatorname{erf}\!\left(\frac{D\Delta t}{2w}\right)$ yielding $\operatorname{Var}(Y_1) = 195.180571$ (95.17% off-diagonal), and discretization check $\Delta x / w_{\min} = 0.625$.
- Verified all 5 literature references (`arXiv:2311.17367`, `arXiv:2603.03433`, `arXiv:2411.16166`, `arXiv:2605.28005`, `arXiv:2611.35263`) against published metadata.
- Built pure-stdlib verifier `verify.py` checking manifest SHA-256 digests, exact rational identities, Simpson quadrature convergence (`M=200` vs `M=800`, diff `2.411e-08`), all 4,096 synthetic trajectory records (`0` errors, `0` bound violations), and 12/12 fail-closed tamper tests.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.

## Revision 2 Update (2026-12-24)
- Calibrated f_p, f_b, f_d, w, D, L, and n against O'Hare et al. (2024), D'Souza et al. (2025), Visinelli & Naydenov (2026), and Gordon & Kamionkowski (2026) and evaluated calibrated median f_amb(R_0 = 8.1 kpc) with sensitivity band and L-invariance check. verify.sh byte-identical twice, 15/15 tamper tests rejected, check_output.txt SHA-256 faeefc93e1665fdc649982e15a7715bcaee22c54d6e8451066c8d3913fb5d99b.
