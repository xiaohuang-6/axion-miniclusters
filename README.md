# PC-013786: Exact Moments, Literature-Calibrated Median $f_{\mathrm{amb}}(R_0 = 8.1\text{ kpc})$, and 4,096-Replica Audit

Partial, machine-verified mathematical-physics contribution to Physics Commons problem **`PC-013786`** (*Axion density available to haloscopes after minicluster disruption*).

## Summary of Verified Results

1. **Literature calibration of all model inputs (`arXiv:2311.17367`, `2411.16166`, `2605.28005`, `2611.35263`):**
   - $f_p = 0.08$ (O'Hare et al. 2024 minivoid fraction), $f_b = 0.2806$ (Gordon & Kamionkowski 2026 disk+bulge fiducial; `0.2970` reduced disk, `0.3323` NFW+disk enc. only; vs. `0.11` OH24 high-disruption regime), $D_{\mathrm{1yr}} = 2.383\times 10^{-4}\text{ pc}$ ($v_{\mathrm{circ}} = 233\text{ km/s}$), $w \in [1.185\times 10^{-4}, 1.185\times 10^{-3}]\text{ pc}$ (O'Hare Eq. S7), and $n \in \{100, 256, 500\}$ (matching $\mathcal{O}(10^2\text{–}10^3)$).
2. **Calibrated median $f_{\mathrm{amb}}(R_0 = 8.1\text{ kpc})$ with sensitivity band:**
   - **GK26 / D'Souza baseline ($n = 256\text{–}500$):** **median $f_{\mathrm{amb}} = 0.7010\text{–}0.7109$** (exact mean `0.7194`, 68% spread `[0.4871, 1.0008]` at $n=256$).
   - **Sensitivity:** `0.6073` ($n=100$), `0.6124` (uncalibrated $w_{\min} = 10^{-5}\text{ pc}$; calibrating $w_{\min}$ cuts $\operatorname{Var}(Y_1)$ by $4.09\times$ from `182.52` to `44.62`), `0.6240` (no disk gravity, $f_b=0.3323$), `0.6759` (reduced disk, $f_b=0.2970$), and **`0.8450–0.8594`** (OH24 high-disruption, $f_b = 0.11$, mean `0.8900`).
   - **Box-size invariance:** Doubling $L = 0.05 \to 0.10\text{ pc}$ at fixed $n/L$ leaves the median unchanged (`0.7010` vs `0.6979`).
3. **Exact Theorems 1–4 & 4,096-replica archive audit:** Verified 6/6 SHA-256 digests, all 4,096 synthetic trajectories (`0` errors), exact rational moments, and off-diagonal share (`95.17%`).

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- `check_output.txt` SHA-256: `faeefc93e1665fdc649982e15a7715bcaee22c54d6e8451066c8d3913fb5d99b`
- Byte-identical across two consecutive runs; **15/15 fail-closed tamper tests** rejected.
