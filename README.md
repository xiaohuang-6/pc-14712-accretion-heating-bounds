# PC-014712 — Multi-Channel Energy-Budget Bounds, Closure Analysis, Literature Audit, and 8,192-Row Replay (Partial Result)

This package presents a **partial result** for **PC-014712** (*How is heat divided between ions and electrons in hot accretion-flow turbulence?*). It establishes five verified theorems combining continuum Vlasov-Maxwell energy-accounting bounds, exact discrete-time stochastic and thermodynamic analysis of the reduced two-species benchmark closure, primary-literature reconciliation (including two verified equation/sign discrepancies in arXiv sources), and a complete SHA-256 and pure-Python `MT19937-64` replay audit of the 8,192-row benchmark archive.

## Key Results

1. **Theorem 1 (2D KSB-SC balance, gyrotropic work difference, double-counting bounds & stress sign):** Gives the exact 2D shearing-coordinate (KSB-SC) electromagnetic + full kinetic particle stress balance (Bacchini et al. 2022, Appendix C; setting $c = 1$ in Eq. (C3) and omitting $m_p$ in Eq. (C9), not applicable verbatim to 3D lab-frame-coordinate KSB-OA, verified via the uniform neutral counterexample under Gorbunov et al. 2025 Eqs. (1)–(3)) including electric shear stress $E_{xy} = -E_x E_y/(4\pi)$ and full kinetic particle stress $\mathbf{\Pi}_s^{\mathrm{kin}}$ (reducing to $M_{xy} + A_{xy} + R_{xy}$ under the stated nonrelativistic, magnetic-stress, and gyrotropic approximation), the exact un-filtered second peculiar-velocity moment (no $\mathcal{D}_{s,\mathrm{kin}}$ term) and the box-averaged signed difference $\Delta_{\mathrm{ov},s}$ between two gyrotropic work diagnostics (which can vanish by cancellation, with no derived link to shared irreversible heating), sharp double-counting bounds separating a once-duplicated subset ($w(1-w)/(1+w)$, max $3 - 2\sqrt{2}$ at $w = \sqrt{2}-1$) from independently added contamination ($w_{\mathrm{cont}}/(1+w_{\mathrm{cont}})$), and conditional proxy-model envelopes (at $T_e/T_i = 1$, $b=1$, $f_e \in [0.304093, 0.522373]$, $Q_i/Q_e \in [0.914343, 2.28847]$; the $a=1$ polytope's upper cascade-share proxy cites Gorbunov et al. 2025 Eq. (8) explicitly as a total species energization ratio). Verifies a sign typo in the written definition of $A_{xy}$ after Eq. (6) of Gorbunov et al. (2025, `arXiv:2410.02872v2`).
2. **Theorem 2 (Discrete dissipation & bi-Maxwellian entropy):** Proves the exact backward-Euler step identity $w_{j,i} - h_{j,i} = (\delta_{j,i+1}^2 - \delta_{j,i}^2)/(6p_j) + (\delta_{j,i+1}-\delta_{j,i})^2/(6p_j)$, exposing a systematic positive numerical-dissipation bias ($0.495\%\text{--}0.499\%$ of work for ions across $a=0..3$, $0.5205\%$ for electrons), plus the exact bi-Maxwellian entropy correction factor $g(x) = 1/((1-\frac{2}{3}x)(1+\frac{1}{3}x)) \ge 8/9$ (minimum at $x=-3/4$).
3. **Theorem 3 (Exact rational VAR(1) & reservoirs):** Solves the discrete Lyapunov covariance equation exactly in $\mathbb{Q}$ (`v_ss = 27/133`, `E[vis] = 25497/5320` $\in [4.79266917, 4.79266918]$), derives closed-form Esscher-tilted expectations for `reconnection_reservoir` using `Cov(s_{i+1}, x_{i+1}) = v_sx` ($\mathbb{E}[Q_{\mathrm{mag}}(0)] \in [0.854013750, 0.854013751]$; heavy tail with excess kurtosis $\in [530.9468, 530.9469]$), and computes exact stationary probabilities for formal $p_\perp \le 0$ firehose-ceiling and wall-vs-mirror-proxy ordering events (not evolved-anisotropy exceedance or physical mirror-instability rates).
4. **Theorem 4 (Clamped scaling, crossing $\tau_\ast$, and literature audit):** Gives exact closed-form clamped anisotropy work using `Cov(x_{i+1}, d_i) = +(dt/2) Var(d_i) = -Cov(x_i, d_i) > 0` with lognormal Jensen factors ($J(1) \in [2.063184, 2.063185]$ vs. $J(0.40) \in [1.122861, 1.122862]$), positive floor $\lim_{\tau\to 0^+}(Q_i/Q_e)_{\mathrm{clamp}} \in [0.7235710, 0.7235711]$, certified crossing $\tau_\ast^{\mathrm{disc}} \in [0.10921405, 0.10921406]$ (shifted roughly $4\times$ by finite-$\nu$ lag and $\nu=155$ saturation), and comparison against Sharma et al. (2007), Kawazura et al. (2019, 2020, 2022), and Gorbunov et al. (2025). Documents the citation mismatch in `arXiv:2110.12434v2` Sec. 5 (citing "(14) of [Kawazura2019]" instead of Eq. (14) of [Kawazura2020]).
5. **Theorem 5 (8,192-row archive audit & pure-Python replay):** Verifies raw and gzipped SHA-256 digests, zero failures, exact CRN pairing invariance across all 8,192 rows, and pure-Python `MT19937-64` + libstdc++ Marsaglia-polar replay of `rep = 0, 198, 419, 593` (`max_rel_err = 4.73e-09`, `max |resid| = 3.60e-13`), confirming 317 timesteps with $p_{\parallel,i} \le 0$ at `rep=419`, $a=0$, and reporting evolved-anisotropy and pressure-based mirror diagnostics alongside wall-ordering frequencies.

## Verification

Requires Python 3 and `python-flint` (`flint.arb`). No C++ compiler is needed.

```sh
sh verify.sh
```

`sh verify.sh` runs in ~2.4 seconds, checks all five theorems and all four compressed shards, and prints `SUMMARY_JSON` ending with `"status": "PASS"`. Its output matches `check_output.txt` byte-for-byte.

## Files

- `README.md` — overview and reproduction instructions
- `proof.md` — complete proofs, literature audit, distinctness note, and 10-item physical-gap checklist
- `verify.py` — independent pure-Python + 120-digit FLINT `arb` verifier (outward rounding via `arf.man_exp()`)
- `verify.sh` — single-command verifier wrapper
- `check_output.txt` — exact stdout of `sh verify.sh`
- `log.md` — chronological research and verification log
- `candidate.json` — machine-readable summary and SHA-256 manifest
- `data/results_0.json.gz` .. `data/results_3.json.gz` — gzipped benchmark archive (8,192 rows total)

## Honest Limits

This partial result does **not** perform global 3D GRMHD or shearing-box fully kinetic PIC simulations at astrophysical scale separation, does not evolve coupled two-temperature relativistic electrons with radiative cooling, and does not resolve the full open astrophysical question of $Q_i/Q_e$ in M87* or Sgr A*. It is distinct from **PC-14713** (`#3976`, frozen-pressure deterministic periodic pumping) and **PC-755** (`#565`, general weakly collisional turbulence heating ratio).

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
