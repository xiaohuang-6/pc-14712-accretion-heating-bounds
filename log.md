# Research and Verification Log — PC-014712

Chronological summary of checks, derivations, and verification runs (no private paths or internal identifiers included).

1. **Duplicate and distinctness check (live GitHub + accepted catalogue).**
   - Searched `OpenRSI-Foundation/physics-commons` (all states) for `PC-14712`, `PC-014712`, `14712`, `PC-755`, `electron heating`, `ion heating`, `accretion`, `gyrokinetic`, `hot accretion`, `anisotropic`, `reconnection`, `Kawazura`, `PC-000755`, and `PC-14713`.
   - Zero issues found for `PC-14712` / `PC-014712`.
   - Identified **PC-14713** (`#3976`, open, `needs-review`) as a sister problem addressing deterministic periodic pumping with frozen pressures and identical pointwise stress-limit ratios; verified our multi-channel stochastic/closure/envelope/literature scope is distinct.
   - Identified **PC-755** (`#565`, open challenge, `challenge-upheld`) as general weakly collisional turbulence heating partition referencing Kawazura, Barnes & Schekochihin (PNAS 2019).
   - Confirmed no matching entries for `14712` in the accepted catalogue or current submission manifest.

2. **Benchmark code and archive audit.**
   - Read the problem specification, `README.md`, and `solve.cpp` (`anis()`).
   - Identified key structural properties and defects:
     - RNG seed `1000003 * pc + rep` omits `case`, creating exact common-random-number pairing across all 8 cases.
     - `reconnection_reservoir` and `cascade_reservoir` are completely decoupled post-hoc diagnostics with zero back-reaction or species assignment; `b=0` vs `b=1` multiplies `Qmag` by exactly $4$ without altering `H_e`, `H_i`, `W_e`, `W_i`, `share`, or `cascade_reservoir`.
     - Backward-Euler update for $\delta_j$ introduces a strictly positive numerical-dissipation term $(\delta_{j,i+1}-\delta_{j,i})^2/(6p_j)$ alongside the boundary free-energy term $\Delta F_j$.
     - Exogenous Gaussian `(strain, logB)` process lacks magneto-immutable back-reaction; `p_0=1, p_1=tau` are thermostatted constants; mirror and oblique-firehose limits are omitted; linearized CGL drops $-\Delta p\,\dot{b}$; scattering rate is capped at `nu_target = 155`.
   - Verified zero private tokens across all four raw result files, compressed them deterministically (`mtime=0`) into `data/results_0..3.json.gz`, and recorded both raw and gzipped SHA-256 digests.
   - Verified bit-for-bit C++ replay on task 0 (`rep=0..3`, cases `0,1`, zero diff).
   - Ran a 1,024-realization diagnostic scan in C++ (scratch workspace) finding:
     - Electrons: `mean_dnum = 0.06017475`, `mean_dF = -0.00009867`, `reps_thrUnph = 73`, `mean_wpos = 4.060884`, `mean_wneg = 7.499617`, `mean_nucap = 0.008813`, `x_range = [-2.464981, 0.593363]`.
     - Ions `a=0`: `reps_negPp = 1` (`rep=419`, 317 steps), `reps_thrUnph = 721`, `mean_dnum = 0.04934092`, `mean_dF = -0.00009402`, `mean_wpos = 5.229247`, `mean_wneg = 4.652499`, `mean_nucap = 0.000757`, `x_range = [-2.801750, 1.733935]`.
     - Ions `a=1`: `reps_negPp = 0`, `reps_thrUnph = 73`, `mean_dnum = 0.08993286`, `mean_dF = -0.00004797`, `mean_wpos = 11.41391`, `mean_wneg = 6.739244`, `mean_nucap = 0.008048`, `x_range = [-2.154598, 1.122786]`.
     - Ions `a=2`: `reps_negPp = 0`, `reps_thrUnph = 3`, `mean_dnum = 0.1710458`, `mean_dF = -0.00004294`, `mean_wpos = 24.59511`, `mean_wneg = 9.718977`, `mean_nucap = 0.045725`, `x_range = [-1.488035, 0.726264]`.
     - Ions `a=3`: `reps_negPp = 0`, `reps_thrUnph = 0`, `mean_dnum = 0.3410074`, `mean_dF = +0.00002974`, `mean_wpos = 52.94992`, `mean_wneg = 15.75655`, `mean_nucap = 0.144913`, `x_range = [-0.909197, 0.469794]`.
     - Zero realizations reached $p_{\perp,j} \le 0$ ($x_j \le -3$).

3. **Primary literature verification.**
   - Verified metadata via OpenAlex API and arXiv API for all 7 problem sources plus Kawazura et al. (2019, 2020) and Sharma et al. (2007). Live HTTP-checked every DOI/arXiv URL (15/18 returned HTTP 200 directly; the 3 publisher-bot HTTP 403 DOIs for MNRAS and PNAS were verified HTTP 200 via OpenAlex and their HTTP-200 arXiv counterparts `1803.08757`, `1901.04504`, `1807.07702`).
   - Downloaded and read primary LaTeX sources for `2110.12434v2`, `2207.05189v2`, `2410.02872v2`, `2303.00468v2`, `1807.07702v2`, `2004.04922v2`, `astro-ph/0703572v3`, `1901.04504v2`, and `1803.08757`.
   - Caught exact equation numbers in Sharma et al. (2007) (Eqs. (9)–(13)), Gorbunov et al. (2025) (Eqs. (6)–(8)), Kawazura et al. (2019) (Eq. (2)), and Kawazura et al. (2020) (Eq. (14)).
   - Caught and verified two source discrepancies: (i) sign typo in $A_{xy}$ definition after Eq. (6) of `2410.02872v2` (plus minor $\kappa_{23}$ vs. $\kappa_{32}$ subscript typo in Sec. 3.2), and (ii) mis-citation of `(14) of [Kawazura2019]` instead of `(14) of [Kawazura2020]` in Sec. 5 of `2110.12434v2`.

4. **Analytical derivations and verifier hardening.**
   - Derived Theorems 1–5 and implemented pure-Python `verify.py` using `fractions.Fraction` for exact rational identities/Lyapunov solution and `flint.arb` (120 dps) with exact `arf.man_exp()` dyadic integer floor/ceiling outward rounding.
   - Caught and fixed one assertion typo in the initial draft (`Fraction(9, 4)` -> `Fraction(45, 2)` for `0.03 * 750`).
   - Replaced remaining `float()` display formatting inside Theorem 1/4 interval strings with exact outward decimal tokens via `fmt_outward_interval` and `arb_exact_union_enclosure`.
   - Verified pure-Python `MT19937-64` + libstdc++ Marsaglia-polar normal order (returning `y*mult` before `x*mult`), matching archived 9-digit JSON fields with `max_rel_err = 4.73e-09`.
   - Executed `sh verify.sh > check_output.txt` cleanly (`exit 0`, ~2.4 s, `SUMMARY_JSON "status": "PASS"`).

5. **Independent referee audit fixes.**
   - Corrected the discrete time-index pairing for `mag_{i+1} = exp(2 x_{i+1})/beta` in Theorems 3 and 4:
     - Theorem 3: `Qmag` couples `(s_{i+1}, x_{i+1})` with exact `Cov(s_{i+1}, x_{i+1}) = g*a*v_sx + dt*v_ss = v_sx`, updating `mu_tilt in [0.390425634, 0.390425635]`, `E[Qmag(b=0)] in [0.854013750, 0.854013751]`, `E[Qmag(b=1)] in [3.41605500, 3.41605501]`, and `z_Qmag = +0.8567`.
     - Theorem 4: clamped work couples `(x_{i+1}, d_i)` with exact `Cov(x_{i+1}, d_i) = +(dt/2)*Var(d_i) = -Cov(x_i, d_i) > 0`, updating `We_clamp in [10.700083, 10.700084]`, `floor in [0.7235710, 0.7235711]`, `tau_star_disc in [0.10921405, 0.10921406]`, `Te/Ti* in [9.156330, 9.156331]`, and all four `Wi_clamp` / `Qi/Qe_clamp` table entries.
   - Fixed Theorem 1 polytope commentary (`34.91` at `a=1`, `36.89` at `a=3`), computed `undetermined_majority` directly from `arb` balls, removed the trivial `* 0` assertion in Theorem 2, evaluated `g(x)` at the exact scan extrema `-2.8017496` and `-2.4649813`, separated ion (`0.495%–0.499%`) vs. electron (`0.5205%`) `mean_dnum/mean_W` fractions, clarified initial `rho_{i,0}/rho_{e,0} ~ 3.3` in Gorbunov et al. (2025) Sec. 2.2, renamed `Sh07 fit` to `Sh07 scaling`, and clarified isotropic/large-$\beta$ mirror proxies.
   - Re-ran `sh verify.sh > check_output.txt`, byte-identical replay, privacy/whitespace checks, and all 6 tamper tests (`PASS`).
