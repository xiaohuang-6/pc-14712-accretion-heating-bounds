# Certified Multi-Channel Energy-Budget Bounds, Discrete-Time Closure Analysis, Literature Audit, and 8,192-Row Replay for PC-014712

**Problem:** PC-014712 (*How is heat divided between ions and electrons in hot accretion-flow turbulence?*)
**Claim type:** `partial_result`
**Verification script:** `sh verify.sh` (pure Python + FLINT `arb` at 120 decimal digits; exact outward decimal rounding via `arf.man_exp()`; reproducible output in `check_output.txt`).

---

## 0. Scope, Distinctness, and Duplicate Check

This submission is strictly scoped as a **partial result** addressing:
1. Exact multi-channel energy-budget identities (including the exact shearing-box electric shear stress and full kinetic particle stress, and their magnetic-stress/gyrotropic reduction), sharp double-counting distortion bounds (distinguishing a once-duplicated subset from independently added contamination), and conditional proxy-model partition envelopes for the ion-to-electron heating ratio $Q_i/Q_e$ (and electron share $f_e = Q_e/(Q_i+Q_e)$) across pressure-anisotropy work, magnetic reconnection, and turbulent-cascade dissipation.
2. Exact analytical theory and defect audit of the reduced synthetic Lagrangian two-species closure benchmark (`solve.cpp` `anis()`), together with a complete SHA-256 and CRN-invariance audit of its 8,192-row archive (`data/results_0..3.json.gz`) and pure-Python `MT19937-64` replay of extremal realizations.
3. Cross-checked audit of the primary plasma-astrophysics literature (including verified equation/sign/citation discrepancies in arXiv LaTeX sources) and explicit separation from adjacent problems.

**Distinctness from related Physics Commons problems (checked against live GitHub issues and the accepted catalogue):**
- **PC-014712:** No prior solution issues found for `PC-14712` / `PC-014712` (or `14712`).
- **PC-14713** (open submission `#3976`, *Electron share of anisotropic viscous heating in hot accretion flows*): Studies a deterministic cyclical magnetic-pumping model with frozen pressures and instantaneous two-sided regulation, proving a paired-excursion formula showing that identical pointwise stress-limit ratios and one-time $(B, \mathrm{d}\ln B/\mathrm{d}t)$ marginals can reverse the majority heated species. Although the benchmark script shares the same `anis()` driver (fixing $\beta_{e,\mathrm{ref}}=100$ here instead of varying $\beta_{e,\mathrm{ref}}\in\{30,300\}$ and adding decoupled reconnection/cascade proxy reservoirs), the present work proves distinct stochastic-process, discrete-dissipation, non-double-counting envelope, and literature-audit theorems for the multi-channel accretion problem.
- **PC-755** (open challenge `#565`, *Ion versus electron heating by weakly collisional plasma turbulence*): Concerns general weakly collisional turbulence heating partition (highlighting Kawazura, Barnes & Schekochihin, PNAS 2019), without black-hole MRI shear work, pressure-anisotropy/reconnection/cascade overlap accounting, or the PC-014712 closure audit.

**What this submission does NOT do:** It does not perform global 3D GRMHD or shearing-box fully kinetic PIC / hybrid-kinetic MRI simulations at astrophysical scale separation ($\omega_{c,i}/\Omega_0 \sim 10^7\text{--}10^9$), does not solve self-consistent relativistic two-temperature electron thermodynamics with radiative cooling, and does not determine the true physical value of $Q_i/Q_e$ in M87* or Sgr A*.

---

## 1. Theorem 1 — Shearing-Box Energy Balance, Overlap Identity, Double-Counting Bounds, and Conditional Proxy Envelopes

### 1.1 Exact Shearing-Box Conservation and Overlap Identity

Consider a quasi-neutral ion-electron plasma ($s \in \{i, e\}$, $n_i = n_e = n$, $q_i = -q_e = e$) in a local Keplerian shearing box with background shear $\mathbf{v}_s(x) = -s\Omega_0 x\,\hat{\mathbf{e}}_y$ ($s = 3/2$), periodic in $(y, z)$ and shearing-periodic in $x$ (or in shearing coordinates, where the background shear is subtracted from particle velocities and electromagnetic field evolution carries explicit $-s\Omega_0 B_x\hat{\mathbf{e}}_y$ and $-s\Omega_0 E_x\hat{\mathbf{e}}_y$ source terms). Decompose each species' full (in general non-gyrotropic) nonrelativistic pressure tensor $\mathbf{P}_s = m_s \int \mathbf{w}_s\mathbf{w}_s f_s\,\mathrm{d}^3\mathbf{w}_s$ into gyrotropic and agyrotropic parts as
$$\mathbf{P}_s = p_{\perp,s}\mathbb{I} + (p_{\parallel,s} - p_{\perp,s})\hat{\mathbf{b}}\hat{\mathbf{b}} + \mathbf{\Pi}_s^{\mathrm{ag}} = p_{\perp,s}\mathbb{I} - \Delta p_s\,\hat{\mathbf{b}}\hat{\mathbf{b}} + \mathbf{\Pi}_s^{\mathrm{ag}},$$
where $p_{\parallel,s} = \mathbf{P}_s : \hat{\mathbf{b}}\hat{\mathbf{b}}$, $p_{\perp,s} = \frac{1}{2}\mathbf{P}_s : (\mathbb{I} - \hat{\mathbf{b}}\hat{\mathbf{b}})$, isotropic pressure $p_s = (2p_{\perp,s} + p_{\parallel,s})/3$, pressure anisotropy $\Delta p_s \equiv p_{\perp,s} - p_{\parallel,s}$, and the symmetric traceless agyrotropic tensor $\mathbf{\Pi}_s^{\mathrm{ag}}$ satisfies $\mathbf{\Pi}_s^{\mathrm{ag}} : \hat{\mathbf{b}}\hat{\mathbf{b}} = 0$ and $\mathrm{tr}(\mathbf{\Pi}_s^{\mathrm{ag}}) = 0$.

1. **Exact electromagnetic + full kinetic particle stress balance, and its magnetic-stress/gyrotropic reduction.**
   The full electromagnetic Maxwell stress tensor in Gaussian units is
   $$\mathbf{T}_{\mathrm{EM}} = \frac{B^2 + E^2}{8\pi}\mathbb{I} - \frac{\mathbf{B}\mathbf{B} + \mathbf{E}\mathbf{E}}{4\pi},$$
   whose $xy$ component is $M_{xy} + E_{xy}$, containing both the magnetic and electric shear stresses
   $$M_{xy} = -\frac{B_x B_y}{4\pi}, \qquad E_{xy} = -\frac{E_x E_y}{4\pi}.$$
   For each particle species $s$ with relativistic 4-velocity $\mathbf{u} = \gamma\mathbf{v}$ (relative to the background shear; $\gamma = \sqrt{1 + u^2/c^2}$) and kinetic energy density $\mathcal{E}_s = \int m_s c^2 (\gamma - 1) f_s\,\mathrm{d}^3\mathbf{u}$, the full kinetic particle stress tensor is
   $$\mathbf{\Pi}_s^{\mathrm{kin}} = m_s \int \frac{\mathbf{u}\mathbf{u}}{\gamma} f_s\,\mathrm{d}^3\mathbf{u}.$$
   In the exact 2D shearing-coordinate kinetic shearing-box (KSB-SC) system of Bacchini et al. (2022, ApJ **938**, 86, `arXiv:2206.07061v1`, Appendix C, Eqs. (C1)–(C3) and (C7)–(C10); restoring $m_s$ and $c$ explicitly as in Gorbunov et al. 2025, Eq. (7), since Bacchini et al. write Eqs. (C1)–(C3) with $c = 1$ and omit $m_p$ in Eq. (C9)), dotting Faraday's law $\partial_t\mathbf{B} = -c\nabla\times\mathbf{E} - s\Omega_0 B_x\hat{\mathbf{e}}_y$, Ampère's law $\partial_t\mathbf{E} = c\nabla\times\mathbf{B} - s\Omega_0 E_x\hat{\mathbf{e}}_y - 4\pi\mathbf{J}$, and the particle momentum equation $\mathrm{d}\mathbf{u}/\mathrm{d}t = (q_s/m_s)(\mathbf{E} + \mathbf{u}\times\mathbf{B}/(c\gamma)) + 2\mathbf{u}\times\mathbf{\Omega}_0 + s\Omega_0 u_x\hat{\mathbf{e}}_y$ with $\mathbf{B}/(4\pi)$, $\mathbf{E}/(4\pi)$, and $m_s\mathbf{u}/\gamma$ yields exact cancellation of $\mathbf{E}\cdot\mathbf{J}$ against $\sum_s \mathbf{E}\cdot\mathbf{J}_s$ and box-averaged conservation (periodic divergences vanish):
   $$\frac{\mathrm{d}}{\mathrm{d}t}\left\langle \mathcal{E}_i + \mathcal{E}_e + \frac{B^2 + E^2}{8\pi}\right\rangle = W_{\mathrm{MRI}}^{\mathrm{exact}} \equiv s\Omega_0 \left\langle M_{xy} + E_{xy} + \sum_s \Pi_{s,xy}^{\mathrm{kin}} \right\rangle.$$
   (In 3D orbital-advection shearing-coordinate formulations with $v_s^2 \ll c^2$, the same stress power governs the energy budget up to the neglected $O(v_s^2/c^2)$ inertial and orbital-advection terms.)

   In the **nonrelativistic** limit ($\gamma \to 1$, $\mathbf{v} = \mathbf{u}_s + \mathbf{w}_s$ with bulk velocity $\mathbf{u}_s$ relative to the background shear and $\int \mathbf{w}_s f_s\,\mathrm{d}^3\mathbf{w}_s = 0$), the full kinetic particle stress decomposes exactly as
   $$\sum_s \mathbf{\Pi}_s^{\mathrm{kin}} = \sum_s \left(\rho_s \mathbf{u}_s \mathbf{u}_s + \mathbf{P}_s\right) = \sum_s \rho_s \mathbf{u}_s \mathbf{u}_s + \left(\sum_s p_{\perp,s}\right)\mathbb{I} - \left(\sum_s \Delta p_s\right)\hat{\mathbf{b}}\hat{\mathbf{b}} + \sum_s \mathbf{\Pi}_s^{\mathrm{ag}},$$
   so its $xy$ component is $R_{xy} + A_{xy} + A_{xy}^{\mathrm{ag}}$, where
   $$A_{xy} = -\sum_s \frac{\Delta p_s}{B^2} B_x B_y = +\sum_s \frac{p_{\parallel,s} - p_{\perp,s}}{B^2} B_x B_y, \qquad A_{xy}^{\mathrm{ag}} = \sum_s \Pi_{s,xy}^{\mathrm{ag}}, \qquad R_{xy} = \sum_s \rho_s u_{x,s} u_{y,s}.$$
   Since $\nabla\mathbf{v}_s = -s\Omega_0 \hat{\mathbf{e}}_x\hat{\mathbf{e}}_y$ (with $(\nabla\mathbf{v}_s)_{ij} = \partial_i v_{s,j}$), $\hat{\mathbf{b}}\hat{\mathbf{b}} : \nabla\mathbf{v}_s = -s\Omega_0 b_x b_y$, and the full background-shear pressure work equals
   $$-\sum_s \mathbf{P}_s : \nabla\mathbf{v}_s = \sum_s \Delta p_s (\hat{\mathbf{b}}\hat{\mathbf{b}} : \nabla\mathbf{v}_s) - \sum_s \mathbf{\Pi}_s^{\mathrm{ag}} : \nabla\mathbf{v}_s = s\Omega_0\left(A_{xy} + A_{xy}^{\mathrm{ag}}\right).$$
   Only under the **nonrelativistic, magnetic-stress, and gyrotropic approximation** — neglecting the electric shear stress $E_{xy} = -E_x E_y/(4\pi)$ (which is $O(v^2/c^2)\,M_{xy}$ for nonrelativistic inductive fields $\mathbf{E} \sim -(\mathbf{u}/c)\times\mathbf{B}$, though not negligible in relativistic or strongly non-ideal reconnection layers), setting $\gamma \to 1$, and neglecting the agyrotropic stress $A_{xy}^{\mathrm{ag}}$ — does $W_{\mathrm{MRI}}^{\mathrm{exact}}$ reduce to the approximate balance
   $$W_{\mathrm{MRI}} \approx s\Omega_0 \langle M_{xy} + A_{xy} + R_{xy} \rangle.$$
   *(Verified sign discrepancy in arXiv:2410.02872v2 for the gyrotropic stress $A_{xy}$:)* In the paragraph immediately following Eq. (6) of Gorbunov et al. (2025) (arXiv:2410.02872v2, line 158), $A_{xy}$ is written as $-\sum_j (p_{\parallel,j}-p_{\perp,j}) B_x B_y / B^2$. At the concrete state $p_\perp = 2$, $p_\parallel = 1$, $b_x b_y = -1/2$, $B^2/(4\pi) = 1$, $s\Omega_0 = 3/2$ (mirror-side anisotropy with Keplerian trailing field lines $B_x B_y < 0$), $M_{xy} = +1/2$ and the true gyrotropic anisotropic stress is $A_{xy}^{\mathrm{true}} = +1/2 > 0$ (matching Kempski et al. 2019, arXiv:1901.04504v2, $T_A = -\langle (\Delta p/B^2) B_x B_y\rangle/(S^2 L_z^2)$ and $\Delta p_s (\hat{\mathbf{b}}\hat{\mathbf{b}}:\nabla\mathbf{v}_s) = s\Omega_0 A_{xy}^{\mathrm{true}} = +3/4$), whereas the written sign gives $A_{xy}^{\mathrm{typo}} = -1/2 < 0$ and $s\Omega_0 A_{xy}^{\mathrm{typo}} = -3/4$. The exact electromagnetic/kinetic stress identities (including $E_{xy}$, $\mathbf{\Pi}_s^{\mathrm{ag}}$, and relativistic $\gamma^{-1}$), the magnetic/gyrotropic reduction, and the $A_{xy}$ sign counterexample are all verified in exact rational arithmetic in `verify.py`.

2. **Exact non-ideal overlap defect between anisotropy work and reconnection/compression.**
   Let $\mathbf{u}_{s,\mathrm{tot}} = \mathbf{v}_s + \mathbf{u}_s$ denote the total species bulk velocity (including background shear $\mathbf{v}_s$), with random velocity $\mathbf{w}_s = \mathbf{v} - \mathbf{u}_s$ ($\int \mathbf{w}_s f_s\,\mathrm{d}^3\mathbf{v} = 0$), internal energy density $U_s = \int \frac{1}{2}m_s w_s^2 f_s\,\mathrm{d}^3\mathbf{v} = \frac{3}{2}p_s$, and heat flux $\mathbf{q}_s = \int \frac{1}{2}m_s w_s^2 \mathbf{w}_s f_s\,\mathrm{d}^3\mathbf{v}$. Taking the exact un-filtered second peculiar-velocity moment $\int \frac{1}{2}m_s w_s^2(\cdots)\,\mathrm{d}^3\mathbf{v}$ of the nonrelativistic Vlasov–collision equation gives
   $$\frac{\partial U_s}{\partial t} + \nabla\cdot(U_s \mathbf{u}_{s,\mathrm{tot}} + \mathbf{q}_s) = -\mathbf{P}_s : \nabla\mathbf{u}_{s,\mathrm{tot}} + Q_{s,\mathrm{coll}},$$
   where $Q_{s,\mathrm{coll}} = \int \frac{1}{2}m_s w_s^2 C_s[f]\,\mathrm{d}^3\mathbf{v}$ ($Q_{s,\mathrm{coll}} = 0$ in the strictly collisionless Vlasov limit). The electric-field, magnetic Lorentz, and Coriolis terms vanish identically from this exact second peculiar moment (since $\int \mathbf{w}_s f_s\,\mathrm{d}^3\mathbf{v} = 0$ and $\mathbf{w}_s\cdot(\mathbf{w}_s\times\mathbf{B}) = \mathbf{w}_s\cdot(\mathbf{w}_s\times\mathbf{\Omega}_0) = 0$), while the background-shear forcing $+s\Omega_0 P_{s,xy}$ combines with $-\mathbf{P}_s:\nabla\mathbf{u}_s$ into $-\mathbf{P}_s:\nabla\mathbf{u}_{s,\mathrm{tot}}$ (verified rationally on a centered discrete velocity distribution in `verify.py`). No extra $\mathcal{D}_{s,\mathrm{kin}}$ term appears in the exact un-filtered moment; an effective kinetic dissipation term arises only after coarse-graining/filtering, adding a subgrid/hypercollisional operator, or through numerical dissipation. In strictly collisionless turbulence, irreversible energization proceeds by transferring energy from fields to bulk flows ($\mathbf{E}\cdot\mathbf{J}_s$), across scales, and into internal energy through pressure-strain ($-\mathbf{P}_s : \nabla\mathbf{u}_{s,\mathrm{tot}}$) and fine velocity-space phase mixing.

   Decomposing the full pressure tensor gives the exact contraction identity (verified rationally in `verify.py`)
   $$-\mathbf{P}_s : \nabla\mathbf{u}_{s,\mathrm{tot}} = -p_s (\nabla\cdot\mathbf{u}_{s,\mathrm{tot}}) + \Delta p_s \left(\hat{\mathbf{b}}\hat{\mathbf{b}} : \nabla\mathbf{u}_{s,\mathrm{tot}} - \frac{1}{3}\nabla\cdot\mathbf{u}_{s,\mathrm{tot}}\right) - \mathbf{\Pi}_s^{\mathrm{ag}} : \nabla\mathbf{u}_{s,\mathrm{tot}},$$
   which reduces to the gyrotropic form when $\mathbf{\Pi}_s^{\mathrm{ag}} = 0$. By contrast, Faraday's law with generalized Ohm's law $\mathbf{E} + \frac{\mathbf{u}_{s,\mathrm{tot}}}{c}\times\mathbf{B} = \mathbf{R}_s$ (equivalently $\mathbf{E}' + \frac{\mathbf{u}_s}{c}\times\mathbf{B} = \mathbf{R}_s$ in the shear-comoving frame with $\mathbf{E}' = \mathbf{E} + \frac{\mathbf{v}_s}{c}\times\mathbf{B}$) gives, with $\mathrm{d}_s/\mathrm{d}t = \partial_t + \mathbf{u}_{s,\mathrm{tot}}\cdot\nabla$,
   $$\frac{\mathrm{d}_s \ln B}{\mathrm{d}t} = \hat{\mathbf{b}}\hat{\mathbf{b}} : \nabla\mathbf{u}_{s,\mathrm{tot}} - \nabla\cdot\mathbf{u}_{s,\mathrm{tot}} - \frac{c\,\hat{\mathbf{b}}\cdot(\nabla\times\mathbf{R}_s)}{B}.$$
   Therefore, upon box-averaging, replacing $\langle \Delta p_s(\hat{\mathbf{b}}\hat{\mathbf{b}}:\nabla\mathbf{u}_{s,\mathrm{tot}} - \frac{1}{3}\nabla\cdot\mathbf{u}_{s,\mathrm{tot}})\rangle$ by $\langle \Delta p_s\,\mathrm{d}_s\ln B/\mathrm{d}t\rangle$ omits the exact overlap defect
   $$\Delta_{\mathrm{ov},s} = \left\langle \Delta p_s \left(\frac{2}{3}\nabla\cdot\mathbf{u}_{s,\mathrm{tot}} + \frac{c\,\hat{\mathbf{b}}\cdot(\nabla\times\mathbf{R}_s)}{B}\right)\right\rangle,$$
   satisfying the box-averaged identity
   $$\left\langle \Delta p_s \left(\hat{\mathbf{b}}\hat{\mathbf{b}}:\nabla\mathbf{u}_{s,\mathrm{tot}} - \frac{1}{3}\nabla\cdot\mathbf{u}_{s,\mathrm{tot}}\right)\right\rangle = \left\langle \Delta p_s\,\frac{\mathrm{d}_s\ln B}{\mathrm{d}t}\right\rangle + \Delta_{\mathrm{ov},s}.$$
   In incompressible ideal flow ($\nabla\cdot\mathbf{u}_{s,\mathrm{tot}} = 0$, $\mathbf{R}_s = 0$), $\Delta_{\mathrm{ov},s} = 0$ identically. In compressible, non-ideal, reconnecting MRI turbulence, the pointwise integrand is generally nonzero, **but the box-averaged defect $\Delta_{\mathrm{ov},s}$ need not be nonzero—it can vanish (or nearly vanish) by spatial/temporal cancellation** (an explicit two-cell cancellation example is verified in `verify.py`). However, $\Delta_{\mathrm{ov},s} = 0$ cannot be assumed a priori without measuring the correlation between $\Delta p_s$ and $\frac{2}{3}\nabla\cdot\mathbf{u}_{s,\mathrm{tot}} + c\,\hat{\mathbf{b}}\cdot(\nabla\times\mathbf{R}_s)/B$; whenever $\Delta_{\mathrm{ov},s} \ne 0$, naively summing $\langle \Delta p_s\,\mathrm{d}_s\ln B/\mathrm{d}t\rangle$, compressive work, and reconnection/non-ideal $\mathbf{E}\cdot\mathbf{J}$ heating double-counts or misattributes the shared conversion.

### 1.2 Double-Counting Distortion Bounds and Conditional Proxy-Model Partition Envelopes

Suppose total irreversible heating decomposes over a disjoint partition of conversion pathways as $Q_{\mathrm{tot}} = Q_a + Q_r + Q_c$ (pressure-anisotropy relaxation $a$, reconnection $r$, and turbulent cascade $c$), with nonnegative weights $w_a + w_r + w_c = 1$ and species electron shares $f_{e,k} = Q_{e,k}/Q_k \in [0, 1]$. Then
$$f_e = w_a f_{e,a} + w_r f_{e,r} + w_c f_{e,c}, \qquad \frac{Q_i}{Q_e} = \frac{1 - f_e}{f_e}.$$

- **Sharp double-counting bounds (subset duplication vs. independent contamination).**
  1. *Once-duplicated subset ($0 \le w \le 1$):* Suppose a subset $Q_d = w\,Q_{\mathrm{tot}}$ ($0 \le w \le 1$) of the true budget, with electron share $f_d \in [0, 1]$, is counted twice. Subset membership enforces $0 \le w f_d \le f_e$ and $0 \le w(1 - f_d) \le 1 - f_e$; equivalently, $f_e = (1 - w) f_{\mathrm{rem}} + w f_d$ where $f_{\mathrm{rem}} \in [0, 1]$ is the electron share of the non-duplicated remainder $(1 - w)Q_{\mathrm{tot}}$ (for $w = 1$, $f_e = f_d$). Then $f_e^{\mathrm{dbl}} = (f_e + w f_d)/(1 + w)$ satisfies
     $$|f_e^{\mathrm{dbl}} - f_e| = \frac{w|f_d - f_e|}{1 + w} = \frac{w(1 - w)}{1 + w}\,|f_d - f_{\mathrm{rem}}| \le \frac{w(1 - w)}{1 + w} \qquad (0 \le w \le 1).$$
     This bound is **sharp**: equality is attained at $(f_{\mathrm{rem}}, f_d) = (0, 1)$, i.e. $(f_e, f_d) = (w, 1)$ (giving $f_e^{\mathrm{dbl}} - f_e = +w(1-w)/(1+w)$), and at $(f_{\mathrm{rem}}, f_d) = (1, 0)$, i.e. $(f_e, f_d) = (1-w, 0)$ (giving $-w(1-w)/(1+w)$). It vanishes at both endpoints $w = 0$ (no duplication) and $w = 1$ (entire budget doubled, leaving $f_e$ invariant), and attains its global maximum
     $$\max_{w \in [0, 1]} \frac{w(1 - w)}{1 + w} = 3 - 2\sqrt{2} = (\sqrt{2} - 1)^2 \in [0.1715728, 0.1715729]$$
     uniquely at $w = \sqrt{2} - 1 \in [0.4142135, 0.4142136]$, since $(3 - 2\sqrt{2})(1 + w) - w(1 - w) = (w - (\sqrt{2} - 1))^2 \ge 0$.
  2. *Independently added contamination ($w_{\mathrm{cont}} \ge 0$):* If instead an *external* spurious contribution $w_{\mathrm{cont}} Q_{\mathrm{tot}}$ ($w_{\mathrm{cont}} \ge 0$) with arbitrary electron share $f_d \in [0, 1]$ is added to both numerator and denominator without the subset constraints $w_{\mathrm{cont}} f_d \le f_e$ and $w_{\mathrm{cont}}(1 - f_d) \le 1 - f_e$, then $f_e^{\mathrm{cont}} = (f_e + w_{\mathrm{cont}} f_d)/(1 + w_{\mathrm{cont}})$ satisfies the sharp bound
     $$|f_e^{\mathrm{cont}} - f_e| = \frac{w_{\mathrm{cont}}|f_d - f_e|}{1 + w_{\mathrm{cont}}} \le \frac{w_{\mathrm{cont}}}{1 + w_{\mathrm{cont}}} < w_{\mathrm{cont}} \qquad (w_{\mathrm{cont}} > 0).$$
     Sharpness at $(f_e, f_d) \in \{(0, 1), (1, 0)\}$ applies **only** to independently added contamination: for a once-duplicated subset with $w > 0$, those corners violate subset feasibility ($w f_d \le f_e$ or $w(1 - f_d) \le 1 - f_e$), and $w(1 - w)/(1 + w) < w/(1 + w)$ for all $0 < w \le 1$.

- **Conditional nature of the partition envelopes below.** Neither the synthetic PC-014712 benchmark nor the literature prescriptions compiled below establish a disjoint irreversible-heating budget with physically calibrated pathway weights and species shares by tracking field-to-flow work ($\mathbf{E}\cdot\mathbf{J}_s$), inter-scale energy transfer, and internal-energy conversion ($-\mathbf{P}_s:\nabla\mathbf{u}_{s,\mathrm{tot}}$ and collisional/velocity-space dissipation) in self-consistent kinetic MRI turbulence. Accordingly, both envelope calculations below are **conditional diagnostic bounds on the stated proxy assumptions**, not unconditional bounds on the physical value of $Q_i/Q_e$ in hot accretion flows.

- **Conditional disjoint-reservoir proxy envelopes on PC-014712 sample means.** *Proxy assumptions:* (i) treat the decoupled synthetic diagnostics $Q_a = \bar{H}_e + \bar{H}_i$ (subject to Theorem 2's backward-Euler numerical dissipation $D_{s,\mathrm{num}}$, linearized CGL, and frozen-pressure thermostat), $Q_r = \bar{Q}_{\mathrm{mag}}$, and $Q_c = \bar{Q}_{\mathrm{vis}}$ as a disjoint, exhaustive irreversible-heating budget $Q_{\mathrm{tot}} = Q_a + Q_r + Q_c$ with $\Delta_{\mathrm{ov},s} = 0$ and zero omitted channels (agyrotropic heating, electromagnetic/bulk kinetic storage drift, or cooling); (ii) plug in the empirical sample means as exact inputs (not population confidence intervals); and (iii) leave the unassigned species shares $(f_{e,r}, f_{e,c})$ free in $[0, 1]^2$. Under these proxy assumptions, exact linear-program envelopes (verified in FLINT `arb` 120 dps with strictly outward decimal rounding) give:

| Case | $(a, b)$ | $T_e/T_i$ | $f_e$ range | $Q_i/Q_e$ range | Majority species ambiguous? |
|---:|---:|---:|:---|:---|:---:|
| 0 | $(0,0)$ | $3$ | $[0.426159, 0.635647]$ | $[0.573200, 1.34654]$ | Yes |
| 1 | $(1,0)$ | $1$ | $[0.326559, 0.487087]$ | $[1.05302, 2.06224]$ | No |
| 2 | $(2,0)$ | $1/3$ | $[0.224193, 0.334401]$ | $[1.99042, 3.46043]$ | No |
| 3 | $(3,0)$ | $1/9$ | $[0.134477, 0.200584]$ | $[3.98546, 6.43618]$ | No |
| 4 | $(0,1)$ | $3$ | $[0.388686, 0.667686]$ | $[0.497710, 1.57278]$ | Yes |
| 5 | $(1,1)$ | $1$ | $[0.304093, 0.522373]$ | $[0.914343, 2.28847]$ | Yes |
| 6 | $(2,1)$ | $1/3$ | $[0.213371, 0.366531]$ | $[1.72828, 3.68666]$ | No |
| 7 | $(3,1)$ | $1/9$ | $[0.130507, 0.224186]$ | $[3.46058, 6.66241]$ | No |

  Conditional on these proxy assumptions, note the qualitative consequence at equal temperature ($a=1$, $T_e/T_i = 1$): varying only the burst multiplier $b=0 \to 1$ switches the majority-species verdict from ion-dominated ($Q_i/Q_e \ge 1.05302$) to **ambiguous** ($f_e \in [0.304093, 0.522373]$, $Q_i/Q_e \in [0.914343, 2.28847]$).

- **Conditional literature-anchored active-feedback proxy polytope ($a=1$).** Under active magneto-immutable feedback, Squire et al. (2023) report viscous heating fractions $\mathcal{H}_{\Delta p}/\varepsilon \approx 0.20\text{--}0.45$ and Kempski et al. (2019) report $\gtrsim 0.50$ at large $\mathrm{Re}$. *Additional proxy assumptions:* restrict weights to the heuristic convex polytope $w_a \in [0.20, 0.55]$, $w_r \in [0, 0.25]$, $w_c = 1 - w_a - w_r \ge 0.20$; fix $f_{e,a} = \bar{H}_e/(\bar{H}_e+\bar{H}_i)$ from the synthetic case-1 closure (not a calibrated kinetic simulation); bracket $f_{e,c} \in [1/38, 1/2]$ (conservatively spanning nonrelativistic gyrokinetic/reduced-MHD Kawazura et al. 2022 at $a=1$, where $1/(1+34.91)\approx 0.02785$—and $a=3$'s $1/(1+36.89)\approx 0.02639$—as well as the semirelativistic PIC fit of Gorbunov et al. 2025 Eq. (8) at $1/(1+1.841)\approx 0.352$, evaluated across distinct regimes); and leave $f_{e,r} \in [0, 1]$. Under these proxy assumptions, vertex enumeration gives exact outward-rounded extremal values
  $$f_e^{\min} \in [0.0922746, 0.0922747], \qquad f_e^{\max} \in [0.602800, 0.602801],$$
  illustrating that even within this assumed weight box, leaving the reconnection fraction $w_r$ and electron share $f_{e,r}$ uncalibrated fails to fix the sign of $Q_i - Q_e$.

---

## 2. Theorem 2 — Exact Discrete-Time Backward-Euler Dissipation, CGL Linearization, and Bi-Maxwellian Entropy Factor

In `solve.cpp` (`anis()`), each species $j \in \{0, 1\}$ ($p_0 = 1$, $p_1 = \tau = 3^{a-1}$, $\Delta t = 1/200$) evolves via
$$\delta_{j,i+1} = \frac{\delta_{j,i} + 3 p_j \Delta t\, d_i}{1 + \Delta t\, \nu_{j,i+1}},$$
accumulating $W_j = \sum_{i=N_0}^{N-1} w_{j,i}$ with $w_{j,i} = \Delta t\,\delta_{j,i+1} d_i$, and $H_j = \sum_{i=N_0}^{N-1} h_{j,i}$ with $h_{j,i} = \Delta t\,\nu_{j,i+1}\delta_{j,i+1}^2 / (3 p_j)$, for $N_0 = 50{,}000$ and $N = 200{,}000$ ($T_{\mathrm{win}} = 750$).

1. **Exact free-energy and numerical-dissipation identity.**
   Rewriting the step as $\delta_{j,i+1} - \delta_{j,i} = 3 p_j \Delta t\, d_i - \Delta t\,\nu_{j,i+1}\delta_{j,i+1}$, multiplying by $\delta_{j,i+1}/(3 p_j)$, and applying $a(a-b) = \frac{1}{2}(a^2 - b^2) + \frac{1}{2}(a-b)^2$ yields the exact step identity
   $$w_{j,i} - h_{j,i} = \frac{\delta_{j,i+1}^2 - \delta_{j,i}^2}{6 p_j} + \frac{(\delta_{j,i+1} - \delta_{j,i})^2}{6 p_j}.$$
   Summing over $i \in [N_0, N-1]$ gives
   $$W_j - H_j = \underbrace{\frac{\delta_{j,N}^2 - \delta_{j,N_0}^2}{6 p_j}}_{\Delta F_j} + \underbrace{\sum_{i=N_0}^{N-1} \frac{(\delta_{j,i+1} - \delta_{j,i})^2}{6 p_j}}_{D_{j,\mathrm{num}} \ge 0},$$
   with the equivalent quadratic expansion
   $$\frac{(\delta_{j,i+1}-\delta_{j,i})^2}{6 p_j} = \frac{3}{2} p_j \Delta t^2 d_i^2 - \Delta t\,\nu_{j,i+1} w_{j,i} + \frac{1}{2}\Delta t\,\nu_{j,i+1} h_{j,i}.$$
   Thus $W_j - H_j$ is **not** purely the boundary free-energy change $\Delta F_j$: it contains a strictly positive backward-Euler numerical dissipation bias $D_{j,\mathrm{num}}$, with $\overline{D}_{j,\mathrm{num}}/\overline{W}_j \approx 0.495\%\text{--}0.499\%$ ($\approx 0.50\%$) for ions across $a=0..3$ and $0.5205\%$ for electrons (e.g., $\overline{D}_{e,\mathrm{num}} = 0.060175$ and $\overline{\Delta F}_e = -0.000099$, so $D_{e,\mathrm{num}}$ equals $100.16\%$ of $\overline{W_e - H_e} = 0.060076$, slightly offset by the negative boundary mean).

2. **Exact linearized vs. nonlinear CGL coefficient.**
   Since $p_\perp = p + \frac{1}{3}\Delta p$ and $p_\parallel = p - \frac{2}{3}\Delta p$, exact incompressible CGL gives $\mathrm{d}(\Delta p)/\mathrm{d}t = (p_\perp + 2 p_\parallel)\dot{b} - \nu \Delta p = (3p - \Delta p)\dot{b} - \nu \Delta p$ (where $\dot{b} = \mathrm{d}\ln B/\mathrm{d}t$). The solver drops $-\Delta p\,\dot{b}$ and imposes an unmodeled isothermal thermostat removing $\Delta p\,\dot{b}$ from total thermal energy $\frac{3}{2}p$ to hold $p$ constant.

3. **Exact bi-Maxwellian entropy-production correction factor.**
   For a bi-Maxwellian at fixed $p$ with $x = \Delta p / p \in (-3, 3/2)$ (so $p_\perp > 0$ and $p_\parallel > 0$), the exact irreversible relaxation entropy-production power density $T\dot{s}_{\mathrm{irr}} = \nu p\,\Delta p^2 / (3 p_\parallel p_\perp)$ (with $n = 1$, $T = p$, and $\dot{s}_{\mathrm{irr}} = \nu \Delta p^2 / (3 p_\parallel p_\perp)$) differs from the linearized diagnostic $\nu \Delta p^2 / (3 p)$ by the dimensionless factor
   $$g(x) = \frac{1}{(1 - \frac{2}{3}x)(1 + \frac{1}{3}x)} = \frac{1}{1 - \frac{1}{3}x - \frac{2}{9}x^2} = \frac{1}{\frac{9}{8} - \frac{2}{9}(x + \frac{3}{4})^2}.$$
   Therefore $g(x) \ge 8/9$ for all physically realizable $x \in (-3, 3/2)$ (exact minimum $8/9$ at $x = -3/4$), and $g(x) \to +\infty$ as $x \to -3^+$ or $x \to (3/2)^-$. At the minimum observed anisotropies in the 1,024-realization diagnostic scan (`rep=419`: $x_{\min,e} = -2.4649813$, $x_{\min,i(a=0)} = -2.8017496$), $g(-2.4649813) \in [2.121301, 2.121302]$ and $g(-2.8017496) \in [5.276589, 5.276590]$; at `rep=419`, $a=0$ ions cross $x = 3/2$ ($p_{\parallel,i} \le 0$) for 317 timesteps (Theorem 5), where the bi-Maxwellian entropy ceases to exist.

---

## 3. Theorem 3 — Exact Rational VAR(1) Stationary Law, Closed-Form Reservoirs, and Tail Probabilities

In `solve.cpp`, the magnetic-field driver $(s_i, x_i) = (\mathrm{strain}_i, \log B_i)$ satisfies
$$s_{i+1} = a s_i + b + c G_i, \qquad d_i = s_{i+1} - \tfrac{2}{5} x_i, \qquad x_{i+1} = g x_i + \Delta t\, s_{i+1},$$
with exact rational constants $\Delta t = 1/200$, $a = 199/200$, $b = 1/2000$, $g = 499/500$, $c^2 = 81/40000$, and $G_i \stackrel{\mathrm{iid}}{\sim} \mathcal{N}(0, 1)$.

1. **Exact rational stationary moments.**
   Solving the discrete Lyapunov equation $\Sigma = A\Sigma A^T + Q$ with $A = \bigl[\begin{smallmatrix} a & 0 \\ a\Delta t & g \end{smallmatrix}\bigr]$ and $Q = c^2 \bigl[\begin{smallmatrix} 1 & \Delta t \\ \Delta t & \Delta t^2 \end{smallmatrix}\bigr]$ in exact `Fraction` arithmetic yields zero residual and:
   - $m_s = 1/10$, $m_x = 1/4$, $m_d = 0$;
   - $v_{ss} = \mathrm{Var}(s_i) = 27/133 \in [0.203007518, 0.203007519]$ (continuous-time OU limit: $81/400 = 0.2025$);
   - $v_{sx} = \mathrm{Cov}(s_i, x_i) \in [0.145212817, 0.145212818]$ (continuous: $81/560$);
   - $v_{xx} = \mathrm{Var}(x_i) \in [0.362125372, 0.362125373]$ (continuous: $81/224$);
   - $v_{dd} = \mathrm{Var}(d_i) \in [0.145358175, 0.145358176]$ (continuous: $81/560$);
   - $\mathrm{Cov}(x_i, d_i) = a v_{sx} - \frac{2}{5} v_{xx} = -\frac{\Delta t}{2} v_{dd} \in [-0.000363395440, -0.000363395439] < 0$, and $\mathrm{Cov}(x_{i+1}, d_i) = \mathrm{Cov}(x_i, d_i) + \Delta t\, v_{dd} = +\frac{\Delta t}{2} v_{dd} = -\mathrm{Cov}(x_i, d_i) \in [0.000363395439, 0.000363395440] > 0$ (continuous limit: $0$, an exact finite-$\Delta t$ discretization bias).

2. **Closed-form stationary reservoir expectations (Esscher tilting).**
   In `solve.cpp`, each loop iteration updates `strain` $\to s_{i+1}$, computes $d_i = s_{i+1} - \frac{2}{5}x_i$, updates `logB` $\to x_{i+1} = x_i + \Delta t\, d_i = g x_i + \Delta t\, s_{i+1}$, and evaluates $\mathrm{mag}_{i+1} = e^{2 x_{i+1}}/\beta$ ($\beta = 100$) *before* thresholding $\delta_{j,i+1}$ and accumulating $Q_{\mathrm{mag}}$ and $Q_{\mathrm{vis}}$ over $T_{\mathrm{win}} = 750$:
   - **Cascade reservoir:** exact rational $\mathbb{E}_{\mathrm{stat}}[Q_{\mathrm{vis}}] = \frac{3}{100} T_{\mathrm{win}}(m_s^2 + v_{ss}) = \frac{25497}{5320} \in [4.79266917, 4.79266918]$ (continuous limit: $153/32 = 4.78125$).
   - **Magnetic factor:** $\mathbb{E}_{\mathrm{stat}}[\mathrm{mag}_{i+1}] = \beta^{-1} e^{2 m_x + 2 v_{xx}} \in [0.0340161644, 0.0340161645]$.
   - **Reconnection reservoir:** Because $Q_{\mathrm{mag}}$ couples $s_{i+1}$ with $\mathrm{mag}_{i+1} = e^{2 x_{i+1}}/\beta$, and $(s_{i+1}, x_{i+1})$ is stationary jointly Gaussian with $\mathrm{Cov}(s_{i+1}, x_{i+1}) = g a v_{sx} + \Delta t\, v_{ss} = v_{sx}$, exponential tilting by $e^{2 x_{i+1}}$ shifts the mean of $s_{i+1}$ to $\mu_{\mathrm{tilt}} = m_s + 2 v_{sx} \in [0.390425634, 0.390425635]$. Writing $R(\mu, \sigma; k) = (\mu - k)\Phi((\mu-k)/\sigma) + \sigma\phi((\mu-k)/\sigma)$ and using $\max(|s|-k, 0) = \max(s-k, 0) + \max(-s-k, 0)$ ($k = 0.7 > 0$) gives
     $$\mathbb{E}_{\mathrm{stat}}[Q_{\mathrm{mag}}(b)] = c_b T_{\mathrm{win}}\,\mathbb{E}_{\mathrm{stat}}[\mathrm{mag}_{i+1}]\bigl[R(\mu_{\mathrm{tilt}}, \sigma_s; 0.7) + R(-\mu_{\mathrm{tilt}}, \sigma_s; 0.7)\bigr],$$
     with $c_0 = 1/2$, $c_1 = 2$, yielding $\mathbb{E}_{\mathrm{stat}}[Q_{\mathrm{mag}}(0)] \in [0.854013750, 0.854013751]$ and $\mathbb{E}_{\mathrm{stat}}[Q_{\mathrm{mag}}(1)] \in [3.41605500, 3.41605501]$.
   - **Empirical agreement:** Sample means ($\bar{Q}_{\mathrm{vis}} = 4.786006 \pm 0.008278$, $\bar{Q}_{\mathrm{mag}}(0) = 0.867257 \pm 0.015458$, $\bar{Q}_{\mathrm{mag}}(1) = 3.469027 \pm 0.061831$) give $z_{\mathrm{vis}} = -0.805$ and $z_{Q_{\mathrm{mag}}} = +0.857$.
   - **Heavy lognormal tail:** $\mathrm{mag}_{i+1}$ has $\mathrm{CV} \in [1.804641, 1.804642]$, skewness $\in [11.29115, 11.29116]$, and excess kurtosis $\in [530.9468, 530.9469]$ (explaining `rep=419`'s outlier $Q_{\mathrm{mag}}(0) = 9.985350$, over $11\times$ the mean).

3. **Exact realizability and mirror-instability crossover probabilities.**
   - **Formal $p_\perp \le 0$ firehose ceiling:** $2\,\mathrm{mag}_{i+1} \ge 3 p_j \iff x_{i+1} \ge \frac{1}{2}\ln(150 p_j)$ occurs with stationary probability:
     - $e$ ($p=1$) and $i$ ($a=1, p=1$): $[0.0000891905, 0.0000891906]$
     - $i$ ($a=0, p=1/3$): $[0.00229131, 0.00229132]$
     - $i$ ($a=2, p=3$): $[0.00000157617, 0.00000157618]$
     - $i$ ($a=3, p=9$): $[0.0000000124868, 0.0000000124869]$
   - **Omitted mirror threshold:** `solve.cpp` omits the ion mirror instability. The isotropic proxy $7/\beta_i$ for the fast-scattering mirror threshold $7/\beta_{\perp,i}$ (Sharma et al. 2007, Eq. (9)) lies below $0.45\,\beta_i^{-0.4}$ for $\beta_i > (7/0.45)^{5/3} \in [96.93394, 96.93395]$, holding with probabilities $[0.0963919, 0.0963920]$, $[0.348428, 0.348429]$, $[0.699600, 0.699601]$, $[0.924508, 0.924509]$ for $a = 0, 1, 2, 3$. The large-$\beta$ linearization $1/\beta_i$ of the mirror threshold $\frac{1}{2}(1 + \sqrt{1 + 4/\beta_{\parallel,i}}) - 1$ (cf. Gorbunov et al. 2025, Fig. 2 caption) crosses at $\beta_i \in [3.784244, 3.784245]$, holding with probabilities $0.9181, 0.9894, 0.9994, 0.99998$ across $a = 0, 1, 2, 3$.

---

## 4. Theorem 4 — Clamped-Limit Anisotropy Work, Crossing $\tau_\ast$, Jensen Enhancement, and Literature Prescription Audit

In the instantaneous two-sided clamped limit ($\Delta p_j = S_j p_j^{1-\alpha_j} \beta^{-\alpha_j} e^{2\alpha_j x_{i+1}}$ for $d_i > 0$ and $-2\beta^{-1} e^{2 x_{i+1}}$ for $d_i < 0$, matching `solve.cpp`'s use of `mag_{i+1}` with $(S_e,\alpha_e) = (0.18, 0.52)$ and $(S_i,\alpha_i) = (0.45, 0.40)$), Esscher tilting on the jointly Gaussian $(x_{i+1}, d_i)$ yields the exact closed-form stationary work
$$\mathbb{E}_{\mathrm{stat}}[W_j^{\mathrm{clamp}}] = T_{\mathrm{win}}\Bigl[A_{+,j}\,R(2\alpha_j \mathrm{Cov}(x_{i+1}, d_i), \sigma_d; 0) + A_{\mathrm{FH}}\,R(-2\,\mathrm{Cov}(x_{i+1}, d_i), \sigma_d; 0)\Bigr],$$
where $\mathrm{Cov}(x_{i+1}, d_i) = +\frac{\Delta t}{2} v_{dd} = -\mathrm{Cov}(x_i, d_i) > 0$, $A_{+,j} = S_j p_j^{1-\alpha_j} \beta^{-\alpha_j} e^{2\alpha_j m_x} J(\alpha_j)$, $A_{\mathrm{FH}} = 2\beta^{-1} e^{2 m_x} J(1)$, and $J(\alpha) = e^{2\alpha^2 v_{xx}}$ is the exact lognormal **Jensen enhancement factor**:
$$J(0.40) \in [1.122861, 1.122862], \qquad J(0.52) \in [1.216329, 1.216330], \qquad J(1.0) \in [2.063184, 2.063185].$$
The firehose wall receives nearly twice the lognormal amplification of the ion-cyclotron wall, strongly pulling $Q_i/Q_e$ downward relative to naive positive-threshold estimates.

**Exact monotonicity, positive floor, and unique crossing:**
- Since $\partial_\tau \mathbb{E}_{\mathrm{stat}}[W_i^{\mathrm{clamp}}(\tau)] \propto (1 - \alpha_i)\tau^{-\alpha_i} > 0$, $(Q_i/Q_e)_{\mathrm{clamp}}$ is strictly increasing in $\tau = T_i/T_e$.
- Unlike Sharma et al. (2007)'s $Q_i/Q_e \propto \tau^{1/2} \to 0$, the symmetric firehose wall enforces a strictly positive floor: $\lim_{\tau\to 0^+}(Q_i/Q_e)_{\mathrm{clamp}} = W_{e,-}^{\mathrm{clamp}}/W_e^{\mathrm{clamp}} \in [0.7235710, 0.7235711]$.
- Certified sign-change bisection (60 iterations in 120-digit `arb`) brackets the unique clamped equality crossing $(Q_i/Q_e)_{\mathrm{clamp}} = 1$ at
  $$\tau_\ast^{\mathrm{disc}} \in [0.10921405, 0.10921406] \quad \bigl((T_e/T_i)_\ast \in [9.156330, 9.156331]\bigr),$$
  slightly above $\tau_\ast^{\mathrm{cont}} \in [0.10914109, 0.10914110]$ in the continuous-time OU limit.
- **Dynamic finite-$\nu$ shift of the crossing:** In the actual `solve.cpp` dataset, $W_e^{\mathrm{clamp}} \in [10.700083, 10.700084]$ (`pos` $2.9578$, `neg` $7.7423$), while observed $\bar{W}_e = 11.5605$ ($1.0804\times$). Ions shift from **subcritical lag** ($\bar{W}_i/W_i^{\mathrm{clamp}} = 0.7309 < 1$ at $a=0$) to **overshoot & $\nu=155$ ceiling saturation** ($\bar{W}_i/W_i^{\mathrm{clamp}} = 1.3885 > 1$ at $a=3$, where $\nu_{\mathrm{target}} = 155$ triggers on $14.49\%$ of all steps). This shifts the observed majority-species crossing to $T_i/T_e \in (1/3, 1)$, roughly $4\times$ higher than $\tau_\ast^{\mathrm{disc}}$.

### Quantitative Comparison with Published Heating-Ratio Prescriptions ($\beta_e = 100$, $\beta_i = 100\,T_i/T_e$)

| $a$ | $T_i/T_e$ | $\beta_i$ | $(Q_i/Q_e)_{\mathrm{clamp}}$ | Obs. $\bar{H}_i/\bar{H}_e$ | Obs. $\bar{W}_i/W_i^{\mathrm{clamp}}$ | Toy pos.-thr. ratio | Sh07 Eq. (13) thr. | Sh07 scaling $3\sqrt{\tau}$ | K19 Eq. (2) | K22 Sec. 5 | G25 nonrel. extrap.* |
|---:|---:|---:|:---|:---:|:---:|:---|:---|:---|:---|:---|:---|
| 0 | $1/3$ | $33.33$ | $[1.263508, 1.263509]$ | $0.85497$ | $0.7309$ | $[2.24733, 2.24734]$ | $[2.33188, 2.33189]$ | $[1.73205, 1.73206]$ | $[28.1753, 28.1754]$ | $[30.1753, 30.1754]$ | $[3.73153, 3.73154]$ |
| 1 | $1$ | $100$ | $[1.767368, 1.767369]$ | $1.57066$ | $0.9599$ | $[4.34450, 4.34451]$ | $[4.26702, 4.26703]$ | $[2.99999, 3.00001]$ | $[32.9087, 32.9088]$ | $[34.9087, 34.9088]$ | $[4.52637, 4.52638]$ |
| 2 | $3$ | $300$ | $[2.741422, 2.741423]$ | $2.96885$ | $1.1698$ | $[8.39871, 8.39872]$ | $[7.80802, 7.80803]$ | $[5.19615, 5.19616]$ | $[34.4966, 34.4967]$ | $[36.4966, 36.4967]$ | $[5.45404, 5.45405]$ |
| 3 | $9$ | $900$ | $[4.624444, 4.624445]$ | $5.94460$ | $1.3885$ | $[16.2362, 16.2363]$ | $[14.2875, 14.2876]$ | $[8.99999, 9.00001]$ | $[34.8882, 34.8883]$ | $[36.8882, 36.8883]$ | $[6.55724, 6.55725]$ |

*\*Important caveat:* Gorbunov et al. (2025, Eq. (8)) was fitted to a semirelativistic 3D PIC MRI run with **initial** values $\theta_e \approx 19$, $\theta_i = 1/96$, and $\rho_{i,0}/\rho_{e,0} \approx 3.3$ (`arXiv:2410.02872v2`, Sec. 2.2) and turbulent $\beta_i \approx 10$ (Eq. (8) itself uses turbulent averages $\langle\rho_i\rangle/\langle\rho_e\rangle$). Evaluating Eq. (8) at the initial-ratio proxy $3.3$ and $\beta_i = 10$ gives $Q_i/Q_e \in [1.84105, 1.84106]$; plugging nonrelativistic $\rho_i/\rho_e = \sqrt{1836\,T_i/T_e}$ at $\beta_e=100$ extrapolates outside their simulated regime.

The empirical $\log_3$ scaling exponents of $\bar{H}_i/\bar{H}_e$ across successive $\tau$ triples are $[0.5536, 0.5795, 0.6320]$, converging toward and slightly exceeding the positive-threshold asymptotic exponent $1 - \alpha_i = 0.6$ due to $\nu = 155$ overshoot at $a=3$.

### Verified Literature Notes (Primary LaTeX Sources Read Directly)
1. **Kawazura et al. (2022), arXiv:2110.12434v2, Sec. 5 (label `e:prescription`, line 440):** States *"Substituting $P_{\mathrm{compr}}/P_{\mathrm{AW}} = 2$ in (14) of `\cite{Kawazura2019}`"*. In Kawazura, Barnes & Schekochihin (2019), arXiv:1807.07702v2 (PNAS 116, 771), the fitting formula has no $+ P_{\mathrm{compr}}/P_{\mathrm{AW}}$ term and is **Eq. (2)** (`\label{eq:fit}`), whereas the formula containing $+ P_{\mathrm{compr}}/P_{\mathrm{AW}}$ is **Eq. (14)** (`\label{e:prescription}`) of **Kawazura et al. (2020), arXiv:2004.04922v2 (Phys. Rev. X 10, 041050)**.
2. **Gorbunov et al. (2025), arXiv:2410.02872v2, text below Eq. (6) (line 158):** Written definition $A_{xy} \equiv -\sum_j (p_{\parallel,j}-p_{\perp,j}) B_x B_y / B^2$ has the opposite sign from the physical tension enhancement $-\sum_j (p_{\perp,j}-p_{\parallel,j}) B_x B_y / B^2 = +\sum_j (p_{\parallel,j}-p_{\perp,j}) B_x B_y / B^2$ (Theorem 1). Line 174 also contains a minor subscript typo $\kappa_{23}(1/\theta_j)$ immediately before defining $\kappa_{32}(x) = \mathcal{K}_3(x)/\mathcal{K}_2(x)$.
3. **Squire et al. (2023), arXiv:2303.00468v2, Fig. caption for `\label{fig: heating in all sims}`:** Explicitly notes that in *passive-$\Delta p$* simulations lacking back-reaction on the flow, viscous heating exceeds the total cascade rate $\varepsilon$ — the exact physical defect of `solve.cpp`'s exogenous `(strain, logB)` driver.
4. **Sharma et al. (2007), arXiv:astro-ph/0703572v3, Eqs. (9)–(13):** Actual WHAMP thresholds are $S_i = 0.35, \alpha_i = 0.45$ (ion cyclotron), $S_e = 0.13, \alpha_e = 0.55$ (electron whistler), $7/\beta_{\perp,i}$ (fast-scattering mirror), and $2/\beta_{\parallel,s}$ (firehose), vs. `solve.cpp`'s heuristic $(0.45, 0.40)$, $(0.18, 0.52)$, omitted mirror, and isotropic $2/\beta_s$.

---

## 5. Theorem 5 — Full 8,192-Row Archive Audit, CRN Invariance, and Pure-Python Replay

All four gzipped shards (`data/results_0..3.json.gz`) pass exact compressed and decompressed SHA-256 verification, contain $2{,}048$ finite rows each (`failed = 0`, `requested = 2048`, total `8,192` rows, `1,024` replicates `rep = 0..1023` per case `0..7`), and satisfy `share = H_e/(H_e + H_i)` to within $3\times 10^{-8}$ (9-digit print precision).

- **Exact common-random-number (CRN) invariance:** Because `solve.cpp` seeds `std::mt19937_64` with `1000003 * pc + rep` (independent of `case`), all 8 cases share identical magnetic-field paths. Across all 8,192 rows: `electron_work`, `electron_relax_loss`, `cascade_reservoir`, and `electron_supercritical` match identically (max diff `0.0`); `ion_work`, `ion_relax_loss`, `ion_supercritical`, and `share` match identically between `b=0` and `b=1` (max diff `0.0`); and `Qmag(b=1)/Qmag(b=0) = 4` identically up to print rounding (max deviation `1.99e-08`). Thus the 8 cases are strongly paired rather than independent samples.
- **Ratio-of-means vs. mean-of-ratios:** For $a = 0,1,2,3$, $\overline{H_i/H_e} = (0.856575, 1.573729, 2.976284, 5.963925)$ exceeds $\bar{H}_i/\bar{H}_e = (0.854968, 1.570661, 2.968854, 5.944601)$, while $\overline{\mathrm{share}} = (0.538697, 0.388619, 0.251610, 0.143748)$ lies slightly below $\bar{H}_e/(\bar{H}_e + \bar{H}_i) = (0.539093, 0.389005, 0.251962, 0.143997)$.
- **Pure-Python `MT19937-64` + libstdc++ Marsaglia-polar replay:** Replaying four representative/extremal realizations reproduces all 9 archived fields to 9-significant-digit print precision (`max_rel_err = 4.73e-09`) and confirms Theorem 2's dissipation identity to IEEE-754 float64 precision (`max |resid| = 3.60e-13`):

| `rep` | Selection | Max rel. err vs. archive | $\lvert\mathrm{resid}_e\rvert$ | $\Delta F_e$ | $D_{e,\mathrm{num}}$ | `neg_pp_i` ($a=0$) | `thr_unph_i` ($a=0$) |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 0 | baseline | $4.73\times 10^{-9}$ | $6.98\times 10^{-14}$ | $-0.000742$ | $+0.055479$ | $0$ | $0$ |
| 198 | $\min(W_e - H_e)$ | $3.52\times 10^{-9}$ | $1.67\times 10^{-13}$ | $-0.098483$ | $+0.068598$ | $0$ | $2055$ |
| 419 | $\max Q_{\mathrm{mag}}$, $p_{\parallel,i}\le 0$ | $3.03\times 10^{-9}$ | $1.93\times 10^{-13}$ | $+0.000115$ | $+0.072315$ | **$317$** | **$2686$** |
| 593 | $\max(W_e - H_e)$ | $7.27\times 10^{-10}$ | $7.68\times 10^{-15}$ | $+0.120119$ | $+0.050444$ | $0$ | $251$ |

  Note in particular:
  - At `rep=198`, $W_e - H_e = -0.029885 < 0$ is purely the boundary term $\Delta F_e = -0.098483$ exceeding the strictly positive numerical dissipation $D_{e,\mathrm{num}} = +0.068598$.
  - At `rep=419` ($a=0$, $\tau=1/3$), the ion anisotropy hits $x_i = \Delta p_i/p_i > 1.5$ ($p_{\parallel,i} \le 0$) for **317 timesteps** (`max x_i = 1.7339352`), and the formal firehose ceiling satisfies $2\,\mathrm{mag} \ge 3 p_i$ (allowing $p_{\perp,i} \le 0$) for **2,686 timesteps**.
  - Across a separate diagnostic scan of all 1,024 realizations (documented in `log.md`, not re-run inside the fast pure-Python verifier), $2\,\mathrm{mag} \ge 3 p_j$ occurred in $73/1024$ runs for electrons and $a=1$ ions, $721/1024$ runs for $a=0$ ions, $3/1024$ runs for $a=2$ ions, and $0/1024$ runs for $a=3$ ions; `rep=419` was the unique realization with $p_{\parallel,i} \le 0$; no realization crossed $p_{\perp,j} \le 0$ (minimum $x_{i,a=0} = -2.80175$); and $\nu_{\mathrm{target}}$ saturated at the artificial ceiling `155` on $0.076\%, 0.80\%, 4.57\%, 14.49\%$ of steps for ions ($a=0..3$) and $0.88\%$ for electrons.

---

## 6. Ten-Item Physical-Gap Checklist (Benchmark vs. Open Problem PC-014712)

1. **No MRI dynamics or shear back-reaction:** exogenous 2D Gaussian `(strain, logB)` process; violates magneto-immutability (Squire et al. 2023).
2. **Decoupled proxy reservoirs:** `reconnection_reservoir` and `cascade_reservoir` never exchange energy with species or fields; $b$ scales $Q_{\mathrm{mag}}$ by $4\times$ with zero effect on $H_e, H_i, \mathrm{share}$.
3. **No overlap accounting or calibrated conversion budget:** omits $\Delta_{\mathrm{ov},s}$ (compressive and non-ideal $\nabla\times\mathbf{R}_s$ overlap terms, which need not vanish without direct measurement; Theorem 1), electric shear stress $E_{xy}$, agyrotropic stress $A_{xy}^{\mathrm{ag}}$, and any tracking of field-to-flow work, inter-scale transfer, or internal-energy conversion.
4. **Frozen pressures / thermostat:** constant $p_e = 1, p_i = \tau$ precludes $T_i/T_e$ evolution, radiative electron cooling, and $\beta$-feedback.
5. **Missing mirror and oblique-firehose thresholds:** omits $7/\beta_i$ and $1/\beta_i$ mirror limits (violated up to $92.5\%$ / $>99.99\%$ of the time at $a=3$) and species-distinct firehose limits.
6. **Non-physical pressure excursions and heuristic scattering cap:** allows $p_{\parallel,i} \le 0$ (`rep=419`, 317 steps), $2\,\mathrm{mag} \ge 3 p_j$, and hits artificial `nu = 155` ceiling up to $14.49\%$ of steps.
7. **Linearized CGL and linearized entropy diagnostics:** drops $-\Delta p\,\dot{b}$ and omits the bi-Maxwellian factor $g(x) \in [8/9, \infty)$.
8. **Backward-Euler numerical dissipation:** systematic $+0.50\%$ positive bias $D_{j,\mathrm{num}}$ inside $W_j - H_j$.
9. **Nonrelativistic isotropic heuristic parameters:** omits relativistic electron thermodynamics ($\theta_e \gg 1$), nonthermal particle acceleration, realistic $m_i/m_e$, Alfvénic/compressive cascade partition, Landau damping, and cyclotron/stochastic heating.
10. **CRN pairing and narrow parameter box:** single $\beta_{e,\mathrm{ref}}=100$ (omitting low/moderate $\beta_i \sim 1\text{--}10$ accretion regimes and $T_e/T_i = 3$ is hotter than typical RIAFs), with all 8 cases sharing identical random paths.

---

## 7. References (Verified)

1. A. V. Artemyev et al. (2026), *The Impact of Electron Kinetic Physics on Large-Scale Space and Astrophysical Plasmas*, Space Sci. Rev. **222** (8), 91. https://doi.org/10.1007/s11214-026-01341-3
2. Y. Kawazura, A. A. Schekochihin, M. Barnes, W. D. Dorland & S. A. Balbus (2022), *Energy partition between Alfvénic and compressive fluctuations in magnetorotational turbulence with near-azimuthal mean magnetic field*, J. Plasma Phys. **88** (3), 905880311. https://doi.org/10.1017/s0022377822000460 · https://arxiv.org/abs/2110.12434
3. L. Arzamasskiy, M. W. Kunz, J. Squire, E. Quataert & A. A. Schekochihin (2023), *Kinetic Turbulence in Collisionless High-$\beta$ Plasmas*, Phys. Rev. X **13**, 021014. https://doi.org/10.1103/PhysRevX.13.021014 · https://arxiv.org/abs/2207.05189
4. E. A. Gorbunov, F. Bacchini, V. Zhdankin, G. R. Werner, M. C. Begelman & D. A. Uzdensky (2025), *First-principles Measurement of Ion and Electron Energization in Collisionless Accretion Flows*, ApJL **982** (1), L28. https://doi.org/10.3847/2041-8213/adbca4 · https://arxiv.org/abs/2410.02872
5. J. Squire, M. W. Kunz, L. Arzamasskiy, Z. Johnston, E. Quataert & A. A. Schekochihin (2023), *Pressure anisotropy and viscous heating in weakly collisional plasma turbulence*, J. Plasma Phys. **89** (4), 905890417. https://doi.org/10.1017/s0022377823000727 · https://arxiv.org/abs/2303.00468
6. J. P. J. Ross & H. N. Latter (2018), *Dissipative structures in magnetorotational turbulence*, MNRAS **477** (3), 3329–3342. https://doi.org/10.1093/mnras/sty791 · https://arxiv.org/abs/1803.08757
7. P. Kempski, E. Quataert, J. Squire & M. W. Kunz (2019), *Shearing-box simulations of MRI-driven turbulence in weakly collisional accretion discs*, MNRAS **486** (3), 4013–4029. https://doi.org/10.1093/mnras/stz1111 · https://arxiv.org/abs/1901.04504
8. Y. Kawazura, M. Barnes & A. A. Schekochihin (2019), *Thermal disequilibration of ions and electrons by collisionless plasma turbulence*, PNAS **116** (3), 771–776. https://doi.org/10.1073/pnas.1812491116 · https://arxiv.org/abs/1807.07702
9. Y. Kawazura, A. A. Schekochihin, M. Barnes, J. M. TenBarge, Y. Tong, K. G. Klein & W. Dorland (2020), *Ion versus electron heating in compressively driven astrophysical gyrokinetic turbulence*, Phys. Rev. X **10**, 041050. https://doi.org/10.1103/PhysRevX.10.041050 · https://arxiv.org/abs/2004.04922
10. P. Sharma, E. Quataert, G. W. Hammett & J. M. Stone (2007), *Electron Heating in Hot Accretion Flows*, ApJ **667** (2), 714–723. https://doi.org/10.1086/520800 · https://arxiv.org/abs/astro-ph/0703572
11. F. Bacchini, L. Arzamasskiy, V. Zhdankin, G. R. Werner, M. C. Begelman & D. A. Uzdensky (2022), *Fully Kinetic Shearing-box Simulations of Magnetorotational Turbulence in 2D and 3D. I. Pair Plasmas*, ApJ **938** (1), 86. https://doi.org/10.3847/1538-4357/ac8a94 · https://arxiv.org/abs/2206.07061
