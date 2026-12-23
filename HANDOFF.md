# HANDOFF — working state for AI agents

Rolling notes so a new session can resume **without re-deriving work already done**.
Project rules live in [AGENTS.md](AGENTS.md); science lives in [docs/](docs/). This
file is task state only. **Update it when state changes; delete stale entries.**

Last updated: **2026-12-23**

---

## 0. IN FLIGHT

**Nothing blocking.** The transport reweighting is complete, verified and
committed. 155 tests pass; the scorecard regenerates byte-identical to
`docs/models.md`; all figures regenerated.

If you are picking this up next, the live question is **NF54's free haem**
(chi2_red 7.55, still the bulk of its remaining error) - downstream chemistry,
not delivery. See section 2.

Also OPEN, user undecided: whether to stop extrapolating the DV lumen schedule
below its first measurement at 20 h. Dd2's 16 h lumen is 0.0095 fL, a 71x
extrapolation below the 20 h value, and since Model 21's clock is k ~ V^(-1/3)
that drives lysis to t_half 5.3 min (Dd2) and 1.3 min (NF54) at 16 h. Clamping
k at its 20 h value for earlier ages is worth 2.4 chi2 on Dd2 and nothing on
NF54. It does NOT fix the early-pool deficit (Dd2 20 h Hb 0.683 -> 0.746 against
1.22 measured), because the 20 h pool is set by the rates AT 20 h.

## 1. Committed this session

| commit | what |
|---|---|
| `b25bcc0` | Dropped the legacy 0.018 M Hb seed from 12 test files + 2 stale comments |
| `4b1b33a` | R15 (seed reformulation) and R16 (biphasic delivery) in `docs/rejected_hypotheses.md` |
| `85c9560` | Transport model selection on NF54 appended to R16 |
| `06ac1f8` | SEM-weighted transport adopted; solver tolerance 1e-8 -> 1e-10; sol.success now asserted; all tables/figures regenerated |
| `41d44ee` | NF54 Fe budget requoted as mean + 3.5 SD (129.29 fg), removing the 44 h host-exhaustion cliff; tables/figures regenerated |
| `8172e84` | Lysis as ONE constant per strain; R17-R21 (s_PM, peptide, reservoir, seeding all closed) |
| `e06a044` | **Model 22**: per-strain lipid partitioning. NF54 free haem 7.55 -> 0.75, joint 107.8 -> 60.6 |
| `04aa090` | Model 22 claims corrected after review: capacity not volume, 1.4 sigma not 3.6 |
| `0e3bdaa` | The pH account of the phi difference REFUTED (pKa 7.3 is 1.8 units above DV pH) |
| `254d598` | **Model 23**: per-strain lysis clock FORM. Dd2 Hb 2.17 -> 0.71, joint 60.6 -> 48.0 |
| `60a7697` | Total Fe vs time added as panel 4 of strain_comparison.png |
| (latest) | **Model 24**: Dd2's clock reads MEASURED protease. Hb 0.71 -> 0.41, joint 48.0 -> 46.4 |

Earlier in the session (already on the branch): `f24b34c` Model 21.
Branch: **`dk_ai-help`**. Not pushed.

---

## 2. Findings that must NOT be re-derived

### Seeding (R15)
- Seeding "P fg of iron already processed" and letting the model partition it
  **works but is fit-neutral**. Intermediates hold only 0.57 fg (Dd2) / 0.98 fg
  (NF54), so **Hz takes 95-97 % of P**, and intermediates relax in minutes against
  a 4 h gap to the first datapoint. Early residuals move < 0.1 sigma.
- **Hz is the only pool in which a seed survives.** That is why seeding Hz fixed
  the Hz curve.
- Back-derived Dd2 P = 20.41 fg, within 1.5 % of the 20.10 fg set by eye — the
  user's original number is independently confirmed.
- The one-sided early residuals (11 of 12 negative) are a **rate** defect, not a
  seed artefact. No initial condition fixes them.

### Biphasic delivery (R16) — rejected
- Improves Hz (Dd2 chi2_red 0.70 -> 0.44) and **wrecks Hb** (1.85 -> 10.17).
- Required clock rise is **8.1x** over 20-44 h; every clock in the ladder gives
  2.4-2.8x. Capacity sets the *level* of k, not its *trend*, so refitting it
  cannot help.
- Tested coherently too (cumulative delivered Fe as growth proxy, lysis ~ T^(2/3),
  which reduces exactly to Model 19 at single-phase delivery) — same verdict.

### Fe budget (settled 2026-12-23)
- Budgets are now quoted against a DISTRIBUTION: red-cell Fe = **105.98 +/- 6.66 fg**
  (adult reference ranges as central 95 % intervals, MCHC 34 +/- 1, MCV 90 +/- 5,
  propagated independently). Dd2 = the mean; NF54 = **mean + 3.5 SD = 129.29 fg**.
- The old NF54 budget (124.68 fg) was called "the ceiling" but is mean + 2.81 SD.
  It bound ~20 min before the last timepoint, exhausting the host mid-measurement
  and dropping standing Hb 0.924 -> 0.179 fg. Cost 11.6 chi2.
- **Not tuned**: the score saturates above the threshold (126.4, 127.3, 129.5,
  133.0 fg all give 77.01). Admissible band is [126.16, 132.69] fg - lower bound
  the model's demand, upper bound the assay's own SEM on the measured 44 h
  inventory. 3.0 SD (125.96) is NOT enough.
- Unresolved: measured MEAN consumption (119.5 fg) still exceeds MEAN cell
  content (105.98 fg), which a population mean cannot do. Points at the
  flow-cytometry cell count, as constants.py already flags.

### Solver (settled 2026-12-23)
- Base tolerance is now **rtol 1e-10 / atol 1e-14** (`models/base.py::_solve_ivp`).
  Delivery switches off hard when host Hb hits 0; NF54 nearly exhausts its budget
  by 44 h and sits on that switch.
- **Do NOT tighten further.** At rtol <= 1e-11 BDF fails on NF54
  ("Required step size is less than spacing between numbers") and scipy returns a
  SHORT trajectory ending ~43.7 h, which scores a plausible but meaningless
  chi2 (69.9 against the true 88.6). `_solve_ivp` now raises on
  `not sol.success`, so this cannot recur silently.
- Radau at rtol <= 1e-13 effectively hangs. LSODA at tight tolerance is very slow.
- The host-Hb overshoot past the switch is **not monotonic** in tolerance
  (Model 20 NF54: -1.4e-9 at 1e-8, -4.2e-6 at 1e-10). No setting makes it exactly
  zero; total Fe conservation holds to 1e-3 fg throughout and IS asserted strictly.

### Seeding is CLOSED (R15, R20, R21) - DO NOT REVISIT
- Measured residence times: Dd2 Hb 0.83 h, Dd2 Hm 1.01 h, NF54 Hb 0.18 h,
  NF54 Hm 1.53 h. A seed needs tau ~5.8 h to be half-present at 20 h, so
  0.0-7.4 % of any seed survives to the first scored age. **Excluded by the
  DATA, not just the model.**
- Distributing the seed across Hb/Hm/Hz: Dd2 Hb chi2_red = 2.17 for EVERY split
  from 0 to 3 fg.
- Starting at 20 h from the measured state: Dd2 23.12 -> 23.25 (nothing),
  NF54 68.18 -> 95.11 (worse), and the two trajectories are identical by the
  SECOND measured age (gap 1.021 -> 0.027 fg for NF54 Hm).
- The non-zero 20 h values are STEADY-STATE LEVELS, not seeds. Only a rate
  change can move them.

### Model 22 REVIEW FINDINGS (applied 2026-12-23) - read before quoting it
A review agent scrutinised Model 22; its two blocking findings were verified
independently and the rung's CLAIMS were corrected (the constants and the fit
gain stand):
- **Only phi is identifiable.** vol_fract_lip and K_partition enter solely
  through phi = (1-f)/(1+f+f*K_p); the same fit follows from K_partition
  398 -> 520.5. docs/model_interpretation.md already said this (corr -0.960,
  recommendation 4). So the result is a partitioning CAPACITY, not a lipid
  volume. Never quote it as "NF54's DV holds 30% more lipid".
- **1.4 sigma, not 3.6.** The 3.6 figure propagated the Hm SEM only; delivery
  (A,B) is itself a fit with r = -0.98 and 3-16% uncertainty. Full MC: ratio
  1.294 +/- 0.213, 7.4% of draws <= 1. Verified independently.
- The review proposed a pH account (Klonis 2007, data/bj20070934.pdf: DV pH
  3D7 5.48 +/- 0.05 vs Dd2 5.62 +/- 0.12). **It is REFUTED, twice over:**
  (i) that difference is not significant - 0.14 +/- 0.13, p ~ 0.37 direct,
  p = 0.078 grouped; (ii) Asher/de Villiers/Egan 2007
  (data/s00775-006-0170-1.pdf) measure pKa,M = 7.3 for the Fe(III)PPIX
  monomer, ~1.8 units ABOVE the DV pH, so 0.14 units moves the neutral
  fraction by 0.6%, not the ~30% needed. (Open caveat: if the propionates
  rather than the axial water govern partitioning, pKa ~4.5-4.8 would give
  1.6-1.9x; that paper assumes ionised carboxylates and does not report their
  pKas.) So NEITHER branch is supported and phi's strain difference is
  UNATTRIBUTED. Do not resurrect the pH story without new pH data.
- Lumen swings are 23.3x / 19.5x, not the 5.3x / 11.1x first written.
- The strains do NOT "score alike": 27 vs 21 points, so per point 1.141 vs
  1.419 - NF54 still 24% worse. Dd2's AICc WORSENS 37.87 -> 40.64.
- Constancy is "no trend detected", not confirmed: the 2-sigma band allows
  +/-37% / +/-23% drift. Structured alternatives ARE crushed (+44 to +503).

### Still true after the review: NF54 free-haem residence time
vol_fract_lip was never a measurement - Myburgh S4.4.3.2 divides NF54's lipid
AMOUNT (from 77 fg Fe, via Pisciotta's 3D7 lipid:heme) by Dd2's DV VOLUME
(Gligorijevic 5.6 fL at 32 h). Unavoidable then: no per-strain volume series
existed. Recovered from our own Hm + lumen data:

    Dd2   0.01414 +/- 0.00090      NF54  0.01895 +/- 0.00061
    ratio 1.340 +/- 0.096  -> 3.6 sigma

Constancy CONFIRMED against a 5-11x lumen swing (linear term buys dchi2 0.08 /
1.48), so the thesis's assumption holds. Shipped 0.0160 (Dd2, unchanged) and
0.0208 (NF54) after a uniform +10% lag correction that the full-model scan
agrees on exactly. Dd2 untouched; strains now score alike (30.8 vs 29.8).

Still open there: NF54 z = -1.7, -1.8 at 20 and 24 h. Absolute level still
rests on Pisciotta's 3D7 ratio and water density - only the RATIO is ours.

### Superseded diagnostic (kept for the method)
Required tau = Hm_measured / delivery (model-independent):

    NF54   20 h: 1.53 h required, 0.95 model  -> 1.61x too short
    NF54   44 h: 1.17 h required, 0.98 model  -> 1.19x too short
    Dd2    20 h: 1.01 h required, 0.85 model  -> ~1.1x, within scatter

So NF54's crystallisation is too fast, worst early, converging late. The
residence time must be LONGER and DECLINING where the model's is constant.
Dd2's is already right. This is a rate-shape problem in Fe(III) -> Hz.

### F1 — Dd2 has a non-turning-over Hb RESERVOIR (diagnostic, not a rung)
Fitting measured series to `X = R + c*delivery` (no model):

    Dd2  Hb   R = +1.253 +/- 0.229 fg   +5.5 sigma   <- ONLY pool with one
    Dd2  Hm   R = +0.119 +/- 0.283      +0.4 sigma
    NF54 Hb   R = -0.389 +/- 0.123      -3.2 sigma
    NF54 Hm   R = +0.459 +/- 0.324      +1.4 sigma

- Explains R17: k_apparent = d/(R + c*d) RISES when R>0 and is FLAT when R=0.
  Dd2 gives 2.89x against 2.66x required; NF54 flat. **The "opposite trends"
  are an artefact of modelling a reservoir+flux pool as pure flux.**
- Shrinks the strain knob from 5.62x to 1.55x, which then fits INSIDE the
  2.47x peptide ceiling (R18). Reservoir + peptide together cover it.
- Physically: 1.253 fg Fe = 1.06 fL of ingested cytosol. At 44 h Dd2's Hb needs
  1.68 fL against an aqueous lumen of 0.153 fL, so 1.53 fL cannot be in the
  pHrodo lumen - the "unseen vesicle volume" AGENTS.md already records.
- BUILT AND TESTED, does NOT earn a rung: constant clock + reservoir gives
  Dd2 20.9 / NF54 83.4 / joint 104.3, against Model 21's 107.8 - best joint but
  by 3.5 at one extra parameter, and Model 19 still beats it on Dd2 (18.2).
- **Literature contradicts it.** Milani 2015 (data/milani-et-al-2015-...pdf):
  "Once inside the DV, the single-membrane HCv is digested in the acidic
  environment of the DV by resident lipases and proteases." No persistent
  non-digesting vesicle population is described. Also, a CONSTANT reservoir
  cannot be fed by delivery (it would accumulate to tens of fg), so it must be
  seeded before 16 h and survive 28 h untouched in a protease-rich compartment.
- What survives is the OBSERVATION: Dd2's Hb is flat (1.62x) while delivery
  rises 4.33x; NF54's tracks delivery (4.97x vs 4.66x). One first-order queue
  cannot do the first. Either k rises in Dd2 or part of the pool is out of the
  queue, and on Dd2 alone those are degenerate.
- Caveats: R constant is an assumption; shared-k fit is chi2 31.86/16 points
  and under-predicts NF54 late; NF54's R is negative at -3.2 sigma, so
  something is still missing at NF54's early ages.
- Free haem needs NO reservoir in either strain and its residence time is
  ~1 h in both (0.893 Dd2 / 1.107 NF54, 1.24x apart) - nearly unified already.

### THE DAMPING OBJECTION (owner's, 2026-12-23) — read before touching clocks
Model 19/23's "growth" clock used the SAME exponent B as the delivery law, so
it was never an independent process:

    Hb_qss = delivery/k = (AB/K) exp((1-a) B t)

It only rescaled the transport exponential. Solving for a against the data
gives **0.668 for Dd2** - so Model 19's "geometric 2/3, not a fitted
parameter" is exactly the value making Hb ~ delivery^(1/3). It was read off
the data. NF54's implied a is -0.03 (no damping at all).

Haemozoin fails the same test: n_Hz rises 4.24x vs the inventory's 4.10x
(Dd2) and 3.90 vs 3.88 (NF54), so n_Hz IS the inventory and n_Hz^(2/3) ~
exp(2/3 B t).

**CRITERION: a rising clock term must be MEASURED and INDEPENDENT of the iron
inventory.** Only two series qualify: V_DV(t) (a volume) and s_PM(t) (a
protein). exp(Bt), T(t) and n_Hz all fail.

### Model 24 (current head) — Dd2 on measured protease
k = K . s_PM(t)/s_PM(20h), first order in enzyme (p=1 is a sharp interior
optimum: 61.8 / 24.9 / **16.7** / 28.1 / 44.4 at p = 0, 0.5, 1, 1.5, 2).
**s_PM IS THE WRONG ENZYME CLASS - objection 0, the most serious.** Klonis
2007 (data/bj20070934.pdf) separates the steps: "The surrounding membrane is
then assumed to be degraded by PHOSPHOLIPASES so that the Hb can be digested
by the DV PROTEASES." Our model has exactly those two steps - k_release is
the membrane (phospholipase) and _hb_removal is the Hb (plasmepsins, already
used there). Plasmepsins are aspartic proteases (Banerjee 2002) acting on the
CARGO. Klonis names a candidate for the membrane step, PfLPL1 (Pf14_0017), a
lysophospholipase, but reports it in punctate structures near the DV rather
than the lumen, from unpublished work, and NO time course exists for it or any
DV phospholipase. So s_PM stands in for an unmeasured phospholipase on an
UNSUPPORTED co-regulation assumption. It is kept only because it is MEASURED
and INDEPENDENT of the inventory - the two structural criteria Model 23's
clock failed. The enzyme identity is not one of its virtues.
K refitted to 0.0190 (carrying Model 23's 0.0347 across scores 63.7, not 16.6).
Dd2 Hb 0.71 -> 0.41, residuals trendless (|corr with age| 0.17). NF54
untouched. Joint 48.0 -> 46.4, AICc 74.90 -> 73.25, SAME parameter count.
FOUR UNRESOLVED OBJECTIONS, all in the docstring and page: (0) the enzyme
class is wrong, above; (1) the blot is NF54 material and there is no Dd2
protease blot; (2) forcing it on NF54 makes it worse (29.8 -> 65.8); and
(3) the fit cannot discriminate s_PM from exp(2/3Bt) or n_Hz^(2/3), which all
rise ~2.5-2.65x against Dd2's required 2.66x.

### Model 23 — per-strain clock FORM (superseded for Dd2 by Model 24)
Dd2 uses exp(2/3 B t) (growth), NF54 uses (V_ref/V_DV)^(1/3) (lumen encounter).
First rung where the strains do NOT share a functional form.
- Justified by the opposite-sign requirement (below) and by Garnie fitting Dd2's
  uptake with a sigmoidal curve against NF54's Gompertz - but that precedent is
  for UPTAKE, not lysis.
- **The forms are SELECTED BY FIT** (two candidates per strain) and counted as a
  parameter: N_FREE_PARAMS 4 -> 5. The mechanistic story (Dd2's DV
  space-constrained from 32 h, NF54's still expanding) is LABELLED POST-HOC on
  the owner's instruction - do not cite it as a derivation.
- Dd2 Hb 2.17 -> 0.71, its S-shaped residual losing all trend; NF54 identical to
  Model 22. Joint chi2 60.6 -> 48.0, joint AICc 80.94 -> 74.92. NF54's AICc
  worsens (40.30 -> 43.80) as it pays for a parameter it does not use.
- Cycle-length correction (Dd2 46 h vs NF54 48 h) was tested first and REJECTED:
  it is a 4.3% effect and the fork needs a sign change.
- The strains do NOT score alike: per point Dd2 0.676, NF54 1.419.

### What each strain's lysis clock must do (R17) — context for F1
Model-independent, from `k_required = delivery / Hb_measured`:

    rise 20->44 h    required   V^(-1/3) M21   exp(2/3 B t) M19   s_PM
    Dd2                 2.66x   1.64x (dips)   2.65x  <- solved    2.48x
    NF54          0.95x (FLAT)   0.50x          2.79x              2.48x

- **Dd2 is solved by Model 19's clock** (0.4 % off). Do not flatten it.
- **NF54 needs a FLAT clock.** Every law in the ladder rises, so none can work.
- Model 21's volume clock DIPS at 32 h where Dd2's lumen peaks; the data shows
  no dip, and that is the origin of Dd2's mid-cycle Hb overshoot.

### Peptide retardation is REDUNDANT on the volume chassis (R19)
- Rebuilt on Model 21's measured-volume clock with the lysis rate free per
  strain: NF54 gains only 1.5 chi2 (77.0 -> 75.5) and **Dd2 drives Ki to
  infinity**, i.e. switches it off (30.8 at no inhibition, 341 at Ki=2e-3).
- Model 20's big NF54 gain was never about peptides - it was about FLATTENING
  NF54's clock, which exp(2/3 B t) had rising 2.79x against a required 0.95x.
  Model 21 supplies that from the MEASURED lumen instead. Redundant mechanisms;
  keep the measured one.
- "NF54 fast then slow, Dd2 slow" is already Model 21's shipped clock:
  NF54 t_half 2.3 min (20 h) -> 6.2 (40 h); Dd2 stays 0.018-0.052 /min.
- Division of labour: SHAPE is explained (measured DV volume); LEVEL (the 5.62x
  K_LYSIS_REF_PER_MIN ratio) is NOT, and peptides can supply <= 2.47x of it.

### Peptide / PfCRT (R18)
- Peptide backup in Dd2 is a real candidate for the lysis LEVEL: the fitted
  constants say NF54 lyses 5.62x faster, which is Dd2 being inhibited.
- **Bounded at 2.47x** by Shafik's measured transport ratio (Dd2 = 40.5 % of
  3D7): at quasi-steady state [P] ~ 1/activity, and the lysis ratio saturates
  at 1/0.405 whatever K_i is. So it explains ~half (log terms); 2.28x residual.
- It must NOT be time-varying. Model 20's pool grows 12.5x / 98.5x and the
  resulting growing inhibition flattens the clock - right for NF54, fatal for
  Dd2, and backwards biologically since Dd2 is the strain with the backup.

### Transport model selection — settled: SINGLE PHASE
- Two-phase is significant on NF54 (bootstrap p = 0.013, 2000 sims) **but the
  entire signal is the 28 h datapoint**: leave-one-out drops dchi2 from 3.01 to
  0.06. Every other point leaves it at 2.15-2.97.
- **Dd2 shows no phase signal at all** (dchi2 = 0.77; f0 = 0.285 +/- 0.361,
  consistent with both 0 and 1).
- At n = 7 the 4-5 parameter laws are **not identifiable** (gated A -> 300 +/- 1241;
  hard break A = 0.013 +/- 0.028, best break 34.5 h).
- **AICc is unusable at n = 7**: its small-sample term is +20 at k = 4, so AICc and
  BIC disagree as an artefact of n, not evidence.

### Combrinck 2013 (data/nihms423281.pdf), the original fractionation paper
- Verbatim: cells "grown in synchronous culture for 32 h are known to digest
  roughly 60% of host hemoglobin and have been reported to contain 58 +/- 2 fg
  of Fe per cell". CITED from Egan 2002 Biochem J 365:343, not measured there.
- The paper is a **32 h snapshot only** - every timepoint in it is 32 h. It does
  NOT discuss later stages or the remaining 40 %.
- Arithmetic: 60 % = 58 fg => host holds 96.7 fg, an ordinary cell
  (mean - 1.4 SD). Against that, Garnie's totals are 109 % (Dd2) and 124 %
  (NF54) of ALL host haem at 44 h, while agreeing at 32 h (49.8 / 60.8 vs
  58 +/- 2). So Dd2 at 44 h is consistent with complete consumption; NF54's
  124 % is not physically possible and confirms a late over-read.

### Data-quality facts
- **Dd2's measured Hz falls 6.67 fg between 23 and 26 h** (0.86 sigma). Haemozoin
  is terminal and cannot dissolve -> measurement defect, inside the window where a
  phase change would be detected.
- NF54's Hz is monotonic; its first-age Hz SEM is +/-2.88 fg vs Dd2's +/-4.51.
- NF54 reaches 119.49 fg of 124.7 budget (95.8 %); Dd2 105.46 of 106.0 (99.5 %).
  Both essentially exhaust the host — this is the Egan ~61 % tension, and it is in
  the raw data, not the model.
- SEMs span **2.0 to 13.2 fg** within one series — always weight by them.

### Where NF54's error actually lives
**~77 % is free haem** (chi2_red ~8.4-9.2). Transport is NOT the problem: the
single exponential fits NF54's own inventory at chi2_red 1.63, p = 0.148. The
defect is downstream chemistry — aqueous/lipid partition and crystallisation.

---

## 3. Protocols and gotchas

- **Standard run:** `m.run(plot=None, t=[0,1700], init=[0.0,0.0,0.0,0.36],
  t_eval=range(0,1700,20))`. Hb is seeded at **zero**; only Hz (0.36 M at V_ref
  ~= 20.1 fg) is seeded.
- `m.concentrations` index is in **HOURS** (16.0 -> 44.0) and already fg-converted.
  `t_eval` step 20 min means index 2 is **16.67 h, not 20 h** — a mistake made
  twice this session.
- `ExperimentalData()` must be **instantiated** before `.load_strain(s)`.
- Scoring: `residual_table` + `information_criteria` + `m.fit_metrics`.
  There is no `evaluate_fit`.
- `examples/scorecard.py` prints chi (U+03C7): needs `PYTHONIOENCODING=utf-8` on
  this Windows box.
- `python -I` breaks pandas here (`dateutil` not found) — don't use it for repo
  scripts.
- Cumulative transport **is** measured total DV Fe (Hb+Hm+Hz); nothing leaves the
  DV. Fitting it is a calibration, not a model fit.
- `as_nf54(cls)` overwrites `UPTAKE_A_FG`/`UPTAKE_B_PER_MIN` if present, and
  honours a rung's own `NF54_CAPACITY_REL` over the module default.
- Model 21 `LYSIS_CAPACITY_REL` = 0.80 (Dd2) / 4.50 (NF54) remained optimal under
  the reweighted transport — checked, no refit needed.

---

## 4. Standing user decisions

- **The assay measures iron WITHIN the DV.** All three fractions are DV-localised.
  Settled; do not reopen. (`AGENTS.md`, `docs/garnie_fractionation.md`, memory.)
- **NF54 is the preferred baseline for transport calibration** (user, this
  session). Dd2 remains the default `STRAIN` and the strain the ladder was
  developed against.
- Both strains must be fitted by a central model — non-negotiable.
- Use the existing structure: `examples/run.py` for figures, no bespoke plotting.
- Third-party PDFs in `data/` are deliberately untracked (copyright). The Garnie
  workbooks under `data/garnie/` are CC-BY and tracked on purpose.
  **Known issue, owner's call:** 43 copyrighted files were committed in an earlier
  session and untracked with `git rm --cached`; the blobs remain in pushed history
  and removing them needs a rewrite + force-push.
