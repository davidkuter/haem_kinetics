# Model interpretation — which model is actually best, and why

Companion to [models.md](models.md). The fit table there ranks models by RMSE and
χ²_red. Those are the wrong tools for this dataset on their own, and used alone they
pick the wrong winner. This page records what the selection diagnostics show.

All numbers reproduce with `python examples/run.py` (which now prints
`format_selection()` alongside the fit metrics).

---

## 1. Why χ²_red cannot be trusted here

Garnie's Dd2 **Hz SEMs are ~30 % of the values** (8.5–20.8 fg on 23–98 fg). A model
can therefore carry a large *systematic* Hz offset and still report χ²_red ≈ 1.

Model 15a's Hz χ²_red is **1.05** — apparently ideal. Its runs test:

```text
series  runs/exp      z   sign p
Hz        1/9.0    -inf   0.0039   <-- all nine residuals one sign
```

One run where nine are expected. Mean signed error **+5.53 fg**. Under a null of
independent residuals that is p ≈ 0.004. This is a mechanism error, invisible to the
aggregate score.

**Rule of thumb for this project:** report RMSE and χ²_red for magnitude, but decide
with the runs and sign tests. `model.select()` gives all of them.

---

## 2. The structural split in the ladder

```text
model   k    chi2   AICc   Hb runs z  Hm runs z  Hz runs z   late Hm
 9a     3   486.7  493.7     -0.82      -0.82      +0.98     falling
12a     3    46.3   53.3     -0.82      -1.23      +0.40     falling
12b     0    83.0   83.0     -0.82      +0.40      -inf      falling
13      1    81.3   83.5     +0.98      +0.40      -inf      rising
14a     1    84.1   86.3     -1.87      +0.40      -inf      rising
15a     2    61.1   65.6     -0.82      +0.40      -inf      rising
16      2    60.9   65.4     -1.63      +0.00      +0.82     rising
```

Two defects partition the ladder, and before Model 16 no model avoided both:

- **The `f_exp × host` family (2a–12a)** tapers as the host depletes, so late Hm and
  Hb turn over. Garnie's Hm *rises*. Hz is unbiased.
- **The Myburgh-calibrated family (12b–15b)** has non-tapering delivery and gets the
  late direction right, but over-delivers Fe at every age, so **every** Hz residual is
  positive.

Model 16 takes the non-tapering form and calibrates it to Garnie instead of Myburgh,
which removes both.

---

## 3. Where each defect comes from

### The late turnover is the uptake law's *form*

`v_up = f_exp(t) · [Hb]_RBC,remaining` makes delivery first-order in how much host Hb
is left. The late Hm direction is set purely by the shape of delivery at 41–44 h:

| delivery at 44 h | late Hm (41 → 44 h) |
|---|---|
| tapering (`f_exp × host`) | falls 5.63 → 4.14 |
| constant (Garnie Fig. 5B steps) | flat 5.05 → 5.01 |
| accelerating (exponential) | rises 4.73 → 5.59 |
| **observed (Garnie Dd2)** | **rises 5.17 → 5.83** |

Delivery is still accelerating at 44 h. A constant two-phase rate cannot reproduce it,
and a tapering one gets the sign wrong. See [model16.md](models/model16.md) for why
the first-order-in-host form is also indefensible as chemistry.

### The Hz excess is the uptake law's *calibration*

Myburgh's A = 13.1 fg, B = 8.3×10⁻⁴ min⁻¹ were fitted to his own data. On Dd2 they
predict **117.2 fg** at 44 h against Garnie's measured **105.5**, over-delivering at
every age. Refitting the same form to Garnie's inventory gives A = 7.95,
B = 9.63×10⁻⁴ (R² = 0.990) and the bias disappears.

**This also removes Model 13's MCHC raise.** Over-delivery was what exhausted the host
and produced Model 12b's 44 h cliff. With Garnie's calibration the host retains ~3.9 fg
at 44 h on the plain 34 g/dL mean-cell budget, so the upper-range budget is no longer
needed. One parameter and one threshold assumption drop out together.

---

## 4. Parameter accounting and identifiability

### Declared free parameters

`N_FREE_PARAMS` on each model counts parameters calibrated against **this** dataset.
Constants from an independent paper (PaxDB ppm, Banerjee `kcat`, Egan `k_hz`, Myburgh
A/B) cost nothing; a rate chosen by looking at the Garnie series costs one.

This matters for fairness: Model 12a's `f_exp` `a, b, b_late` were fitted in Models
2a/2b to *cumulative Garnie DV Fe* — the sum of the three series it is then scored
against. Its low χ² is partly in-sample. Model 16's A, B have the same status and the
same cost, so 12a vs 16 is like-for-like; 12b–15b pay nothing because their
coefficients came from elsewhere.

### MCHC is a threshold, not a shape parameter

Local sensitivity of Model 15a's fit to MCHC is **exactly zero**. Myburgh-form uptake
is absolute, so host pool size is invisible to the trajectory unless it reaches zero:

| MCHC (g/dL) | host @ 44 h | χ² (27 pts) |
|---:|---:|---:|
| 33.0 | −0.00 | 67.3 |
| 35.0 | −0.00 | 60.8 |
| 36.0 | 2.97 | 61.1 |
| 42.0 | 21.67 | 61.1 |

Everything above ~35 g/dL is identical. This **defends** Model 13 against the charge of
fine-tuning — 36 is not special, it is simply above threshold — but it equally means
the data cannot support 36 over 42. The justification is qualitative (no cliff), and
χ² barely moves (83.0 → 81.3). AICc still charges a point for it, so it is slightly
over-penalised.

### Structurally non-identifiable pairs

Fisher information for Model 15a, condition number 2.4×10¹³:

| pair | correlation | consequence |
|---|---:|---|
| `K_partition` ↔ `vol_fract_lip` | **−0.960** | They enter **only** through φ = (1−f_l)/(1+f_l+f_l·K_p). Only φ is determined — see `lipid_aqueous_fraction()`, which already collapses them. Reporting both as independent cited constants overstates what is constrained. |
| `k_hz` ↔ `k_lipid_exchange` | **0.993** | Not separately identifiable from these data. |
| `f` ↔ `k_htv_release` | −0.809 | Both scale release; `f = ½` and the Klemba t½ cannot be pinned independently. |

### Model 15a's `f = 1/2` does fitted-parameter work

Model 13 (`f = 0`) is biased **high**, Model 14a (`f = 1`) biased **low** — they bracket
the data, so any intermediate value fits better:

| f | Hb RMSE | Hb χ²_red | Hb signed |
|---:|---:|---:|---:|
| 0.0 | 0.666 | 4.83 | +0.516 |
| 0.4 | **0.300** | **0.39** | +0.059 |
| 0.5 | 0.319 | 0.43 | −0.011 |
| 1.0 | 0.504 | 2.01 | −0.251 |

The optimum is at f ≈ 0.42; 0.5 is within 6 % of it. Unfitted historically, but
functionally a tuned knob. Read the Hb χ² 4.83 → 0.43 improvement as one free parameter
interpolating a bracketing pair, not as a mechanistic prediction.

---

## 5. Verdict

**Model 12a** remains the best *aggregate description* (AICc 53.3), and its advantage
over Model 16 is **entirely early-phase** (χ²/pt early 2.76 vs 3.78; late 0.40 vs 0.36).
But its late Hm and Hb turn over in the wrong direction, and its uptake was fitted to
the series it is scored against.

**Model 16** is the first model with **no systematic residual structure in any series**
and the correct late direction, at one fewer parameter than 12a, having also made Model
13's MCHC assumption unnecessary. It costs ~14 χ² units of early-phase fit.

**Neither is the end point.** Pairing Model 16's uptake law with Model 15a's
two-component lysis clock gives χ² = 32.8, AICc = 39.8 at k = 3 — better than every
model on the ladder including 12a, with the late direction still correct. That is the
obvious next rung. It is deliberately **not** folded into Model 16, which has one
change: the uptake law.

---

## 6. A volume budget that falsifies the HTV construct

Models 5–17 all hold the assay Hb in `conc_hb_htv`, documented as "inner (PVM-derived) vesicles after
outer fusion". A volume calculation says that cannot be literally true.

**How much space does the assay Hb need?** Garnie's Hb fraction runs 1.2–2.5 fg Fe/cell. As
haemoglobin at red-cell concentration (MCHC 34 g/dL):

| assay Hb | Hb protein | volume at RBC [Hb] |
|---:|---:|---:|
| 1.22 fg Fe | 0.352 pg | **1.04 fL** |
| 2.00 fg Fe | 0.577 pg | **1.70 fL** |
| 2.46 fg Fe | 0.710 pg | **2.09 fL** |

**How much can the measured vesicle inventory hold?** EM gives ~2.65 cytostomes, 0.34 phagotrophs and
0.25 Hb vesicles per parasite — about 3.2 structures:

| vesicle diameter | total volume (3.2 vesicles) | shortfall vs 1.70 fL |
|---:|---:|---:|
| 100 nm | 0.0017 fL | **1000×** |
| 200 nm | 0.0134 fL | **127×** |
| 400 nm | 0.1072 fL | **16×** |

Even at an implausibly generous 400 nm the inventory is 16× too small. **The protected pool is not a
vesicle population.** At 1.0–2.1 fL it is *digestive-vacuole scale* (the Garnie lumen runs 0.68–3.56 fL),
so the assay Hb is most likely bulk haemoglobin sitting in the DV lumen, undigested.

### Which relocates the open problem

If the Hb is in the lumen, the question is no longer "where is it protected?" but **"why is the DV not
digesting it?"** The ladder's own numbers make that gap enormous:

```text
plasmepsin-1 alone, PaxDB abundance x literature kcat:  439 fg Fe/h
observed delivery:                                      ~2-5 fg/h
                                                        ~125x excess from ONE enzyme
```

Across all six proteases the nominal Vmax exceeds demand by roughly **three orders of magnitude**. That
is why standing lumen Hb collapses to ~0 in every model, and why Model 5 had to invent a protected pool
in the first place. The HTV construct is a workaround for a Vmax that is wrong by ~1000×, not a
mechanism in its own right.

Candidate explanations, none yet quantified in this repo: incomplete zymogen activation
(proplasmepsin → mature), product inhibition of the proteases by free haem, DV pH displacing the
enzymes from their activity optimum, acid-denaturation of the Hb tetramer being the true rate-limiting
step rather than proteolysis, or spatial segregation of substrate and protease in a vacuole that is
substantially occupied by solid pigment (Hz crystal volume is ~0.20 fL at 20 h rising to ~0.83 fL at
44 h, against an aqueous lumen that collapses to 0.13 fL).

**This is the most consequential open item on the ladder.** Any of those mechanisms would replace the
HTV pool rather than refine it, and would change Models 5–17 at the root.

---

## 7. A rejected proposal, and what it taught — "Model 18"

Recorded so it is not re-derived. The proposal was: delete the inner-vesicle pool, treat the
assay Hb as bulk vacuolar haemoglobin, and clear it **first-order** at a rate proportional to
`s_PM(t)`, with one fitted constant. It scored χ² 40.9 / AICc 48.0 and showed no systematic bias
in any series. **It was rejected on adversarial review.**

**The fatal defect: it was not a new model.** With Model 16's Michaelis-Menten `Vmax` ~10³× demand,
lumen Hb is already an instantaneous pass-through, so Model 16's HTV equation is
`d n/dt = v_up − k·s_PM·n` — algebraically identical to the proposed law. Verified numerically:

```text
k=0.043:  Model-16-retuned chi2 = 40.917     "Model 18" chi2 = 40.917
          max |assay Hb difference| = 2.96e-06 fg
          Model 16 standing lumen Hb = 2.95e-06 fg   <- the whole difference
```

It was Model 16 with `k_htv_release` retuned 0.0347 → 0.043 (×1.24) and the pool renamed — which
is precisely the move [`model99.md`](models/model99.md) already quarantines as a what-if.

Three further defects worth keeping:

1. **First-order kinetics makes the enzyme problem worse, not better.** Standing `[Hb]_tet` is
   2–58 mM against `Km` 0.49–2.6 µM, i.e. 800–22,000× saturated. Choosing the `kcat/Km` regime
   implies a clearance of 8.7×10⁴ min⁻¹ from the cited inputs against a fitted 0.043 min⁻¹ —
   inflating the unexplained gap from ~10³ to ~2×10⁶.
2. **The one mechanism that does give first-order kinetics cannot carry `s_PM`.** Rate-limiting
   acid denaturation of the tetramer is protease-*independent*, so "first-order because unfolding
   is rate-limiting" and "proportional to protease amount" are incompatible claims.
3. **The data prefer a damped blot, not a linear one.** Fitting the exponent in `s_PM^p` over all
   27 points gives best total χ² at p ≈ 0.5 (31.8) and best Hb at p ≈ 0.75, against 42.3 at the
   proposed p = 1. That is [Model 17b](models/model17.md), and it is why an endpoint-ratio
   argument (`v_up/s_PM` rises 1.62× over 20→44 h, as does observed Hb) is not evidence: the
   ratio is independent of the fitted constant, holds for only 1 of 36 age pairs, and is already
   predicted by Models 6, 7, 12a and 16.

### What survived, and is independently verified

**The digestive vacuole really does hold undigested haemoglobin.**
[Kapishnikov et al., *Sci Rep* (2017) 7:7610](https://doi.org/10.1038/s41598-017-06650-w), cryo
X-ray fluorescence + soft X-ray tomography on intact vitrified parasites — no methodology shared
with the fractionation assay. Quoted from the full text: *"the concentration of non-crystalline
heme is 13 ± 8 mM"*, and *"The simplest model is that the non-crystalline heme in the digestive
vacuole is associated with yet to be digested hemoglobin … would require ~3.2 mM of hemoglobin"*,
cross-validated against measured absorption (0.26 ± 0.14 µm⁻¹). Their in-situ crystallisation rate,
6900 ± 2300 heme/s = **2.30 ± 0.77 fg Fe/h**, sits inside Garnie's independent Dd2 digestion range
(0.9 → 4.8 fg/h) — but it is an *average since onset* (~23.7 h), so it cannot serve as an
instantaneous rate constant.

The same paper states the ladder's central problem from the data side: *"if hemoglobin degradation
occurs faster than crystallization, free heme will accumulate in the digestive vacuole, and kill
the parasite. Thus to avoid release of excess heme, non-crystalline heme must either be stored in
the parasite or degradation of hemoglobin must be tightly coupled to heme crystallization."*

**The volume budget rules out both placements, which points somewhere new.** 2 fg Fe as Hb needs
~1.70 fL at red-cell packing. That is 16–1000× more than any transport-vesicle inventory, *and*
more than the aqueous lumen itself from 38 h (1.85 fL against 0.61 fL; 1.68 against 0.15 at 44 h —
the latter implying ~3× the density of solid protein). So the assay Hb is neither vesicle cargo
nor bulk lumen Hb. The placement that *does* satisfy the budget is **extra-DV haemoglobin** —
unfused cytostomal cargo or soluble parasite-cytosol Hb, sitting in ~20–30 fL of cytoplasm, which
[`garnie_fractionation.md`](garnie_fractionation.md) already lists among the four pools the tubes
cannot resolve and [`model5.md`](models/model5.md) flags. That is the untested direction.

**~~A zero-parameter alternative nobody has excluded.~~ REFUTED — see §8.** This paragraph
originally proposed that the Hb fraction might be residual host haemoglobin surviving saponin lysis,
on the grounds that no uninfected-RBC control existed. That premise was wrong: the control was
published in 2015, in the assay paper this ladder is scored against, and it is negative. Retained
here only so the reasoning trail is visible; the claim itself is dead.

**Hm rankings across the ladder rest on one datum.** The 20 h Hm SEM is 0.033 fg (2.2 % of value)
where the other eight average 17.2 %. That point supplies 46–70 % of the Hm χ² for *every* model;
excluding it, Models 12a, 17, 17b all sit near χ²_red 1.1–1.4 and are indistinguishable on Hm.

---

## 8. A second rejected proposal — "Model 19", the assay floor

The proposal: Model 17's biology unchanged, plus a constant 0.44 fg added to the *predicted* Hb
fraction, representing residual host haemoglobin carried through saponin lysis. The ODEs and mass
balance were untouched — a measurement model, not a rate law. It reached **χ² 28.0, AICc 35.1,
χ²/dof 1.17 (p = 0.26)**, the best on the ladder, while keeping Model 17's *cited* Klemba rate
instead of Model 17b's fitted `f`; and it appeared to make `f` redundant.

**Rejected: the premise is refuted, not merely unproven.** The control it proposed as decisive was
run and published in [Combrinck et al. 2015](https://doi.org/10.1186/s12936-015-0729-9), the
fractionation method paper. Verbatim:

> "the 40 μl RBC pellet containing 5 % parasitized cells was spiked with 100 μL of packed RBCs. This
> mixture was then subjected to the usual harvesting and haem fractionation assay … none of the
> fractions showed any significant change in haem levels relative to the unspiked control. This
> demonstrated that cross-contamination by RBC Hb is not significant provided that the washing
> protocol is followed."

Fig. 5: Hb fraction **P = 0.57**, haem P = 0.52, Hz P = 0.33, n = 6, *"both the control and spiked
sample contained 10⁷ parasites and were from the same culture"*. Parasite count fixed, host RBCs
raised 2.5-fold — precisely the quantity a carryover floor scales with. A 0.44 fg floor would have
become ~1.1–1.6 fg against a 1–2 fg baseline, a multi-sigma effect at n = 6. It was not seen.

Four further defects, recorded because each is a trap in its own right:

1. **Degeneracy with the lysis clock.** Sweeping the constitutive fraction `f` jointly with a
   refitted floor, χ² is flat to within 1.3 units across f = 0.4–1.0 while the fitted floor more
   than triples (0.13 → 0.44). The data determine only the trade-off. So "the floor shows `f` was
   an artifact correction" is exactly as well supported as "the floor is absorbing the missing
   acceleration in the lysis clock" — and the proposal asserted only the first. The global best was
   f = 0.8 with floor 0.36 (χ² 27.8), so the data still mildly prefer an accelerating clock *with* a
   floor; the quoted comparison was cherry-picked at f = 0.5.
2. **A boundary solution reported as a result.** "Best floor 0.00 under the blot clock" was a
   clipped negative optimum (−0.285 fg), which made a sign constraint look discriminating.
3. **A flatness test run under the wrong metric.** Fitting the trend by unweighted OLS and
   evaluating weighted χ² gave Δχ² = 0.84; done consistently by weighted least squares it is
   **2.98**, marginal against the stated threshold of 4, and in the direction of a declining floor —
   which is what a model shape error looks like and what a wash carryover cannot do.
4. **Selective application.** The floor entered `conc_hb_assay` only, which is in `SKIP_TOTAL`, so
   predicted DV Fe was untouched — while the *measured* DV Fe is Hb + Hm + Hz and would contain the
   alleged carryover by construction. Applied consistently it worsens the DV Fe signed error from
   +0.87 to +1.31 fg. A measurement model switched off where it costs something is not one.

Also: the figure written by `run(plot=…)` plotted Model 17's curve, because the floor column was set
after `super().run()` had already drawn it — the figure labelled "Model 19" was not Model 19.

### The durable findings from this round

- **The Combrinck spike control** (above) is a tight published bound on host-Hb carryover in this
  assay. It should be cited whenever contamination is proposed as an explanation for the Hb fraction.
- **`garnie_fractionation.md` contains an internal tension** worth resolving: it lists "any other
  soluble Hb that survived the washes" among the pools in the Hb fraction, then states two
  paragraphs later that "Host RBC haemoglobin is **not** in the table: saponin plus PBS washes
  remove it." Combrinck Fig. 5 supports the second sentence; the first should be narrowed.
- **Goodness of fit, not just ranking.** χ² against (27 − k) dof rejects most of the ladder by its
  own residuals: 9a p < 10⁻⁴, 12a p = 0.0041, 13 p < 10⁻⁴, 16 p = 0.0001, 17 p = 0.0020. Only
  **17b (p = 0.109)** survives. This is a sharper statement than the AICc table in §2 and should be
  the primary screen: a model rejected at p < 0.05 is not a candidate regardless of its AICc rank.
  Caveat from §1 — χ² ≈ 1 does not mean "no signal left", since Hz SEMs are ~30 % of values and
  Model 17b still carries a +1.30 fg mean signed Hz error. Decide with the runs and sign tests.

### Ranked open questions

1. **One model must fit Dd2 AND NF54.** This is the project's binding
   requirement and it is not met: Model 19 gives Dd2 χ² 18.8 and NF54 3005.
   The obstacle is haemoglobin — NF54's rises ~5× across the window (0.32 →
   1.59 fg) while Dd2's rises only 1.63× (1.22 → 1.98). Solved from the data,
   the required lysis clock **rises 2.68× in Dd2 and falls to 0.81× in NF54**,
   i.e. in opposite directions. Any shared mechanism has to produce that from
   something that differs between the strains and is measured, not fitted.
2. **The one measured quantity that moves in opposite directions is DV
   volume.** Dd2's lumen peaks at 32 h and collapses (0.675 → 0.153 fL over
   20–44 h, net fall); NF54's peaks at 40 h and is still high at 44 h (0.141 →
   1.116 fL, net rise). An inverse dependence `k ∝ V^(−p)` therefore gives a
   rising clock in Dd2 and a falling one in NF54 with no strain-specific
   parameter. Note R6 tested the **positive** exponent (`V^(+2/3)`, membrane
   area) and was rejected; the empirical fit wants `p ≈ +0.19–0.33`, i.e. the
   opposite sign. That is an untested direction, not a retread.
3. **Replace the empirical delivery law with a derived one.** `A`, `B` are a
   curve fit to the scoring target. Cytostome number and vesicle volume
   against parasite age would cost zero free parameters. Lower priority than
   (1) and (2): the delivery law is adequate and the strain gap is not in it.
4. **Report φ, not `K_partition` and `vol_fract_lip` separately.**

Resolved since this list was written: the 23 h Hm point (3.12 fg) was a
transcription error — the published workbook says 2.344, and
`components/garnie_source.py` now extracts both strains from source. The
early-phase release clock is addressed by Models 18 and 19.

## Reproducing this page

```python
model = Model16()
model.run(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36], t_eval=range(0, 1700, 20))
model.score_vs_experiment()
print(model.format_fit_metrics())   # RMSE / MAE / signed / chi2_red
model.select()
print(model.format_selection())     # AICc / BIC / runs / sign / early-late
model.residuals()                   # per-point table, 27 rows
```

Diagnostics live in [`fit_metrics.py`](../haem_kinetics/components/fit_metrics.py):
`residual_table`, `runs_test`, `sign_test`, `information_criteria`,
`early_late_split`, `model_selection`.

`LIKELIHOOD_SERIES` is `('Hb', 'Hm', 'Hz')` — **DV Fe is their sum and must never enter
a likelihood or an information criterion**, or the same three tubes are weighted twice.
