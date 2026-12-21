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

### Ranked open questions

1. **Replace the empirical delivery law with a derived one.** A, B are a curve fit to
   the scoring target. Cytostome number and vesicle volume against parasite age would
   cost zero free parameters and make the ladder's best uptake law a prediction.
2. **The early-phase Hb/Hm deficit is the release clock.** Model 16 + 15a's clock
   closes most of it; a measured inner-vesicle lysis rate would close it without a
   tuned `f`.
3. **Report φ, not `K_partition` and `vol_fract_lip` separately.**
4. **The 23 h Hm point (3.12 fg)** is missed by every model on the ladder. It sits above
   both neighbours with a large SEM; probably assay scatter, worth confirming against
   the Figshare replicates before any model is built to chase it.

---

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
