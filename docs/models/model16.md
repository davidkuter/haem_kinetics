# Model 16

**Code:** [`model16.py`](../../haem_kinetics/models/model16.py)
**Up:** [Model index](../models.md) · **Prev:** [Model 15](model15.md) · **Next:** [Model 99](model99.md)

Model 12a chemistry with an **accelerating, host-independent delivery law calibrated to Garnie**. The single change is the constitutive form of uptake; the crystallisation chemistry, the HTV Hb pool, the `s_PM(t)` enzyme schedule and host conservation are exactly Model 12a.

**Result:** removes Model 12a's late Hm/Hb turnover (Hm now **rises** 4.73 → 5.59 fg over 41 → 44 h, as Garnie's does), removes the Myburgh family's systematic Hz excess, and removes the need for Model 13's upper-range MCHC budget — the host survives on the plain ~106 fg mean-cell budget.

---

## The change (12a → 16)

Models 2a–12a use

```text
v_up = f_exp(t) · [Hb]_RBC,remaining
```

Delivery is first-order in how much host haemoglobin is **left**. As the host depletes the feed tapers while `k_hz` keeps draining free haem, so assay Hm turns over near 39 h. Garnie's Dd2 Hm rises across that window, so the turnover is an artifact of the rate law.

**That form is not defensible as chemistry.** Cytostomal ingestion is vesicular: the parasite engulfs bulk RBC cytosol at a rate set by its own machinery (cytostome formation rate × vesicle volume), not by the haemoglobin concentration it meets. Host `[Hb]` also stays near MCHC as Hb is consumed, because the cell loses volume along with the protein (Myburgh 2023 §4.4.1.1). Uptake is therefore first-order in a substrate that is effectively saturating.

Model 16 makes delivery **absolute** — a parasite-set rate, drawn from and limited by the finite host pool, but not proportional to it:

```text
T(t)  = A · exp(B · t)                 cumulative DV Fe, t in min from invasion
v_up  = dT/dt = A · B · exp(B · t)     fg Fe/min → mol/min → M/min on V_DV(t)
```

### Why the rate must accelerate

The late Hm direction is set entirely by the shape of delivery at 41–44 h:

| delivery shape at 44 h | model | late Hm (41 → 44 h) |
|---|---|---|
| tapering | 12a (`f_exp × host`) | **falls** 5.63 → 4.14 |
| constant | Garnie Fig. 5B two-phase steps | flat 5.05 → 5.01 |
| accelerating | **Model 16** | **rises** 4.73 → 5.59 |
| *(observed)* | Garnie Dd2 | rises 5.17 → 5.83 |

A constant two-phase rate cannot reproduce the observed rise. Delivery is still accelerating at 44 h.

### Why Garnie's calibration, not Myburgh's

Models 12b–15b use the same exponential form with Myburgh's own coefficients, fitted to *his* data. On Dd2 those over-deliver at **every** age:

| age (h) | Garnie observed | Model 16 (A=7.95, B=9.63e-4) | Myburgh (A=13.1, B=8.3e-4) |
|--------:|----------------:|-----------------------------:|---------------------------:|
| 20 | 25.75 | 25.24 | 35.47 |
| 26 | 35.48 | 35.70 | 47.82 |
| 32 | 47.92 | 50.49 | 64.47 |
| 38 | 72.88 | 71.41 | 86.92 |
| 44 | 105.46 | 101.00 | **117.19** |

That ~11.7 fg over-delivery at 44 h is the origin of the 12b/13/14/15 family's systematic Hz excess — **all nine** Hz residuals on one sign (runs-test `z = -inf`, sign-test p = 0.004). Refitting the same functional form to Garnie's own cumulative inventory (R² = 0.990) is the like-for-like move:

- Hz bias gone: runs `z = -0.12`, sign p = 0.18, mean signed +0.83 fg
- **Model 13's MCHC raise becomes unnecessary.** Over-delivery was what exhausted the host; with Garnie's calibration the host keeps ~3.9 fg at 44 h on the plain 34 g/dL mean-cell budget. Two assumptions drop out at once.

---

## Process schematic

```mermaid
flowchart LR
  Host["conc_hb_rbc (finite)"] -->|"v_up = A·B·exp(B·t), absolute"| HTV["conc_hb_htv"]
  HTV -->|"k_release = k_Klemba · s_PM(t)"| Lumen["conc_hb_dv"]
  Lumen -->|"PM I/II/FP-2"| Fe2["conc_fe2pp"]
  Fe2 -->|"k_ox × O2"| Fe3aq["conc_fe3pp_aq"]
  Fe3aq <-->|"K_partition"| Fe3lip["conc_fe3pp_lip (buffer)"]
  Fe3aq -->|"k_hz (Myburgh eq. 4.53)"| Hz["conc_hz"]
```

---

## Parameters

| Constant | Value | Units | Source |
|----------|------:|-------|--------|
| `UPTAKE_A_FG` | 7.9471 | fg | Least-squares fit of `A·exp(B·t)` to Garnie Dd2 cumulative DV Fe (Hb+Hm+Hz), 9 ages, R² = 0.990 |
| `UPTAKE_B_PER_MIN` | 9.62985×10⁻⁴ | min⁻¹ | same fit |
| `N_FREE_PARAMS` | 2 | — | A and B are fitted to the scoring target |

Everything else is inherited unchanged from Model 12a.

**Honest accounting:** A and B are calibrated against the Garnie Dd2 inventory — the same in-sample status as the `f_exp` `a, b` of Models 2a/2b, and charged as 2 free parameters in AICc/BIC. This is an empirical delivery law, not a derived cytostome model. Guarded by `test_model16_uptake_is_garnie_calibrated_exponential`, which refits from `experimental_data.py` and fails if the constants drift.

---

## Alternatives checked and rejected

Before accepting a fitted delivery law, these published alternatives were checked. **None reproduces the Garnie time course.** Recorded so the search is not repeated.

### Lew / Mauritz / Ginsburg sigmoid — the only genuine non-fitted time course

The infected-RBC homeostasis model ([Mauritz et al., *PLoS Comput Biol* 2009](https://doi.org/10.1371/journal.pcbi.1000339)) encodes an explicit Hb consumption function, Text S1 eq. 22:

```text
Y_Hb(t) = Y_max_Hb · (1 + exp[(t½_Hb − t) / s_Hb])⁻¹
```

with (their Fig. 1) `t½_Hb = 30 h`, `s_Hb = 2 h`, and `Y_max_Hb = 0.7–0.8` of initial IRBC Hb. The curve was taken from Krugliak et al. 2002, not from any fractionation assay — so it is genuinely independent of our scoring target.

**Stage alignment checked and correct:** their time origin is invasion (`V_P⁰` is defined as "Initial **ring-stage** parasite volume"), the model spans 0–48 h, and `Y_Hb` is cumulative Hb removed from the host compartment — the same quantity as our `T(t)`. Directly comparable to our `age = 16 + t/60` axis.

**Rejected on magnitude:**

| age (h) | Garnie DV Fe | % of mean-cell budget | Lew sigmoid × 0.8 |
|--------:|-------------:|----------------------:|------------------:|
| 20 | 25.75 fg | 24.3 % | **0.57 fg** |
| 26 | 35.48 fg | 33.5 % | 10.11 fg |
| 32 | 47.92 fg | 45.2 % | 61.98 fg |
| 44 | 105.46 fg | 99.5 % | 84.70 fg |

At 20 h it is low by a factor of ~45, and its slope is far too steep — it moves 39.5 % of the budget between 20 and 30 h where Garnie moves 14.5 %.

**Do not treat this as evidence against the Garnie inventory.** The authors describe their own curve as loosely constrained: *"The stage-dependent changes in Hb consumption were defined within wide error margins."* It was built to drive an osmotic-homeostasis argument, not to be an accurate delivery law.

### Others, with their stage caveats

| source | what it gives | why it cannot be used |
|---|---|---|
| [Krugliak et al. 2002](https://doi.org/10.1016/s0166-6851(02)00081-6) | ~65 % of host Hb digested | Whole-cycle **integral**, not a rate. Stage-integrated. |
| [Elliott et al. *PNAS* 2008](https://doi.org/10.1073/pnas.0711067105) | Four uptake pathways; cytostome >50 % in trophozoites | Windows and proportions only, no flux. The "Big Gulp" is **ring-stage** and must not be applied to trophozoites — tested as [Model 15b](model15.md), worst Hm on the ladder (χ²_red 210). |
| [Milani et al. *Eukaryot Cell* 2015](https://doi.org/10.1128/EC.00267-14) | Cytostome morphology, actin-myosin motor | Trophozoite EM, no quantitative flux. |

### Open tension worth recording

Garnie's 44 h DV inventory is **99.5 %** of a mean-cell Fe budget, while the Krugliak/Lew consensus puts lifetime consumption at **65–80 %**. Reconciling them needs either an above-mean red cell (the [Model 13](model13.md) argument) or a fractionation that counts Fe those assays do not attribute to host-Hb digestion. Both consumption figures are loosely constrained, so this is a flag rather than a contradiction.

---

## Assumptions

- Cytostomal delivery is set by parasite machinery, not by host `[Hb]` (vesicular ingestion of bulk cytosol).
- Host `[Hb]` stays near MCHC as Hb is consumed, because the red cell loses volume with the protein (Myburgh §4.4.1.1).
- Delivery still accelerates through 44 h.
- Host Fe is finite and conserved; uptake stops only when the pool is spent.

---

## Fit vs Garnie Dd2

Protocol: [models.md](../models.md#fit-vs-garnie-dd2-tracking). Recompute with `python examples/run.py`.

| Series | RMSE (fg/cell) | MAE | mean signed | χ²_red | n |
|--------|---------------:|----:|------------:|-------:|--:|
| Hb | 0.45 | 0.39 | +0.29 | 1.63 | 9 |
| Hm | 0.62 | 0.43 | −0.26 | 4.92 | 9 |
| Hz | 2.51 | 1.95 | +0.83 | 0.22 | 9 |
| DV Fe | 2.71 | 2.08 | +0.87 | 0.29 | 9 |

Selection diagnostics (27 independent points; DV Fe excluded — it is their sum):

```text
n=27  k=2  chi2=60.9 (2.26/pt)  AICc=65.4  BIC=67.5
chi2/pt early(<=32h)=3.78  late=0.36
series  runs/exp      z   sign p
Hb        3/5.0    -1.63   0.5078
Hm        5/5.0    +0.00   0.5078
Hz        6/5.0    +0.82   0.5078
```

**No series shows systematic residual structure** — the first model in the 12b–15b lineage of which that is true. See [model_interpretation.md](../model_interpretation.md).

---

## Known behaviour / findings

1. **The late turnover is an uptake-law artifact, not chemistry.** Model 12a and Model 16 share identical crystallisation; only the delivery form differs, and that alone flips the late Hm direction.
2. **Model 12a still scores better in aggregate** (AICc 53.3 vs 65.4) and its advantage is **entirely early-phase** (χ²/pt early 2.76 vs 3.78; late 0.40 vs 0.36). Model 16 trades ~14 χ² units of early fit for a qualitatively correct late phase, one fewer parameter, and no systematic Hz bias.
3. **The remaining deficit is the release clock, not the uptake.** Pairing this uptake law with Model 15a's two-component lysis (`k_release = k_Klemba·[½ + ½·s_PM]`) drops χ² to 32.8 (AICc 39.8, k=3) — better than every model on the ladder including 12a. That combination is the obvious next rung; it is **not** implemented here because Model 16's one change is the uptake law.
4. **The 23 h Hm point (3.12 fg) is missed by every model on the ladder**, including this one. It sits above both neighbours with a large SEM and looks like assay scatter rather than a mechanism gap.
5. **A and B are not a mechanism.** A derived law — cytostome number and vesicle volume against parasite age — would replace this empirical fit and cost zero free parameters.

---

## How to run

```python
from haem_kinetics.models.model16 import Model16

model = Model16()
model.run(
    t=[0, 1700],
    init=[0.018, 0.0, 0.0, 0.36],
    t_eval=range(0, 1700, 20),
    plot='examples/model16.png',
)
model.score_vs_experiment()
print(model.format_fit_metrics())
print(model.format_selection() if model.select() else '')
```

---

## References

- Garnie LF, Egan TJ, Wicht KJ. *Commun. Biol.* (2025) 8:1564. [doi:10.1038/s42003-025-08991-z](https://doi.org/10.1038/s42003-025-08991-z) — Dd2 fractionation inventory that A and B are fitted to.
- Myburgh J. *Mathematical modelling of haem detoxification in* Plasmodium falciparum (2023) — exponential delivery form (his Model 2), the constant-`[Hb]_RBC` / shrinking-cytoplasm argument (§4.4.1.1), and aqueous-hematin crystallisation (eq. 4.53).
- Elliott DA, et al. *PNAS* (2008) 105:2463 — cytostomal vesicular uptake of bulk host cytosol.
