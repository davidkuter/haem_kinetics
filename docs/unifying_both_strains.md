# Fitting Dd2 and NF54 with one model

The binding requirement: **one model, decent fits to both strains.** Model 19
does not meet it — Dd2 χ² 18.8, NF54 χ² 3005. This file records where that
stands and what has been ruled in and out.

## Why it is hard

Every clock in Models 6–19 is built from age or parasite growth, so it has the
same shape in both strains and differs only through a fitted per-strain
anchor. No setting of that anchor fits both.

**Correction to an earlier version of this page.** It argued that the required
clock "reverses" — rising 2.68× in Dd2 and falling to 0.81× in NF54 — from
solving `k = (v_up − dHb/dt)/Hb`. That inversion assumes haemoglobin is at
quasi-steady state, and it is not: the clock moves by more than an order of
magnitude across the window, so Hb is a transient. In the model that actually
works, **both** clocks fall (Dd2 0.19×, NF54 0.05×). The numbers below are
kept because the inversion is still a useful descriptive summary of the data,
but it is not a constraint the model has to satisfy.

| | 20 h | 44 h | change |
|---|---|---|---|
| Dd2 required `k` | 1.08 h⁻¹ | 2.89 h⁻¹ | **rises 2.68×** |
| NF54 required `k` | 6.35 h⁻¹ | 4.70 h⁻¹ | **falls to 0.81×** |

Read as a descriptive summary only, for the reason above.

## The one measured quantity that also reverses

DV lumen volume, because the strains' vacuoles peak 8 h apart:

| | 20 h | peak | 44 h | net |
|---|---|---|---|---|
| Dd2 | 0.68 fL | 3.56 @ 32 h | 0.15 | **falls 0.23×** |
| NF54 | 0.14 fL | 2.74 @ 40 h | 1.12 | **rises 7.9×** |

So `k ∝ V^(−p)` gives two **materially different clock shapes** from one law,
**with no strain-specific parameter** — which is what the rung needed. (Under
the envelope both clocks fall; they differ in how fast and when.)

**R6 tested the wrong sign.** It used `k ∝ V^(+2/3)` (membrane area). The data
want a negative exponent. That was my error, and it is why R6's rejection does
not close this direction.

## What a shared volume clock achieves

All variants below use **one shared law, no strain-specific lysis parameter**;
only the measured volume trajectories differ.

| lysis law | Dd2 χ² | Dd2 Hb | NF54 χ² | NF54 Hb | joint |
|---|---|---|---|---|---|
| Model 19 growth clock, **per-strain** anchor | **18.8** | **0.74** | 3005 | 419.2 | 3024 |
| `k ∝ V^(−1)` shared | 162.0 | 16.60 | 92.3 | 2.61 | 254 |
| `k ∝ 1/(V+V₀)` shared | 162.0 | 16.57 | 87.0 | 1.91 | 249 |
| **`k ∝ 1/(Vₑₙᵥ+V₀)`, envelope** | **130.1** | **12.95** | **87.7** | **1.68** | **218** |

`Vₑₙᵥ` is the running maximum of the lumen volume — a vacuole membrane that
has grown does not shrink back; the *aqueous* lumen falls late because crystal
displaces it (83 % of Dd2's DV by 44 h).

**Joint χ² improves 14-fold, and NF54's haemoglobin goes from 419 to 1.68.**
That is the first time NF54 has been fitted at all.

## What is ruled out

- **Adding the growth term back** (`k ∝ exp(⅔B t)·V^(−p)`): joint 2641, far
  worse. The growth term pushes NF54's clock up, the wrong way.
- **Diluting by lumen + crystal** instead of lumen alone: joint 253 vs 254 —
  no effect, the same null R6 found.
- **Saturating the dilution** alone: 249 vs 254, marginal.

## What remains

**Dd2's haemoglobin is uniformly too low**, by 2–10×:

| age | Dd2 obs | model | NF54 obs | model |
|---|---|---|---|---|
| 20 | 1.22 | 0.11 | 0.32 | 0.06 |
| 26 | 2.11 | 0.51 | 0.34 | 0.20 |
| 32 | 1.99 | 0.87 | 0.61 | 0.54 |
| 38 | 1.95 | 0.29 | 1.12 | 1.16 |
| 44 | 1.98 | 0.20 | 1.59 | 0.89 |

NF54's shape is right. Dd2's is low throughout and non-monotone. Note the
**ratio** is well captured where the envelope applies — at 44 h the envelope
volume ratio is 1.30 against an observed Hb ratio of 1.25 — so this looks like
a level problem in Dd2 rather than a shape problem.

**Delivery is ruled out as the cause.** A shared `A`, `B` fitted to the pooled
inventory (A = 8.7981 fg, B = 9.6124e-4 /min, R² 0.930) changes `v_up` by less
than 1.2× in either strain, against a 2–10× deficit in Dd2's Hb.

**Built as Model 20** (`models/model20.py`): `k = k_Klemba · V_ref / V_env(t)`
with one shared `V_ref = 4 fL`. Dd2 χ² 107.9, NF54 110.8, joint 218.8 against
Model 19's 3023.5 — and the two strains are now comparable rather than one
being unfittable. Parameter count for the pair falls from six to five.

**What remains.** Dd2's Hb is still χ²_red 10.5 (runs z = −2.33, systematic)
and NF54's Hm is now the worst series at 10.15 (sign test p = 0.016, all
residuals one sign). Those are the two targets.
