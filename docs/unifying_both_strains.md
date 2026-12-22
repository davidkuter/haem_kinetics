# Fitting Dd2 and NF54 with one model

The binding requirement: **one model, decent fits to both strains.** Model 19
does not meet it — Dd2 χ² 18.8, NF54 χ² 3005. This file records where that
stands and what has been ruled in and out.

## Why it is hard, stated exactly

Solving the lysis clock from each strain's own data,
`k(t) = (v_up − dHb/dt)/Hb`:

| | 20 h | 44 h | change |
|---|---|---|---|
| Dd2 required `k` | 1.08 h⁻¹ | 2.89 h⁻¹ | **rises 2.68×** |
| NF54 required `k` | 6.35 h⁻¹ | 4.70 h⁻¹ | **falls to 0.81×** |

**The clock must move in opposite directions.** Any clock built from parasite
age or growth rises in both, which is why every growth-based rung fits Dd2 and
fails NF54.

## The one measured quantity that also reverses

DV lumen volume, because the strains' vacuoles peak 8 h apart:

| | 20 h | peak | 44 h | net |
|---|---|---|---|---|
| Dd2 | 0.68 fL | 3.56 @ 32 h | 0.15 | **falls 0.23×** |
| NF54 | 0.14 fL | 2.74 @ 40 h | 1.12 | **rises 7.9×** |

So `k ∝ V^(−p)` gives a rising clock in Dd2 and a falling one in NF54 **with
no strain-specific parameter**.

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

**Next concrete step:** find out whether Dd2's deficit is in the clock or in
the delivery it is divided by. `Hb_ss = v_up/k`, and `A`, `B` were fitted per
strain to totals that may over-read (see `constants.py`). Refitting delivery
jointly, or testing whether a single shared delivery law plus the shared
volume clock closes Dd2's level, is the cheapest remaining test and needs no
new data.
