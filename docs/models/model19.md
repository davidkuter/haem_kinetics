# Model 19 — lysis limited by membrane area, not parasite mass

`haem_kinetics/models/model19.py`. Chassis: Model 18. Single change, one
exponent:

```
Model 18:  k_release(t) = k_htv_release · exp(    B·(t − t_ref))
Model 19:  k_release(t) = k_htv_release · exp(⅔·B·(t − t_ref))
```

`B` is Model 16's delivery exponent, already fitted. **The ⅔ is geometry, not
a fit**, and costs no parameter.

## Why ⅔

Model 18 scaled lysis by the parasite's growth, which made
`Hb_ss = v_up/k_release` exactly constant and left predicted Hb flat
(1.52 → 1.54 fg over 20–44 h) where the measurement rises 1.215 → 1.976.

The flatness was the clue. **Delivery is a volume process** — bulk cytosol
ingested per unit time, scaling with parasite mass. **Lysis of the inner
vesicle is a membrane process**: the cargo is released where vesicle membrane
meets the DV, and capacity for that scales with membrane area. Area goes as
volume^⅔, so if delivery rises as `exp(B·t)` the clock should rise as
`exp(⅔·B·t)`.

It is also the right size. Solving the standing pool from the data, the clock
must rise by (delivery rise)/(Hb rise) = 4.32/1.63 = **2.66×** across 20–44 h:

| clock | rise 20–44 h |
|---|---|
| `exp(B·t)` — Model 18 | 4.32× |
| **`exp(⅔·B·t)` — Model 19** | **2.65×** |
| `exp(½·B·t)` | 2.08× |
| `s_PM` — Models 6–17 | 2.48× |
| *required* | *2.66×* |

These moved when transport was reweighted on 2026-12-23 (every entry but
`s_PM` is a function of `B`; see [transport_calibration.md](../transport_calibration.md)),
and the agreement improved sharply: the geometric ⅔ now lands within **0.2 %**
of the requirement, against 2.41× vs 2.30× (4.8 %) before. Nothing was tuned to
achieve that — `B` was refitted against the transport measurement alone, with no
reference to the Hb series.

Fitting the exponent freely gives 0.631; the geometric ⅔ scores slightly
better than the free optimum on the anchor grid, so nothing is gained by
fitting it.

## Scores (Dd2, 27 points)

| model | χ² | k | AICc | BIC | Hb | Hm | Hz |
|---|---|---|---|---|---|---|---|
| Model 16 | 38.94 | 2 | 43.44 | 45.53 | 2.85 | 0.68 | 0.79 |
| Model 17b | 26.21 | 3 | 33.25 | 36.10 | 1.51 | 0.50 | 0.90 |
| Model 18 | 22.61 | 3 | 29.65 | 32.50 | 1.15 | 0.47 | 0.89 |
| **Model 19** | **18.83** | **3** | **25.88** | **28.72** | **0.74** | 0.46 | 0.88 |

Best χ², AICc and BIC in the ladder, at the same parameter count as 17b and
18. The gain is where the mechanism acts: assay Hb now **rises** 1.350 → 2.124
fg against the measured 1.215 → 1.976, with mean signed error −0.045 fg. Runs
tests +1.12 / 0.00 / −1.04, sign tests p ≥ 0.5, iron conserved to 1e-4 fg, no
negative species. Not a relabel of Model 18: Hb differs 0.58 fg, Hz 0.54 fg.

## Accounting

`N_FREE_PARAMS = 3`, unchanged from Model 18: Model 16's A and B plus
`LYSIS_ANCHOR_AGE_H`. The exponent is **not** a fourth parameter. The anchor
is a calibration and is labelled one; the fitted 38 h implies

| age | 20 h | 26 h | 32 h | 38 h | 44 h |
|---|---|---|---|---|---|
| t½ | 38.6 min | 31.0 | 24.9 | **20.0** | 16.1 |

so lysis reaches Klemba's measured t½ ≤ 20 min in the mature trophozoite and
stays under it — the sense in which that measurement is an upper bound.

## What is unchanged

Everything else is Model 18: `s_PM` absent from both of its former roles, the
vesicle compartment retained for the structural reason that saturated
Michaelis–Menten digestion cannot hold a standing Hb pool, Garnie-calibrated
delivery, and Model 12a aqueous crystallisation chemistry.

## Known limits

Hz carries a mean signed error of −0.74 fg — the model runs slightly low on
crystal. And NF54 remains unfixed by any clock on this chassis, its
haemoglobin over-predicted roughly fourfold whatever the lysis rate; see
`../lysis_strain_difference.md` and `models/model21.md`.
