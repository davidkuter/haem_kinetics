# Model 18 — lysis clocked by parasite growth; `s_PM(t)` removed

`haem_kinetics/models/model18.py`. Chassis: Model 16. Single change:

```
k_release(t) = k_htv_release · exp(B·(t − t_ref))        (Model 18)
k_release(t) = k_htv_release · s_PM(t)                   (Model 16)
```

`B` is the delivery exponent **already fitted** in Model 16. No new functional
form is introduced — the clock is Model 16's own delivery law.

## Scores (Dd2, 27 points)

| model | χ² | k | AICc | BIC | Hb | Hm | Hz |
|---|---|---|---|---|---|---|---|
| Model 16 | 38.94 | 2 | 43.44 | 45.53 | 2.85 | 0.68 | 0.79 |
| Model 17 | 54.39 | 2 | 58.89 | 60.98 | 4.59 | 0.48 | 0.97 |
| Model 17b | 26.21 | 3 | 33.25 | 36.10 | 1.51 | 0.50 | 0.90 |
| **Model 18** | **22.61** | **3** | **29.65** | **32.50** | **1.15** | 0.47 | 0.89 |

Best fit and best AICc/BIC in the ladder, at the same parameter count as 17b,
while **removing** a data dependency rather than adding one. Runs tests
z = −0.82 / 0.00 / −1.04 and sign tests p ≥ 0.5 on all three series.

## NF54 (21 points) — fails, and usefully

| model | χ² | k | AICc | Hb | Hm | Hz |
|---|---|---|---|---|---|---|
| Model 17 | 3728.9 | 2 | 3733.6 | 500.7 | 30.96 | 1.01 |
| Model 17b | 7338.8 | 3 | 7346.2 | 1016.6 | 30.83 | 0.98 |
| Model 18 | 9254.4 | 3 | 9261.8 | 1290.2 | 30.79 | **1.05** |

Run on NF54's own volume schedule, Fe budget and target, with delivery
refitted to NF54's inventory. **Haemozoin transfers (χ²_red ≈ 1); the
partition does not.** The model puts ~2 fg in Hb where NF54 measures 0.3–1.6,
and under-predicts free haem throughout — the strain difference in the
opposite direction to Dd2.

The ordering is also informative: on NF54 the clock that *fits Dd2 best* does
*worst*, because a slower early clock holds even more Hb. NF54's Hb SEMs are
very tight (0.019 fg at 28 h), so these χ² values are large by construction;
the direction matters, not the magnitude.

Two things are mixed into that failure and should be separated before reading
it as a mechanism result: NF54 reaches 119.5 fg Fe/cell at 44 h against the
106 fg mean-cell budget, so the host is exhausted before the last timepoint
(the late cliff in the figures), and the enzyme schedule removed here was NF54
data to begin with.

## Why `s_PM` had to go

It entered in two places and only one ever did anything:

| role | effect |
|---|---|
| protease schedule, `[E](t) = s_PM·n_E/V_DV(t)` | **0.0001 χ²** — inert |
| lysis clock, `k_release = k_Klemba·s_PM(t)` | **15.5 χ²** — load-bearing |

The inert half means **Model 3 is a numerical relabel of Model 2b** — its one
documented mechanistic change does nothing (both pinned by tests).

The load-bearing half was never a mechanism for the job it was doing.
Plasmepsins are aspartic proteases acting on haemoglobin; they are not the
activity that lyses a transport-vesicle membrane. `s_PM` was an empirical
maturation curve standing in for one, and it carried two liabilities: a 23 %
dip at 24 h that put a bump in predicted Hb which the data do not support, and
NF54 provenance driving Dd2 runs (every blot in the Garnie workbook is
labelled `NF 1`–`NF 4`).

## Why growth is the right driver

Hb sits in a compartment with first-order escape, so `Hb_ss = v_up(t)/k_release(t)`.
Measured Hb rises **1.63×** across 20–44 h while delivery rises **3.73×**, so
`k_release` must rise with delivery. It is the same parasite doing both: the
biosynthetic expansion driving cytostomal ingestion also delivers hydrolytic
capacity to the DV. Scaling lysis by that growth makes `Hb_ss` constant and
turns the observed rise into the transient from the 16 h seed.

Clock comparison, normalised to 44 h:

| age | 20 | 24 | 28 | 32 | 36 | 40 | 44 | rise |
|---|---|---|---|---|---|---|---|---|
| `s_PM` | 0.404 | **0.311** | 0.503 | 0.740 | 0.871 | 0.993 | 1.000 | 2.48× |
| growth | 0.268 | 0.334 | 0.416 | 0.518 | 0.645 | 0.803 | 1.000 | 3.73× |

Not a relabel: monotone against dipped, 3.73× against 2.48×, and the
trajectories differ by 1.05 fg in assay Hb and 0.96 fg in Hz.

## Why the vesicle compartment stays

Removing it and letting Hb stand in the lumen fails structurally, not
numerically. At the measured inventory (~2 fg Fe in ~3 fL) haemoglobin is
**~3 mM tetramer** against protease `Km` of 0.29–4.0 µM — `[S]/Km` = 750–10 000,
so digestion runs **zero-order** at `Vmax`. Then `dHb/dt = v_up − Vmax` has no
stable fixed point, and scanning digestive capacity gives a knife-edge:

| capacity scale | lumen Hb at 44 h |
|---|---|
| 1e−2 | 0.000 fg |
| 1e−3 | 50.3 fg |

Nothing lands near the measured 2 fg. A saturating Hb pool cannot come from
saturated Michaelis–Menten digestion; it needs a compartment with first-order
escape. **That is the vesicle's justification, and it is independent of
Klemba.**

## Accounting

`N_FREE_PARAMS = 3`: Model 16's A and B, plus `LYSIS_ANCHOR_AGE_H` — the age
at which lysis runs at Klemba's measured `t½ ≤ 20 min`. A calibration, labelled
as one, same status as Model 17b's fitted `f`. The fitted 34 h sits in the
mature-trophozoite window Klemba worked in; implied `t½` runs 43 min at 20 h,
20 min at 34 h, 11.6 min at 44 h.

## Known limit, left standing

Predicted Hb is nearly flat (1.52 → 1.54 fg over 20–44 h) where the
measurement rises 1.215 → 1.976. `Hb_ss` is constant by construction once the
transient decays, so the residual slope is real and unexplained.
