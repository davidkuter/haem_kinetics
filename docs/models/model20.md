# Model 20 — one lysis law for both strains, set by the measured vacuole

`haem_kinetics/models/model20.py`. Chassis: Model 19. Single change:

```
Model 19:  k_release(t) = k_Klemba · exp(⅔·B·(t − t_ref))     per-strain anchor
Model 20:  k_release(t) = k_Klemba · V_ref / V_env(t)         one shared V_ref
```

`V_env(t)` is the running maximum of that strain's **measured** aqueous lumen
volume; `V_ref = 4 fL` is a single constant shared by both strains.

## Why

The ladder's binding requirement is one model fitting Dd2 **and** NF54.
Model 19 does not — Dd2 χ² 18.8, NF54 3005. Every clock in Models 6–19 is
built from age or parasite growth, so it has the **same shape in both
strains** and differs only through a fitted per-strain anchor. No setting of
that anchor fits both.

Model 20 makes the clock a function of something measured separately in each
strain and strongly different between them. The lumens peak eight hours apart:

| | 20 h | peak | 44 h |
|---|---|---|---|
| Dd2 | 0.68 fL | 3.56 @ 32 h | 0.15 fL |
| NF54 | 0.14 fL | 2.74 @ 40 h | 1.12 fL |

So one law yields two materially different clocks with **no strain-specific
parameter**.

## Scores

| | χ² | k | AICc | BIC | Hb | Hm | Hz |
|---|---|---|---|---|---|---|---|
| Model 19 Dd2 | **18.8** | 3 | 25.9 | 28.7 | **0.74** | 0.46 | 0.88 |
| **Model 20 Dd2** | 107.9 | 3 | 115.0 | 117.8 | 10.52 | 0.47 | 1.00 |
| Model 19 NF54 | 3004.7 | 3 | 3012.1 | 3013.8 | 419.2 | 9.06 | 1.01 |
| **Model 20 NF54** | **110.8** | 3 | 118.3 | 120.0 | **4.54** | 10.15 | 1.14 |

**Joint χ² 3023.5 → 218.8**, a 13.8-fold improvement, and the two strains are
now comparable (108 vs 111) rather than one being unfittable. Parameter count
for the pair falls from six (A, B and an anchor per strain) to five (A, B per
strain plus one shared `V_ref`).

Iron is conserved on both strains and no species goes negative.

## Why the running maximum

A vacuole membrane that has grown does not shrink back. The *aqueous* lumen
falls late because crystal displaces it — haemozoin is **83 %** of Dd2's DV by
44 h — so a 23× aqueous collapse is only a ~4× fall in membrane-enclosed
volume. Using the raw lumen makes Dd2's clock spike as the lumen vanishes
(t½ → 0.7 min at 44 h) and drains haemoglobin the data say is still there.
The envelope is bounded by construction, costs no parameter (peak ages come
from the measured volume fits), and fits better: joint 219 against 249.

## Honest status of the reasoning

**This is an empirical result, not a derivation.** An earlier draft argued
that the required clock "reverses" between strains — rising 2.68× in Dd2,
falling to 0.81× in NF54 — from solving `k = (v_up − dHb/dt)/Hb`. That
inversion assumes Hb is at quasi-steady state, and it is not: the clock moves
by more than an order of magnitude across the window, so Hb is a transient.
In the shipped model **both** clocks fall (Dd2 0.19×, NF54 0.05×). The fit is
14× better jointly; the mechanism-level reason is not established.

The candidate reading — a fixed per-parasite amount of vesicle-lysing
activity diluted by the vacuole, so `k ∝ 1/V` — is offered as an
interpretation of the form, not as its justification.

## Known limits, left standing

- **Dd2's haemoglobin**, χ²_red 10.5 against Model 19's 0.74 on its own tuned
  clock, with a systematic runs test (z = −2.33). This is the price of
  sharing the law, and it is real: no configuration scanned — raw lumen or
  envelope, with or without a saturating offset, `V_ref` from 0.1 to 15 fL —
  fits both strains' Hb well at once.
- **NF54's free haem** is now the worst single series at χ²_red 10.15, with
  all residuals one sign (sign test p = 0.016).

Ruled out as causes: **delivery** (a shared A, B fitted to the pooled
inventory changes `v_up` by < 1.2×, against a 2–10× deficit) and the
**crystal volume** (including it moves the joint fit by 1 unit).
