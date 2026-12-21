# Model 17 / 17b

**Code:** [`model17.py`](../../haem_kinetics/models/model17.py), [`model17b.py`](../../haem_kinetics/models/model17b.py)
**Up:** [Model index](../models.md) · **Prev:** [Model 16](model16.md) · **Next:** [Model 99](model99.md)

Model 16 with **inner-vesicle lysis decoupled from the plasmepsin blot**. One change: `k_release` no longer follows `s_PM(t)`.

**Result:** removes a 0.65 fg spurious Hb bump at 25 h *and* the simultaneous 63 % collapse in haem production rate — one artifact visible in two pools. Hm χ²_red 4.92 → 1.83, total χ² 60.9 → 50.2, at no added parameter. Hb runs low early, and that shortfall is left standing.

---

## The defect

Model 6 set `k_release(t) = k_Klemba · s_PM(t)`, and Models 7–16 inherited it. `s_PM` is the Garnie Fig. 3 plasmepsin immunoblot:

| age (h) | `s_PM` | implied release t½ |
|--------:|-------:|-------------------:|
| 20 | 0.4054 | 49.3 min |
| 24 | **0.3117** | **64.2 min** |
| 28 | 0.5053 | 39.6 min |
| 44 | 1.0036 | 19.9 min |

The blot **dips 23 %** at 24 h. Through the coupling that slows lysis, cargo backs up in the inner-vesicle pool, and assay Hb shows a bump peaking at 25.2 h.

**Because Fe is conserved, that is also an Hm defect.** Haem held in the vesicle pool is haem not in the free pool:

```text
age |      Model 16       |  Model 17 (decoupled)
    |   Hb    dHm/dt      |   Hb    dHm/dt
  19|   1.51    0.158     |   0.64    0.093
  22|   1.92    0.058  <--|   0.77    0.091
  25|   2.55 <--0.242     |   0.91    0.108
  28|   2.31    0.154     |   1.08    0.128
```

Haem production collapses 0.158 → 0.058 fg/h (−63 %) exactly as Hb peaks, then overshoots to 0.242 fg/h as the backlog clears. The Hb bump and the Hm stall are **the same event**. Removing the coupling removes both together — bump 0.65 → 0.00 fg, `dHm/dt` smooth throughout.

## Why the coupling was wrong in kind

1. **No causal route.** Inner-vesicle membrane rupture is a fusion/lysis event; plasmepsins act on Hb only *after* it reaches the lumen (the argument already made in [Model 14a](model14.md)).
2. **Wrong quantity.** `s_PM` is an *amount*. It belongs where it already is — digestion, where `Vmax ∝ [E]` — and says nothing about the kinetics of a membrane event.
3. **Quantitatively incompatible with the only cited bound.** `s_PM(20 h) = 0.41` implies t½ = 49 min, **2.5× slower** than Klemba's t½ < 20 min.
4. **The dip rests on the weakest point in the blot.** 24 h is the one age where the Figshare spreadsheet dropped an outlier (PM I: NF2; PM IV: NF1), so n = 3 against n = 4 elsewhere.

Monotone repairs were tested and are **not** sufficient, which is what isolates point 3 as the deeper cause:

| blot treatment | bump (fg) | χ² |
|---|---:|---:|
| raw (Model 16) | 0.65 | 60.9 |
| isotonic (PAVA) | 0.45 | 74.4 |
| cumulative max | 0.28 | 56.6 |
| **decoupled (Model 17)** | **0.00** | **50.2** |

Isotonic regression makes it *worse*: it pools 20 h and 24 h down to 0.359, slowing early release further. Even with the dip fully removed the early **level** still inflates standing cargo.

---

## Model 17b — the damped variant

```text
k_release(t) = k_Klemba · [f + (1 − f) · s_PM(t)]     f = 1/2
```

Keeps a constitutive Klemba floor while letting part of lysis track the blot, so early t½ is ~28 min rather than 49. **Best-scoring model on the ladder:** χ² = 32.8, AICc = 39.8 at k = 3, against Model 12a's 46.3 / 53.3.

**Discount that number.** `f` is a fitted parameter in all but name:

- Model 13 (`f = 0`) is biased **high** on Hb (+0.52 fg); Model 14a (`f = 1`) biased **low** (−0.25 fg). They bracket the data, so any intermediate `f` beats both ends.
- Sweeping `f` puts the optimum at ≈ 0.42; the chosen 0.5 is within 6 %.
- `f` ↔ `k_htv_release` correlate at −0.81, so `f` and the Klemba half-life cannot be pinned independently.

17b shows that *some* accelerating lysis clock closes the gap — a real result, and the direction Model 6 was reaching for — without establishing that this one is correct.

---

## Fit vs Garnie Dd2

| | Model 16 | **Model 17** | **Model 17b** | Model 12a |
|---|---:|---:|---:|---:|
| Hb RMSE / χ²_red | 0.45 / 1.63 | 0.60 / 3.41 | **0.40 / 1.03** | 0.33 / 0.74 |
| Hm RMSE / χ²_red | 0.62 / 4.92 | 0.56 / **1.83** | 0.57 / 2.32 | 0.93 / 4.30 |
| Hz RMSE / χ²_red | 2.51 / 0.22 | 3.03 / 0.34 | 2.85 / 0.30 | 2.18 / 0.10 |
| DV Fe RMSE | 2.71 | 2.71 | 2.71 | 2.56 |
| k | 2 | **2** | 3 | 3 |
| χ² (27 pts) | 60.9 | 50.2 | **32.8** | 46.3 |
| AICc | 65.4 | 54.7 | **39.8** | 53.3 |
| Hz runs *z* | +0.82 | −0.12 | −0.12 | +0.40 |
| Hb bump | 0.65 fg | **0.00** | **0.00** | — |
| late Hm | rising | rising | rising | falling |

Model 17b is the first model on the ladder to beat Model 12a on AICc while also getting the late Hm direction right.

---

## Known behaviour / findings

1. **The artifact was one event in two pools.** Confirmed by removal: bump and `dHm/dt` stall vanish together. Pinned by `test_model17_removes_the_hb_bump_and_the_hm_stall`.
2. **Model 17's Hb shortfall is deliberate.** A single constant rate cannot serve both ends — Models 14a/14b bracketed that. Standing cargo `n_HTV ≈ v_up / k_release` is too small early (Hb signed −0.37 fg, χ²_red 3.41). Left standing as an informative failure: it says lysis **accelerates** with development. Guarded by `test_model17_hb_shortfall_is_left_standing`.
3. **Hb residuals remain mildly systematic** in both 17 and 17b (runs *z* = −1.87, sign p = 0.039). Neither release law is the final answer.
4. **Hz drifts slightly high** relative to Model 16 (signed +0.83 → +1.52) because faster early release moves Fe down the pathway sooner. Still unbiased by the runs test (*z* = −0.12).
5. **The data may contain a real bump.** Garnie's Hb has a local maximum at 26 h (2.11 fg vs 1.44 at 23 h and 1.65 at 29 h, SEM 0.335). "No bump at all" may overcorrect; the blot coupling over-amplified a feature that is partly real.

---

## Ranked next step

Replace `f` with a **measured developmental clock for inner-vesicle lysis**, bounded by Klemba's t½ and with no free amplitude. That converts 17b from a calibration into a prediction and would resolve finding 3. Until such a measurement exists, Model 17 is the defensible rung and 17b is its upper bound on achievable fit.

---

## How to run

```python
from haem_kinetics.models.model17 import Model17

model = Model17()
model.run(t=[0, 1700], init=[0.018, 0.0, 0.0, 0.36],
          t_eval=range(0, 1700, 20), plot='examples/model17.png')
model.score_vs_experiment()
print(model.format_fit_metrics())
model.select()
print(model.format_selection())
```

---

## References

- Klemba M, Beatty W, Gluzman I, Goldberg DE. *J. Cell Biol.* (2004) 164:47–56. [doi:10.1083/jcb.200307147](https://doi.org/10.1083/jcb.200307147) — delivery t½ < 20 min bound.
- Garnie LF, Egan TJ, Wicht KJ. *Commun. Biol.* (2025) 8:1564. [doi:10.1038/s42003-025-08991-z](https://doi.org/10.1038/s42003-025-08991-z) — Fig. 3 plasmepsin blot; Figshare raw data records the dropped 24 h outlier.
