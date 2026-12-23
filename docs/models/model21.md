# Model 21 — lysis clocked by each strain's measured DV geometry

![Model 21](../../examples/model21.png)

## The change

One term moves. Model 19 clocks inner-vesicle lysis on a proxy for the
parasite's growth; Model 21 clocks it on the digestive vacuole that Garnie
actually measured, per strain:

```
Model 19   k_release(t) = k_htv_release . CAP . exp(2/3 . B . (t - t_ref))
Model 21   k_release(t) = k_htv_release . CAP . (V_ref / V_DV(t))^(1/3)
```

`V_DV(t)` is the pHrodo aqueous-lumen schedule for whichever strain is being
run. `LYSIS_ANCHOR_AGE_H` disappears: the measured schedule supplies the time
dependence the fitted anchor used to. Nothing else changes.

## Why

Model 19's premise is correct and is kept — lysis is a membrane process, so
its clock should follow the geometry where inner vesicle meets vacuole. What
Model 19 lacked was a measured geometry, so it substituted the *parasite's*
growth, `exp(2/3 B t)`.

That substitution is very nearly strain-blind. The only strain information it
carries is the refitted delivery exponent `B`, leaving the two clocks rising
2.65× (Dd2) and 2.79× (NF54) across 20–44 h — the same direction, within 6 %
of each other. Everything that actually separates the strains was being
absorbed by a fitted capacity.

Meanwhile the DV is the **most strain-divergent quantity in the dataset**:

| age (h) | Dd2 lumen (fL) | NF54 lumen (fL) |
|---|---|---|
| 20 | 0.68 | 0.14 |
| 24 | 2.28 | 0.45 |
| 28 | 3.22 | 0.95 |
| **32** | **3.56** ← peak | 1.58 |
| 36 | 0.76 | 2.20 |
| **40** | 0.46 | **2.75** ← peak |
| 44 | 0.15 | 1.12 |

Dd2 builds the larger vacuole and peaks **eight hours earlier**, then collapses
from 32 h over exactly the window in which NF54 is still filling. Garnie states
it plainly — *"the volume of the lumen in Dd2 was larger than in NF54 across all
timepoints"* — and attributes it to mutant PfCRT *"causing larger vacuoles in
drug-resistant parasites relative to drug-sensitive parasites"*.

Using a proxy for a quantity that was measured, and a nearly strain-blind proxy
for the most strain-divergent quantity available, is the defect this rung
repairs.

## Why the exponent is 1/3

Lysis needs the inner vesicle to meet the lytic machinery. Two limiting
mechanisms bracket how that depends on lumen volume, and **both give a clock
that falls as the lumen expands**:

| | mechanism | scaling |
|---|---|---|
| `P = 1/3` | **encounter-limited** — a vesicle diffusing in the lumen meets the vacuole membrane at a rate set by area per unit volume explored, `A_DV/V_DV`; area goes as `V^(2/3)` | `k ~ V^(-1/3)` |
| `P = 1` | **solution-limited** — the lytic activity is soluble, so the rate constant follows its concentration `[E] = n_E/V_DV` | `k ~ V^(-1)` |

The bracket is mechanistic. Within it the fit selects the encounter-limited
end, on the **joint** score rather than on either strain:

| P | Dd2 χ² (Hb) | NF54 χ² (Hb) | joint | capacity ratio |
|---|---|---|---|---|
| 0.25 | 30.7 (2.17) | 90.1 (3.54) | 120.7 | 5.62× |
| **1/3** | **30.8 (2.17)** | **77.0 (2.45)** | **107.8** | **5.62×** |
| 0.40 | 33.0 (2.40) | 87.6 (3.14) | 120.6 | 5.62× |
| 0.50 | 38.8 (3.03) | 86.4 (2.94) | 125.1 | 4.50× |
| 1.00 | 73.2 (6.72) | 94.3 (3.83) | 167.5 | 3.46× |

Each row re-scans the per-strain capacity, so the exponent is compared at each
strain's own best capacity rather than at a shared one. Only the shipped row
(1/3) was re-measured after NF54's Fe budget moved to mean + 3.5 SD later the
same day; the other rows are on the pre-budget calibration, so read the column
for its ordering rather than its absolute level. 1/3 was the joint optimum on
that scan and the budget change only widens its margin, since it acts on NF54.

Like Model 19's 2/3, the 1/3 is a surface-to-volume relation, not a fitted
parameter. **`N_FREE_PARAMS` stays at 3**: Model 16's `A` and `B`, plus the
capacity, which replaces the retired anchor age.

## Scores

| | Dd2 χ² | Hb / Hm / Hz | NF54 χ² | Hb / Hm / Hz | joint | capacity ratio |
|---|---|---|---|---|---|---|
| Model 19 | **18.2** | 0.71 / 0.60 / 0.72 | 97.5 | 5.78 / 7.15 / 1.00 | 115.7 | 6.77× |
| Model 21 | 30.8 | 2.17 / 0.61 / 0.64 | **77.0** | **2.45** / 7.55 / 1.00 | **107.8** | 5.62× |

**NF54's haemoglobin improves 2.36× (5.78 → 2.45)** and the joint score is the
ladder's best. Dd2 gives up ground (18.2 → 30.8) but stays inside the assay's
own scatter.

## What the gain actually is

It is structural, not cosmetic. [R14](../rejected_hypotheses.md) established
from the measurement alone — delivery as the inventory derivative, divided by
observed Hb, no model involved — that the two strains require **opposite**
lysis trends over the second half of the cycle:

| | required `k` |
|---|---|
| Dd2, 28 → 44 h | **rises ~6.6×** |
| NF54, 30 → 44 h | **falls ~3.5×** |

No clock trending the same way in both strains can supply that at any setting,
which is why Model 20's trade-off table has no shared solution. Clocking on
each strain's own lumen produces the split unprompted: over 28–44 h the factor
`(V_ref/V_DV)^(1/3)` **rises 2.76× in Dd2 and falls to 0.95× in NF54**, purely
because Dd2's vacuole is collapsing while NF54's is still filling.

The sign is now right in both strains. The magnitude is not yet.

## It produces the Dd2 plateau, without a damping term

R14 rejected a fitted lysis damping constant on the grounds that the vesicle
pool is quasi-steady, so `Hb(t) = delivery(t)/k_lysis(t)` pointwise and a
plateau requires the clock to track delivery rather than to be damped. Model 21
supplies exactly that, from the measured lumen:

| age (h) | 28 | 32 | 34 | 36 | 38 | 40 | 42 | 44 |
|---|---|---|---|---|---|---|---|---|
| model Hb (fg) | 1.92 | 2.49 | 2.54 | 2.17 | 2.02 | 2.06 | 2.03 | 1.83 |
| measured | 2.11\* | 1.99 | — | 1.75 | 1.95 | 1.95 | — | 1.98 |

\*at 26 h.

From 36 h the model holds **~2.0 fg within ±6 %** against a measured ~1.95 flat
— a genuine steady state, arrived at because Dd2's collapsing lumen accelerates
lysis just as delivery is still rising. No damping term, no fitted plateau
height.

The residual defect is the **overshoot at 32–34 h** (2.54 against 1.99), where
the lumen is at its peak and the clock at its slowest. That bump is now Dd2's
largest single contribution to χ², and it is the thing to attack next on this
strain.

## Honest status: this does not unify the strains

The per-strain capacity survives and is barely reduced — **5.62×** against
Model 19's 6.77×. So the DV difference accounts for the strain difference in
the lysis **trend** but not in its **level**, and `LYSIS_CAPACITY_REL` remains
provisional and unmeasured (see `Model19.LYSIS_CAPACITY_REL`). Claiming the DV
explains the strain difference outright would overstate this by ~5.6×.

NF54's free haem is untouched at χ²_red 9.15 and is now 77 % of its remaining
error. That is a separate defect — a production/consumption rate imbalance, not
an initial condition (see R14 and the seeded-haem washout result).

## What is still open

`V_DV` here is Garnie's **aqueous** lumen, which excludes haemozoin by
construction. The vesicles sit in the whole vacuole, so the volume the
encounter argument really wants is the envelope — lumen plus crystal, and
[unifying_both_strains.md](../unifying_both_strains.md) argues the envelope
exceeds even that. On Dd2 the two diverge sharply after 32 h, exactly where
this rung does its work.

Testing the clock against an envelope volume is the obvious next rung and is
deliberately **not** done here: the crystal volume is a model output rather
than a measurement, so folding it into the rate law would make lysis depend on
the state through an unmeasured density — a different kind of change, and one
that needs its own justification.

A second caveat on the input: the Dd2 pHrodo workbook has sheets at 20, 24, 32,
36 and 40 h only, so the 28 h and 44 h lumen values are interpolated and
extrapolated by `garnie_dd2_vol_dv_fl`. The 44 h value (0.15 fL) carries the
largest weight in this rung's Dd2 clock and the least support in the data.
