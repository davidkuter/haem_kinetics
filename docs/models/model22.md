# Model 22 — the DV lipid fraction measured per strain

![Model 22](../../examples/model22.png)

**Code:** [`haem_kinetics/models/model22.py`](../../haem_kinetics/models/model22.py)
**Up:** [Active models](../models.md) · **Prev:** [Model 21](model21.md)

## The change

One constant stops being shared between the strains:

```
Model 21   vol_fract_lip = 0.016      both strains
Model 22   vol_fract_lip = 0.0160     Dd2   (unchanged)
                         = 0.0208     NF54
```

Nothing else moves — no rate law, no schedule, no other constant.

The lipid fraction sets how much Fe(III) sits in the lipid phase rather than
the aqueous one, and crystallisation draws only from the aqueous pool. So it
fixes the **free-haem residence time**:

```
tau = (1 + k_eff) / k_hz ,    k_eff = lipid_over_aq_ratio(vol_fract_lip, K_partition)
```

More lipid → more haem held out of the crystallising pool → longer residence →
a larger standing Hm. It is the single constant the Hm series is most sensitive
to.

## Why the shared value was wrong

`vol_fract_lip = 0.016` is **not a measurement**. Myburgh's thesis §4.4.3.2
([`data/Myburgh_Heme models chapter.pdf`](../../data/)) builds it as:

| ingredient | value | strain |
|---|---|---|
| lipid:heme ratio (Pisciotta, sucrose-purified Hz) | 0.15 : 1 | **3D7** |
| Fe consumed, used to convert the ratio to an amount | 77 fg | **NF54** |
| → lipid volume | 0.0898 fL | |
| DV volume at 32 h (Gligorijevic) | 5.6 fL | **Dd2** |
| **0.0898 / 5.6** | **0.016** | mixed |

It divides **NF54's lipid amount by Dd2's DV volume**, with the lipid:heme
ratio itself from a third strain. That mixing was unavoidable: no per-strain DV
volume series existed, so one borrowed number had to serve both. The thesis is
explicit that constancy is an assumption too — *"it will be assumed that this
lip:aq ratio remains the same throughout the life-cycle"* — and the project
owner confirms the figure as an initial estimate by Egan, Myburgh and himself.

## What our own data says

Free haem is a **pure flux pool** in both strains — it has no reservoir
component (the F1 entry in [rejected_hypotheses.md](../rejected_hypotheses.md)
tests this: R = +0.12 ± 0.28 fg for Dd2, +0.46 ± 0.32 for NF54). So its
residence time is recoverable with no model at all,

```
tau(t) = Hm_measured(t) / delivery(t)
```

and inverting `tau = (1 + k_eff)/k_hz` gives `vol_fract_lip` at every age, with
errors propagated from the measured Hm SEM.

### Constancy holds — and it is now a test, not an assumption

| | lumen swing over the window | linear term buys |
|---|---|---|
| **Dd2** | **5.3×** (0.153 → 3.557 fL) | Δχ² = **0.08** |
| **NF54** | **11.1×** (0.141 → 2.745 fL) | Δχ² = **1.48** |

The measured lumen swings by an order of magnitude and the recovered fraction
does not track it: a constant fits at χ²_red **0.46** (Dd2) and **0.75**
(NF54). So the lipid volume scales with the DV volume, which is what a
*fractional* volume means. Myburgh's assumption survives contact with a
measured schedule.

### The strains differ, at 3.6 σ

| | recovered `vol_fract_lip` |
|---|---|
| Dd2 | 0.01414 ± 0.00090 |
| NF54 | 0.01895 ± 0.00061 |
| **ratio** | **1.340 ± 0.096** → **3.6 σ from equal** |

Cross-checked against a full-model χ² scan, which makes no quasi-steady
approximation: it returns **the same ratio, 1.34**, and a *uniform* 10 % higher
level in both strains. That uniformity is the expected signature of the
approximation — production lags delivery through the Hb and Fe(II) steps — and
correcting for it gives Dd2 **0.0156** and NF54 **0.0208**. Dd2 therefore keeps
0.0160, inside its own error, and only NF54 moves.

## What it buys

| | Dd2 χ² | Hb / Hm / Hz | NF54 χ² | Hb / Hm / Hz | joint |
|---|---|---|---|---|---|
| Model 21 | 30.8 | 2.17 / 0.61 / 0.64 | 77.0 | 2.45 / **7.55** / 1.00 | 107.8 |
| **Model 22** | 30.8 | 2.17 / 0.61 / 0.64 | **29.8** | 2.45 / **0.75** / 1.05 | **60.6** |

**NF54's free haem goes 7.55 → 0.75.** That series was roughly 77 % of NF54's
total error and had survived every rung since Model 7. Dd2 does not move at
all, because its lipid fraction does not change.

For the first time, **the two strains score alike on one chassis** — 30.8
against 29.8.

## Accounting

`N_FREE_PARAMS = 4`, one more than Model 21. The fraction is *derived* rather
than tuned, but it is derived from the same Hm series that is scored, so it is
not independent and is counted. The rung still wins decisively on NF54:
Δχ² = −47 for one parameter.

## Known limits

- A mild early deficit survives in NF54 (z = −1.7, −1.8 at 20 and 24 h). The
  recovered fraction is a little higher at 20 h (0.0245) than its constant
  value, but a *declining* fraction is not supported (Δχ² = 1.48), so this is
  left standing rather than fitted away.
- The **absolute level** still rests on Pisciotta's 3D7 lipid:heme ratio and on
  taking lipid density as water's. Only the **ratio between strains** is
  established here. A per-strain lipid measurement would replace both.
- Deriving the fraction directly from each strain's own Fe and own lumen,
  rather than from the residence time, gives Dd2 0.035 and NF54 0.088 — the
  same direction (ratio 2.56×) but absolute values the fit rejects. The gap is
  the envelope-versus-lumen one: Garnie's pHrodo **aqueous lumen** is not
  Gligorijevic's **total DV**. See
  [unifying_both_strains.md](../unifying_both_strains.md).
- The strain difference in **lysis** (`K_LYSIS_REF_PER_MIN`, 5.62×) is
  untouched and remains the ladder's one unexplained strain knob. Peptide
  backup can supply at most 2.47× of it — see R18.

## Reproduce

```python
from haem_kinetics.models.model22 import Model22
from haem_kinetics.models.nf54 import as_nf54

m = Model22()                      # or as_nf54(Model22)
m.run(plot=None, t=[0, 1700], init=[0.0, 0.0, 0.0, 0.36],
      t_eval=range(0, 1700, 20))
m.score_vs_experiment()
```
