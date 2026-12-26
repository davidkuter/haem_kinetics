# Model 22 — the Fe(III) lipid-partitioning capacity, calibrated per strain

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

> **Read this before quoting the rung.** `vol_fract_lip` and `K_partition`
> enter the integrated equations **only** through the aqueous fraction
> `φ = (1−f)/(1+f+f·K_p)`, so only **φ** is identifiable.
> [`model_interpretation.md`](../model_interpretation.md) already records their
> correlation as **−0.960** and recommends reporting φ rather than the two
> separately. This rung moves **φ from 0.1333 (Dd2) to 0.1053 (NF54), a factor
> of 1.27**, and the *identical* fit is obtained by keeping `f = 0.016` and
> raising `K_partition` from 398 to **520.5**. What is calibrated is a
> per-strain **partitioning capacity** — volume × affinity. It is **not** a
> measured lipid volume. See [§What this does not establish](#what-this-does-not-establish).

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

### No time trend, and structured alternatives are crushed

A linear term buys Δχ² = **0.08** (Dd2) and **1.48** (NF54); a constant fits at
χ²_red **0.46** and **0.75**. Alternatives fare far worse (Δχ² against the
constant, Dd2 / NF54):

| alternative | meaning | Δχ² |
|---|---|---|
| `f ∝ 1/V_DV` | constant lipid *amount* | +126 / +503 |
| `f ∝ Hz/V_DV` | lipid tracks the crystal | +165 / +235 |
| `f ∝ T(t)` | lipid grows with cumulative Fe | +44 / +141 |

Two qualifications. **Absence of a trend is not proof of constancy**: the 2 σ
slope band still permits a **±37 % (Dd2) / ±23 % (NF54)** drift across the
window — a within-strain drift as large as the between-strain difference
claimed here is *not* excluded. And `τ = Hm/delivery` is **volume-free**, so
"the fraction does not track the lumen" is not something this derivation could
have discovered; the lumen enters only through the alternatives above. (An
earlier version of this page quoted 5.3× and 11.1× lumen swings; the actual
swings over the scored ages are **23.3×** and **19.5×**.)

### The strains differ — at about 1.4 σ, not 3.6 σ

| error model | ratio | significance |
|---|---|---|
| Hm SEM only | 1.340 ± 0.096 | 3.6 σ |
| **+ delivery covariance** | **1.294 ± 0.213** | **1.4 σ** |

The first row propagates the Hm error bars alone. But the recovered fraction
depends on `delivery = A·B·exp(B·t)`, itself a per-strain χ² fit whose A and B
are correlated at **r = −0.98** and which carries 3–16 % uncertainty across the
window. Propagating that as well — 3000 draws over the joint covariance *and*
the Hm SEM — gives **1.4 σ, with 7.4 % of draws at ratio ≤ 1**. The full-model
χ² scan holds A and B fixed too, so it does not repair this. **1.4 σ is the
defensible figure.**

`k_hz` does cancel: the ratio moves only 1.376 → 1.314 across `k_hz` 0.08 →
0.20, so `k_hz` sets the level, not the ratio.

### These are χ² optima — a calibration, not a measurement

NF54's 0.0208 sits on its χ² minimum; Dd2's own minimum is 0.0156. The "uniform
10 % lag correction" is the factor mapping derived onto fitted. That it is
uniform across both strains is a genuine, non-trivial check on the quasi-steady
approximation — but it is read off the scan, not computed from the Hb and
Fe(II) lags it is attributed to.

**Dd2 ships 0.0160, which is Myburgh's shared value, not its own derived
0.0156.** They are within Dd2's error and differ by Δχ² = 0.06, so nothing
turns on it — but Dd2 is still carrying the mixed-strain constant this page
criticises, and the lag factors are then 1.132 and 1.098 rather than strictly
uniform.

## What it buys

| | Dd2 χ² | Hb / Hm / Hz | NF54 χ² | Hb / Hm / Hz | joint |
|---|---|---|---|---|---|
| Model 21 | 30.8 | 2.17 / 0.61 / 0.64 | 77.0 | 2.45 / **7.55** / 1.00 | 107.8 |
| **Model 22** | 30.8 | 2.17 / 0.61 / 0.64 | **29.8** | 2.45 / **0.75** / 1.05 | **60.6** |

**NF54's free haem goes 7.55 → 0.75.** That series was roughly 77 % of NF54's
total error and had survived every rung since Model 7. Dd2's χ² is unchanged
because its constant is unchanged.

**The strains do not score alike**, despite the similar totals: Dd2 is scored
on 27 points and NF54 on 21, so **per point it is 1.141 against 1.419 — NF54 is
still 24 % worse.** And by AICc Dd2 is strictly *worse* than Model 21,
37.87 → 40.64, because it pays for a parameter it does not use. Joint AICc
still falls hard, 122.28 → 80.94.

## Accounting

`N_FREE_PARAMS = 4`, one more than Model 21. The fraction is *derived* rather
than tuned, but it is derived from the same Hm series that is scored, so it is
not independent and is counted. The rung still wins decisively on NF54:
Δχ² = −47 for one parameter.

## What this does not establish

**A competing account with an actual measurement behind it.** Because only φ is
identifiable, the strain difference may live in *affinity* rather than *volume*
— and the affinity branch has a measurement while the volume branch does not.
Klonis *et al.* 2007 (*Biochem J* 407:343,
[`data/bj20070934.pdf`](../../data/)) report DV pH per strain:

| strain | | DV pH |
|---|---|---|
| HB3 | CQS | 5.35 |
| 3D7 | CQS | 5.48 ± 0.05 |
| 7G8 | CQR | 5.55 |
| **Dd2** | CQR | **5.62 ± 0.12** |

Fe(III)PPIX partitions into neutral lipid as its **neutral** form, so a pH
difference shifts the partitionable fraction, with Dd2 (more alkaline) on the
low-φ side as required — the right sign.

**But this account does not survive two checks**, and both were raised by the
project owner:

1. **The pH difference is not significant.** 3D7 5.48 ± 0.05 against Dd2
   5.62 ± 0.12 is 0.14 ± 0.13, i.e. *t* = 1.08, **p ≈ 0.37**. The grouped
   CQS-vs-CQR comparison is p = 0.078. Neither establishes a strain difference.
2. **The measured pKa is in the wrong place.** Asher, de Villiers & Egan 2007
   (*J Biol Inorg Chem* 12:101, [`data/s00775-006-0170-1.pdf`](../../data/))
   measure **pKa,M = 7.3 ± 0.2** for the Fe(III)PPIX monomer, with dimer values
   6.2 and 8.5. The DV sits ~1.8 units *below* 7.3, where the species is
   already 98 % protonated, so 0.14 pH units moves the neutral fraction by
   **0.6 %** — not the ~30 % required.

   The one caveat: if the partitioning species instead requires both
   **propionates** protonated (typical pKa ≈ 4.5–4.8, not measured in that
   paper, which assumes ionised carboxylates in its modelling), the same
   0.14 units would give 1.6–1.9×. So the effect size hinges on which pKa
   governs partitioning, and that is unresolved — but point 1 blocks the
   account regardless of point 2.

So the affinity branch is **not** better grounded after all. Both readings of
the φ difference are unsupported: the volume branch has no measurement, and the
pH branch has a non-significant one plus an unresolved speciation question.

**And nothing supports the volume reading.** A search of `data/` (19 PDFs) and
the web found nothing either supporting *or* contradicting a Dd2-vs-NF54
difference in DV neutral-lipid content. Pisciotta 2007 is 3D7 only; the 2015
Dd2 lipidomics is whole-parasite with no 3D7 arm; Jackson 2004 has no strain
comparison. So the volume reading is **unsupported rather than refuted**, and
the pH reading is the better-grounded of the two.

**Do not say NF54's vacuole holds ~30 % more lipid.** Multiplying the shipped
`f` by the measured lumen would imply Dd2 shedding **96 %** of its nanosphere
lipid between 32 and 44 h while crystallisation continues — contradicting
Pisciotta's picture and `AGENTS.md`'s reading of the late collapse as aqueous
displacement. The model computes no lipid volume and needs none.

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

---

## The lipid compartment has the wrong sign (added after Asad *et al.* 2021)

Asad *et al.* 2021 (*BMC Biol* 19:159) is the only experiment that removes
DV-associated neutral lipid and then measures haemozoin: PfLPL1 knock-down gave
**~40 % less haemozoin**, fully restored by exogenous C16:0 + C18:1.

This rung predicts the **opposite sign**. From Model 12a onward Hz forms from the
*aqueous* pool and the lipid pool has no removal term, so lipid *competes* with
crystallisation. Scaling `VOL_FRACT_LIP` down raises Hz at 30 h by +1.1 / +2.3 /
+3.4 / +4.1 % (Dd2) and +1.7 / +3.4 / +5.1 / +6.2 % (NF54) at ×0.75 / ×0.50 /
×0.25 / ×0.10.

No value of `vol_fract_lip` or `K_partition` reconciles a predicted *increase*
with a measured 40 % *decrease*. The compartment reproduces the measured
free-haem levels but is **the wrong kind of lipid** — a passive sink where the
β-haematin literature and this knockdown both say catalyst/nucleator. Recorded
in full as **F2** in `docs/rejected_hypotheses.md`; φ should not be presented as
a mechanistically supported lipid volume fraction until the sign is fixed.
