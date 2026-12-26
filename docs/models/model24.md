# Model 24 — Dd2's clock reads measured protease, not a transport proxy

![Model 24](../../examples/model24.png)

**Code:** [`haem_kinetics/models/model24.py`](../../haem_kinetics/models/model24.py)
**Up:** [Active models](../models.md) · **Prev:** [Model 23](model23.md)

## The change

```
Model 23   Dd2   k = K · exp(⅔·B·(t − t_ref))     transport proxy
Model 24   Dd2   k = K · s_PM(t) / s_PM(20 h)     measured protease
```

NF54 is untouched — it keeps the lumen-encounter clock from Models 21–23.

## Why Model 23's Dd2 clock had to go

It used **the same exponent `B` as the delivery law**, so it was never an
independent process. With `delivery = A·B·exp(B·t)`:

```
Hb_qss = delivery / k = (AB/K)·exp((1−a)·B·t)
```

The clock only rescaled the transport exponential from `B` to `(1−a)B`. The
entire content was the power law `Hb ∝ delivery^(1−a)`. Solving that against
the measurement:

| | implied a |
|---|---|
| **Dd2** | **0.668** |
| NF54 | −0.034 |

**Dd2's is 2/3 to three decimals.** Model 19's *"geometric ⅔, not a fitted
parameter"* is precisely the value that makes `Hb ∝ delivery^(1/3)`. It was
read off the data and given a surface-area story afterwards.

The same objection disposes of the obvious alternatives. **Haemozoin is the
inventory** — `n_Hz` rises 4.24× against the total's 4.10× in Dd2 and 3.90
against 3.88 in NF54 — so `n_Hz^(2/3) ≈ exp(⅔Bt)` and the crystal term is the
transport proxy wearing a different hat.

That leaves a clean criterion: **the rising term must be measured *and*
independent of the iron inventory.** Exactly two series qualify — `V_DV(t)`, a
volume, and `s_PM(t)`, a protein.

## What s_PM is — and what it is not

> **s_PM is not a measurement of the enzyme that does this job.** Read this
> before quoting the rung.

Klonis *et al.* 2007 (*Biochem J* 407:343) separate the two steps explicitly,
and they are **the two steps this model already has**:

> *"The surrounding membrane is then assumed to be degraded by
> **phospholipases** so that the Hb can be digested by the DV **proteases**."*

| step | model term | enzyme class |
|---|---|---|
| rupture the vesicle membrane | `k_release` — **this clock** | **phospholipase** |
| digest the released Hb | `_hb_removal` — already in the model | protease (plasmepsin) |

Plasmepsins are aspartic **proteases** (Banerjee 2002, *"Four plasmepsins are
active in the P. falciparum food vacuole"*). They act on the **cargo**, not the
membrane — and the model already uses them for exactly that, in a separate
term. Milani 2015's *"digested … by resident lipases and proteases"* lumps both
steps together; Klonis is the more specific source and assigns the membrane to
the lipase.

### The candidate phospholipase was checked, and it does not exist in the DV

Klonis names a candidate for the membrane step — **PfLPL1 (Pf14_0017 =
PF3D7_1476700)**, a lysophospholipase — in *"one or two bright punctate
structures"* near the DV, from then-unpublished work. That work was published
as **Asad *et al.* 2021** (*BMC Biol* 19:159,
`data/12915_2021_Article_1042.pdf`), and it **rules the candidate out for this
step**:

| checked | found |
|---|---|
| in the DV lumen? | **No.** A *"large vesicular lipid rich body next to the food-vacuole"*; no GFP signal inside the vacuole, and no claim of DV-membrane localisation |
| claimed to lyse the Hb transport vesicle membrane? | **No.** The paper cites that idea and does **not** attribute it to PfLPL1. Its proposed role is phospholipid catabolism → fatty acids → TAG → haemozoin |
| kinetics? | **Yes, but on the wrong substrate.** Km = 61.2 ± 5.9 µM, Vmax = 2116.67 µM mg⁻¹ min⁻¹ — recombinant enzyme on soluble lysoPC, not on a vesicle |
| time course? | **No.** Imaging at ring (16–18 hpi), trophozoite (30 hpi), schizont (42 hpi) only. The authors concede *"a mismatch in the timing of PfLPL1 localization in the neutral lipid body with that of hemozoin formation"* |
| essential? | **Disputed.** Asad: essential. Davison *et al.* 2022 (*iScience* 25:104996) lists Psta1/PF3D7_1476700 as **dispensable in asexual stages** |

Nor is any lipase or phospholipase reported in the food-vacuole proteome
(Lamarque *et al.* 2008, 116 proteins). **No DV phospholipase has been
identified, quantified or time-coursed by anyone**, and the single named
candidate is extravacuolar and possibly dispensable.

So the honest statement of what this rung assumes:

```
k_release(t) ∝ [phospholipase](t)     NOT MEASURED, AND NOT EVEN LOCALISED TO THE DV
             ∝ s_PM(t)                ASSUMING DV hydrolases are co-regulated
```

**Both steps are unsupported.** The first posits an enzyme nobody has placed in
the vacuole; the second assumes plasmepsin expression shares its timing.
`s_PM` is therefore **not an approximation of a DV phospholipase** — it is an
empirical DV-maturation curve obtained by blotting plasmepsins, exactly as
`helpers.garnie_pm_amount_scale` already states under "OPEN QUESTION". What `s_PM` does supply, and why it is
still preferred to Model 23's exponential, is that it is **measured** and
**independent of the iron inventory** — the two structural criteria the old
clock failed. The enzyme identity is not one of its virtues.

**The exponent is 1 — first order in enzyme — and it is not fitted to a
convenient fraction.** Scanning it gives a sharp interior optimum exactly
there:

| p | 0.0 | 0.5 | **1.0** | 1.5 | 2.0 |
|---|---|---|---|---|---|
| Dd2 χ² | 61.8 | 24.9 | **16.7** | 28.1 | 44.4 |

The exponent the data picks is the one first-order kinetics predicts — which
Model 23's ⅔ never was.

## What it buys

| | Dd2 χ² | Hb/Hm/Hz | NF54 χ² | Hb/Hm/Hz | joint |
|---|---|---|---|---|---|
| Model 22 | 30.8 | 2.17 / 0.61 / 0.64 | 29.8 | 2.45 / 0.75 / 1.05 | 60.6 |
| Model 23 | 18.2 | 0.71 / 0.60 / 0.72 | 29.8 | 2.45 / 0.75 / 1.05 | 48.0 |
| **Model 24** | **16.6** | **0.41** / 0.72 / 0.72 | 29.8 | 2.45 / 0.75 / 1.05 | **46.4** |

Dd2's haemoglobin reaches **χ²_red 0.41**, the best of any rung, on a clock
with **no fitted exponent** and **no dependence on the transport fit**. Its
residuals carry no trend (all |z| < 1.1, correlation with age 0.17), and the
implied half-life runs 36.5 min at 20 h to 14.7 min at 44 h.

Joint AICc 74.90 → **73.25**.

## Four objections, none of them resolved

0. **The enzyme class is wrong, and the right one has never been found.** No DV
   phospholipase has been identified, quantified or time-coursed by anyone, and
   the only named candidate is extravacuolar (table above).
   The membrane is ruptured by a phospholipase;
   `s_PM` measures aspartic proteases, which act on the cargo in a step the
   model already has. See above — **this is the most serious of the four**.
1. **The blot is NF54 material.** Garnie's lanes are NF 1–4, so applying the
   schedule to Dd2 assumes plasmepsin timing transfers between strains. There
   is no Dd2 protease blot.
2. **It contradicts NF54.** If lysis tracked protease abundance it should do so
   in *both* strains, and it does not: adding the term to NF54 takes its χ²
   from 29.8 to **65.8** (Hb 2.45 → 7.56), because NF54's required clock is
   **flat** while `s_PM` rises 2.48×. The mechanism is cited, fits Dd2 well,
   and is contradicted by the other strain.
3. **The fit cannot discriminate.** Dd2's requirement is only *"something
   rising ≈2.66×"*, and `exp(⅔Bt)` gives 2.65, `s_PM` 2.48, `n_Hz^(2/3)` 2.62.
   All three satisfy it. `s_PM` is chosen on **defensibility** — measured,
   independent of transport, cited mechanism, integer exponent — not because
   the data distinguishes it.

## Accounting

`N_FREE_PARAMS = 5`, unchanged from Model 23: A, B, the lysis constant, the
lipid fraction, and the per-strain clock form. The exponent on `s_PM` is 1 by
first-order kinetics and is not counted; Model 23's ⅔ was effectively fitted,
so **Model 24 is better justified at the same parameter count**.

The lysis constant was refitted for this clock (K = 0.0190 /min against Model
23's 0.0347) because the protease schedule has a different normalisation —
carrying the old value across scores 63.7 instead of 16.6.
