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

## Where it now stands: joint χ² 128

**The premise that drove Models 20 and 21 was wrong.** "Model 19 fits Dd2 at
χ² 18.8 and fails NF54 at 3005" was an artefact of a too-narrow scan: NF54's
lysis anchor had only ever been tried down to 22 h. Scanned properly it
optimises near **−9 h**, giving NF54 χ² **109.0** and a **joint χ² of 127.8** —
better than every shared-law variant built to replace it, including the
withdrawn Model 20 (219).

| | Dd2 χ² | Hb/Hm/Hz | NF54 χ² | Hb/Hm/Hz | joint |
|---|---|---|---|---|---|
| Model 19, anchor never scanned below 22 h | 18.8 | 0.74/0.46/0.88 | 3005 | 419/9.1/1.0 | 3024 |
| Model 20 (withdrawn, R9) | 107.9 | 10.5/0.47/1.00 | 110.8 | 4.54/10.2/1.14 | 219 |
| **Model 19, capacity fitted** | **18.8** | **0.74/0.46/0.88** | **109.0** | **5.76/8.69/1.11** | **128** |

Iron is conserved in both runs (drift ~1e-4 fg) with no negative species.

### Where the remaining error actually sits

Diagnostics only — no model change was made from these.

| | Hb | Hm (free haem) | Hz |
|---|---|---|---|
| Dd2, χ²_red | 0.74 | 0.46 | 0.88 |
| Dd2, share of its χ² | 36 % | 22 % | 42 % |
| NF54, χ²_red | 5.76 | **8.69** | 1.11 |
| NF54, share of its χ² | 37 % | **56 %** | 7 % |

Dd2 is fitted across all three series. **NF54's largest single block is free
haem, not haemoglobin**, and the two are driven by different things:

- **Free haem is completely decoupled from lysis.** Scaling `k_hz` from 1.0×
  down to 0.02× leaves NF54's Hb χ²_red at *exactly* 5.76 throughout, while Hm
  moves over four orders of magnitude. The residuals are one-signed —
  under-predicted at all seven ages, −1.97σ to −4.55σ — and a **20 % slower
  crystallisation fixes them**: at `k_hz × 0.80`, Hm falls 8.69 → **0.77** and
  NF54's total χ² falls 109.0 → **52.8**, with Hz slightly improved (1.02).
  Dd2 wants 1.0× and is made worse by any reduction, so this is a ~20 % strain
  difference in effective crystallisation rate. **No mechanism is offered and
  none is shipped** — the obvious candidate is lipid-mediated β-haematin
  formation (Egan), where the rate follows neutral-lipid interfacial area, but
  there is no strain-resolved lipid measurement to calibrate against.

- **NF54's haemoglobin resists lysis in both scale and shape.** It is a shape
  mismatch, not a level one: observed Hb rises 4.9× across 20–44 h (0.32 →
  1.59 fg) while the model rises 1.6× (0.26 → 0.43). Refitting the capacity
  cannot change a shape, and refitting the *exponent* barely helps — scanning
  `LYSIS_AREA_EXPONENT` with the capacity re-optimised at each value gives
  χ² 109.0 (p = ⅔), 108.2 (0.5), 112.2 (⅓), 101.1 (0). The quasi-steady-state
  estimate `Hb ~ exp((1−p)Bt)` predicts p = 0 should give a 4.33× rise and so
  nearly fix it; it does not, because Hb is a transient rather than at
  quasi-steady state — the same error corrected earlier on this page.

So lysis is the only lever that moves standing Hb, but it has now been scanned
in both its scale and its exponent without fixing NF54's Hb, and it cannot
touch the larger free-haem block at all.

### What shape of lysis each strain demands

Diagnostics only — nothing below is shipped. The lysis clock was pushed hard,
because the strain difference lives in it and the Hb shapes look qualitatively
different: Dd2 rises then **plateaus** (1.00 → 1.73 by 26 h, then 1.64, 1.44,
1.60, 1.60, 1.63 relative to its 20 h value), while NF54 is flat to 28 h and
then **accelerates** (1.00, 1.27, 0.86 → 1.88, 3.03, 3.93, 4.91).

**Inverting the ODE exactly.** `k = (v_up − dH/dt)/H`, with no quasi-steady-state
assumption (the error corrected earlier on this page). `dH/dt` turns out to be
only 0.3–1.5 % of `v_up` in both strains, so in practice `k_required ≈ v_up/H`:

| | 20 h | 23/24 h | 32 h | 44 h | pattern |
|---|---|---|---|---|---|
| Dd2 `k` (/min) | 0.0179 | 0.0189 | 0.0255 | 0.0481 | **rises 2.69× monotonically** |
| NF54 `k` (/min) | 0.0946 | 0.1116 | 0.0977 | 0.0767 | **peaks ~24 h, falls 1.45×** |

So **Dd2's lysis must track delivery while NF54's must stay flat** — Dd2's Hb is
flat while delivery rises 3.7×, NF54's Hb rises 4.9× while delivery rises 4.3×.
(Dd2's inversion uses a quadratic fit with R² 0.527 — its Hb is flat and noisy —
against NF54's 0.970, so the Dd2 shape is the less certain of the two.)

**Each strain wants an opposite-signed exponent.** Scanning
`LYSIS_AREA_EXPONENT` with the capacity re-optimised at every value:

| `p` | NF54 χ² | NF54 Hb | Dd2 χ² | Dd2 Hb |
|---|---|---|---|---|
| −0.60 | **28.3** | 2.07 | 98.0 | 9.32 |
| −0.20 | 34.4 | 3.03 | 69.0 | 6.18 |
| 0.00 | 38.7 | 3.67 | 54.4 | 4.59 |
| 0.50 | 51.8 | 5.60 | 23.7 | 1.26 |
| **+⅔ (geometric)** | 52.9 | 5.76 | **18.8** | **0.74** |
| 1.00 | 65.4 | 7.58 | 28.9 | 1.86 |

Dd2's optimum is **exactly the geometric ⅔**, and sharply — worse on both sides.
NF54 wants `p ≤ −0.6`, i.e. a lytic capacity that *declines* as the parasite
matures, and is still improving at the scan edge.

**But a shared ⅔ is still the best compromise, and shape is the smaller
problem.** Summing the two strains at each shared `p` gives joint 93.1 (p = 0),
81.4 (⅓), 75.5 (0.5), **71.7 (⅔)**, 94.3 (1.0). Forcing NF54 onto Dd2's
exponent costs ~25 χ²; the free-haem block costs ~56. No mechanism is known for
a capacity that declines with age, and a per-strain exponent would be a second
fitted strain parameter on top of the capacity.

### Lysis mechanisms tested and rejected on shape

- **Saturable lysis** (`release = V·H/(K+H)`, one shared `K`): best joint
  **301** against first-order's 128, and catastrophic for NF54 at `REL = 1.0`
  (15091). Saturation *amplifies* the pool once delivery exceeds capacity,
  whereas Dd2 needs damping — its Hb rises 1.63× while delivery rises 3.68×,
  which no Michaelis form can produce. This is the shape-side counterpart of
  R10's result.
- **A power law in lumen volume** (`k ∝ V^p`): regressing `ln k_required` on
  `ln V_DV` gives p = −0.232 (r = −0.730) for Dd2 and −0.059 (r = −0.430) for
  NF54, pooled −0.210 (r = −0.314). Both negative, as R9's sign failure implies,
  but the exponents disagree by 4× and the pooled correlation is weak. Volume
  does not set the shape any more than it set the level.

### How the strain difference is carried

An anchor age of −9 h is not a time any parasite experiences, so the same
single degree of freedom is now written explicitly as a **relative
inner-vesicle lytic capacity**, `LYSIS_CAPACITY_REL`, on the shared 38 h
anchor:

    k_release(t) = k_Klemba · REL · exp(⅔ · B · (t − t_ref))

with REL = 1.0 for Dd2 and **6.7727** for NF54 — algebraically identical to the
−9 h anchor (`test_capacity_form_is_identical_to_an_anchor_shift`). Parameter
count for the pair is unchanged, and Dd2's output is bit-identical.

**This is a labelled provisional unknown, not an explanation.** REL is kcat ×
amount of whatever lyses the inner vesicle membrane, and nothing measures it:
Klemba 2004 gives only an upper bound on the half-life (< 20 min), and
Garnie's plasmepsin blots are **all NF54** (NF 1–4 in
`PM_I_PM_IV_enzyme_analysis.xlsx`) so there is no Dd2 protease measurement to
calibrate against. AGENTS.md rule 4 permits provisional unknowns; it does not
permit calling one a mechanism. The honest statement is that **one model with
one set of rate laws fits both strains, with the strain difference
parameterised rather than derived.**

The implied half-lives are 16–39 min (Dd2) and 2.3–6.1 min (NF54). Note Dd2's
exceeds Klemba's 20 min bound before 38 h — a pre-existing property of Model
19's anchor, not introduced here, and worth revisiting.

## A shared volume clock was tried, and rejected (R9)

`k_release ∝ 1/V_DV(t)` — diluting the lytic activity by the same lumen volume
that already divides every protease amount — reached joint χ² 218 against
Model 19's 3024, and was shipped briefly as Model 20. **It is withdrawn.**

The fit depended on replacing `V_DV(t)` with its running maximum, which
dilutes a lumenal enzyme by a volume it does not occupy. Applied to the actual
aqueous lumen the law predicts the **wrong strain order** for standing
haemoglobin — 0.63 against the observed 2.26 — because Dd2's lumen collapses
23× late and concentrates the hydrolase, accelerating lysis just where the
data say haemoglobin is still standing. Full account, with the numbers, in
[rejected_hypotheses.md](rejected_hypotheses.md) (R9).

## What R9 pinned down

The exercise was not wasted: it converted a vague target into a sharp one.

**1. The sign problem is structural.** With *any* strain-blind clock this
architecture predicts NF54 standing higher in Hb, because NF54's iron budget
is larger (124.7 vs 106.0 fg). Sharing Model 19's anchor across strains gives
a ratio of 0.76 at a 38 h anchor, 0.78 at 32 h, 0.75 at 44 h — essentially
anchor-independent. This cannot be tuned away.

**2. The standing pool is vesicular.** Dd2's measured Hb is nearly flat
(1.215 → 1.976 fg, 1.63×) while its aqueous lumen swings 23×. A lumenal pool
would track the volume; a vesicular transit pool, set by `v_up / k_release`,
does not. The strain difference therefore sits in `k_release`, which must be
**3.45× slower in Dd2**.

**3. DV acidity is ruled out, by Garnie's own data.** Less acidic vacuole →
slower acid-hydrolase lysis would have the right sign. It does not happen: the
pHrodo workbooks give lumen intensity/volume of 66 106 (Dd2, 24 h) and
63 738–67 114 (NF54, 20–44 h) — strain- and age-invariant to within 5 %.

**4. Still ruled out from before.** Delivery (a shared `A`, `B` moves `v_up`
under 1.2× against a 2–10× deficit), crystal volume (1 χ² unit), adding the
growth term back (joint 2641), and PfCRT peptide transport — absorbed by the
anchor as a constant ratio (R7) and by the peptide pool as a feedback (R8).

## The surviving requirement

A **measured, strain-resolved quantity that slows inner-vesicle lysis ~3.45×
in Dd2** — not delivery, not lumen volume, not pH, not PfCRT peptide
transport. Until one is found, the honest position is that no mechanistically
admissible shared law has been demonstrated, and Model 19 with a per-strain
anchor remains the best-fitting description of Dd2 alone.
