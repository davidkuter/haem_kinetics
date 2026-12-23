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

**Inverting the ODE exactly.** `k = (v_up - dH/dt)/H`, with no quasi-steady-state
assumption (the error corrected earlier on this page). On the **raw** measured
points with central differences - no smoothing:

| | 20 h | 24/23 h | 28/26 h | 32 h | 36/35 h | 40/41 h | 44 h |
|---|---|---|---|---|---|---|---|
| Dd2 `k` (/min) | 0.0193 | 0.0185 | 0.0163 | 0.0236 | 0.0322 | 0.0402 | 0.0466 |
| NF54 `k` (/min) | 0.0904 | 0.0919 | **0.1727** | 0.0986 | 0.0789 | 0.0779 | 0.0799 |

**Dd2's required clock rises 2.4×; NF54's is flat** (0.079–0.099 excluding the
28 h spike, a span of 1.25×). Dd2's 2.4× is close to the 2.65× that Model 19's
geometric ⅔ clock delivers, which is why Dd2 fits at χ²_red 0.71. NF54's clock
rises 2.79× under the same law and should not rise at all — that is the whole of
NF54's Hb shape error. (Clock rises quoted under the SEM-weighted `B` adopted
2026-12-23: 2.41× and 2.65× before it. The argument is unchanged.)

Equivalently: `dH/dt` is only 0.3–1.5 % of `v_up`, so `k_required ≈ v_up/H`.
Dd2's Hb **plateaus** while delivery rises 3.74×, so its `k` must track
delivery. NF54's Hb rises 4.91× while delivery rises 4.33×, so its `k` must
stay flat.

> **Correction.** An earlier version of this section fitted a quadratic to the
> Hb points before differentiating, and reported NF54's required clock as
> peaking at 24 h and then falling 1.45×, with a preferred exponent of
> `p ≤ −0.6`. That was an artefact: the quadratic smooths out the measured 28 h
> dip and manufactures a 24 h maximum. On raw points the clock is flat with a
> single spike **at 28 h**, and the preferred exponent is near **0**, not −0.6.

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

### The 28 h dip is real, and the measured plasmepsins explain it

NF54's 28 h Hb is **0.277 ± 0.019** — a 7 % error bar where its neighbours carry
24–41 %. It is not an artefact of replicate count: all six replicates fall
between 0.236 and 0.351 (SD 0.046), making it the **tightest point in the
series**, while 20 h spans 0.121 to 0.882 and includes an impossible −0.276
(SD 0.415). The dip is the best-measured feature NF54 has.

**Treating the trend as purely accelerating costs that point and little else.**
An exponential fit matches six of seven points within ±0.62σ but pulls
**+10.67σ** at 28 h (total χ² 114.9 against the quadratic's 75.3). So "assume
acceleration" is in practice "discard the tightest measurement".

**It is worth knowing what that assumption buys**, because it is a lot. Dropping
the 28 h point (all three series) takes NF54 from χ² 38.7 to **13.6** at p = 0,
and **removes the exponent conflict**: the surface is flat from p = −0.6 to
+0.33 (13.6 → 14.6) and costs only 21.9 at Dd2's geometric ⅔. Most of the
apparent shape disagreement between the strains rests on this one observation.

**But the dip has a measured mechanical explanation.** Garnie's NF54 plasmepsin
blots dip at 24 h, and less protease means slower lysis means more standing Hb.
Locally the two are anti-correlated exactly as that predicts: across
20 → 24 → 28 h, `s_PM` goes 0.405 → 0.312 (−23 %) → 0.505 (+62 %) while Hb goes
0.323 → 0.412 (+28 %) → 0.277 (−33 %). The required `k` jump from 24 to 28 h is
1.88×, against 1.62× from `s_PM` alone.

Running NF54 with the measured schedule as the clock
(`k = k_Klemba · REL · s_PM(t)`) **reproduces the dip almost exactly**:

| age | obs | ±sem | model | pull |
|---|---|---|---|---|
| 20 | 0.323 | 0.170 | 0.209 | −0.67 |
| 24 | 0.412 | 0.098 | 0.343 | −0.71 |
| **28** | **0.277** | **0.019** | **0.276** | **−0.03** |
| 32 | 0.609 | 0.147 | 0.239 | −2.52 |
| 40 | 1.271 | 0.217 | 0.290 | −4.52 |
| 44 | 1.587 | 0.507 | 0.367 | −2.41 |

From +10.67σ to **−0.03σ** at 28 h. It fails late (total χ² 61.0) because
`s_PM` rises 2.48× across the window while the required clock is flat — the
same trend error as the ⅔ clock, with the wobble now correct. So the measured
schedule has the right *local structure* and the wrong *global trend*, and
nothing tested so far has both.

### The strains are NOT time-shifted, and NF54's Hb share is flat

Two results that reframe the NF54 problem. Both use **medians** over pooled
replicates, which is the robust estimator here.

**1. No developmental lag.** Testing `NF54(t) = scale × Dd2(t − δ)`:

| series | best δ | scale | relative residual |
|---|---|---|---|
| **Hm** | −0.5 h | 1.41 | **0.007** |
| **Hz** | 0.0 h | 1.06 | **0.017** |
| Hb | −1.0 h | 0.38 | 0.170 |

Free haem and haemozoin are the **same curve in both strains at zero shift**,
differing only by a constant amplitude — residuals of 0.007 and 0.017 are
near-exact superposition. So iron processing is synchronised between the
strains even though their vacuole volumes peak eight hours apart (32 h vs
40 h). That is independent support for R9: `V_DV` cannot be driving the
fractionation when the fractionation shows no timing difference and the volumes
do. **Hb is the sole exception** (residual 0.170, 20× worse), so the strain
difference is pure amplitude in Hm and Hz and genuine *shape* only in Hb.

**2. The 44 h Hb mean is outlier-driven, but the failure is not.** NF54's
replicates at 44 h are 0.856, 0.857, **4.048**, 1.390, 1.509, 0.861 — the mean
of 1.587 is pulled by one value 4.7× the median, and on medians the series
*peaks at 40 h* (1.285) and falls to 1.125. But scoring against medians with
MAD-based errors makes the fit **worse**, not better (χ²_red 7.71 against 5.76),
because the robust spread is tighter. The model sits ~3× low at 40–44 h either
way. The late-stage failure is real and not an artefact of that replicate.

**3. In share terms the failure is sharp.** `garnie_fractionation.md` records
that the percentages are sound while the absolute fg/cell over-reads late, so
shares are the more reliable comparison:

| | 20 h | 28 h | 36 h | 44 h |
|---|---|---|---|---|
| NF54 Hb share, observed | 1.05 % | 0.67 % | 1.14 % | **1.33 %** |
| NF54 Hb share, model | 0.99 % | 0.69 % | 0.49 % | **0.35 %** |
| Dd2 Hb share, observed | 4.72 % | 3.91 % (29 h) | 2.92 % | 1.87 % |
| Dd2 Hb share, model | 5.24 % | 3.76 % (29 h) | 2.99 % | 2.14 % |

**NF54 holds a constant ~1.1 % of its DV iron as haemoglobin at every age,
while the model decays that share threefold. Dd2's share genuinely declines
2.5×, and the model tracks it.** That is the NF54 late-stage defect stated in
the units the assay supports: not "Hb is too low" but "the standing share
should be constant and the model lets it decay".

### Share-based scoring refutes the absolute-over-read hypothesis

`garnie_fractionation.md` records that Garnie's percentages are sound while the
late absolute fg/cell over-reads, and NF54's measured total reaches 95.8 % of
the physical ceiling. That suggested NF54's residuals might be a scale
artefact, which would vanish under scoring on shares — any overall scale factor
divides out. Implemented in
[`share_metrics.py`](../haem_kinetics/components/share_metrics.py), forming
shares **per replicate** before averaging so the correlated errors across the
three fractions propagate exactly (alignment is asserted).

**The hypothesis is false.** NF54 scores *worse* on shares, not better:

| | Dd2 | NF54 |
|---|---|---|
| absolute fg/cell | 18.4 | 108.6 |
| shares of DV total | 25.7 (Hb 1.72 / Hm 0.49 / Hz 0.64) | **322.4** (Hb 8.39 / Hm 17.30 / **Hz 20.37**) |

The crystal share error becomes large (z up to 6.25), which an absolute
over-read cannot produce. Dd2 fits on both bases, so it is not being carried by
the normalisation either. **The defect is partition, not scale**: the model
routes too much of NF54's iron into haemozoin (92.6–93.6 % against a measured
90.2–91.9 %) and too little into haemoglobin and free haem.

**The crystallisation discrepancy is robust across both bases.** The same
`k_hz × 0.80` found on fg/cell also fixes the shares:

| `k_hz` × | Dd2 total | NF54 total | NF54 Hm | NF54 Hz |
|---|---|---|---|---|
| 1.00 | **25.7** | 322.4 | 17.30 | 20.37 |
| 0.90 | 29.3 | 171.0 | 6.54 | 9.50 |
| **0.80** | 51.1 | **84.7** | **1.56** | **2.16** |
| 0.70 | 105.6 | 132.9 | 8.22 | 2.38 |

Dd2 optimises at 1.00 on both bases and NF54 at 0.80 on both. Two independent
scoring bases agreeing promotes this from a fitting artefact to a real ~20 %
strain difference in effective crystallisation rate — still **without a
mechanism**, with lipid-mediated β-haematin the candidate and no
strain-resolved lipid measurement to calibrate it.

**What remains after that fix is NF54's haemoglobin share**, 8.39 of the
residual 84.7 per age, i.e. 69 % of what is left. It is unmoved by `k_hz` at
any value, because crystallisation is downstream of the standing pool.

### Depletion-limited delivery: right law, blocked by the absolute scale

The exponential delivery law was replaced with one first-order in the
haemoglobin left in the host, which has a closed form:

    dH/dt = −A·B·e^{Bt}·(H/H₀)   ⇒   H(t) = H₀·exp[−(A/H₀)(e^{Bt} − e^{Bt₀})]

so cumulative delivery saturates instead of running away. Refitting `A`, `B` to
each strain's own measured inventory under this law **improves the inventory
fit** — Dd2 R² 0.9487 (against 0.930) and NF54 R² 0.9895 (against 0.979) — and
the delivery now peaks and declines as the measurement does: NF54 peaks at
0.090 fg/min near 36 h against a measured 0.093 near 32 h, where the old law ran
to 0.128. `B` also comes out nearly equal in the two strains (2.257e-3 vs
2.164e-3, 4 % apart) where the old fit had them differing by 11 %.

**Yet the fractionation fit gets worse**: Dd2 51.2 and NF54 211.6 (best over
the capacity scan, clock on the old growth exponent), against 18.4 and 108.6.
Free haem is what breaks — χ²_red 20.8 on NF54 — because observed Hm climbs
steeply to 44 h while first-order depletion makes delivery crash there.

**The crash is forced by the budgets.** (Written when NF54's budget was
124.7 fg. It is now mean + 3.5 SD = 129.29 fg, which removes the crash; the
analysis below is why that change was needed.) NF54 consumes 119.5 of 124.7 fg, 96 %
of its host, so a first-order law must starve at the end. That is the Egan 2002
tension already on record — trophozoites hold 61 ± 2 % of parasitised-cell iron
— and `garnie_fractionation.md`'s own caution that the late absolute fg/cell
over-reads. If the late values over-read, the host is not 96 % consumed, the
depletion law does not crash, and the model's lower late Hb and Hm stop being
errors.

So the delivery law is mechanistically right and **cannot be tested cleanly
until the absolute late-time scale is settled**. The two problems are
entangled, and the absolute scale is the one to settle first.

### The DV envelope must exceed the pHrodo lumen

A physical check, given that **all measured iron is DV iron** (AGENTS.md).
Red-cell cytosol holds 1.178 fg Fe per fL at MCHC 34 g/dL, so X fg of
haemoglobin occupies at least X/1.178 fL — vesicle cargo cannot be denser than
the cytosol it was ingested from.

| Dd2 age | Hb (fg) | min volume | pHrodo lumen + crystal | ratio |
|---|---|---|---|---|
| 20 | 1.215 | 1.03 fL | 0.85 fL | **1.21×** |
| 38 | 1.949 | 1.66 fL | 1.12 fL | **1.48×** |
| 41 | 1.946 | 1.65 fL | 1.02 fL | **1.62×** |
| 44 | 1.976 | 1.68 fL | 0.90 fL | **1.87×** |

NF54 never exceeds 0.78×. So Dd2's haemoglobin does not fit inside
`V_aq + V_Hz` at four of nine ages, late window included.

**The resolution is not that the haemoglobin is elsewhere.** It is DV iron.
What the arithmetic shows is that `V_aq + V_Hz` is **not the DV envelope**:
pHrodo reports only the *aqueous* lumen, and vesicles inside the vacuole are
counted in neither term. Taking Dd2 at 44 h, an envelope of ~2.6 fL —
roughly 65 % vesicles, 29 % crystal, 6 % aqueous — satisfies the constraint.

**Consequence.** The apparent late "DV collapse" (Dd2's aqueous lumen falling
3.56 → 0.153 fL, 23×) is the aqueous *fraction* being displaced by crystal and
vesicles, not the organelle shrinking. Anywhere the ladder uses the pHrodo
schedule as if it were the vacuole's size — rather than as the aqueous
compartment that dilutes solutes — it is understating the late DV by a factor
of ~3 in Dd2. This is testable against the EM literature: late-trophozoite DV
sections should appear packed with vesicles rather than nearly empty.

### Two defects upstream of lysis

Found while pushing the clock. Both are upstream of `k_release`, and because
`k_required ≈ v_up/H`, **every lysis conclusion on this page inherits them.**

**1. The haemoglobin seed was undocumented and strain-blind — now removed.**
The ladder seeded `init = [0.018, 0, 0, 0.36]`; the Hz term is traceable
(0.36 M ≈ the 20 fg `n_Hz_start`), but the 0.018 M ≈ **1.005 fg** of vesicle
haemoglobin had no stated source anywhere in the docs or code — it was carried
from Model 1. It was also identical for both strains, which suits Dd2 (measured
1.215 fg at 20 h) and not NF54 (0.323 fg), so NF54 had to shed 68 % of its seed
during the 16 → 20 h lead-in.

It was **numerically inert**, because that lead-in washes out the initial
condition before the first scored point: every model improves slightly and none
materially.

| | Dd2, seeded | Dd2, zero | NF54, seeded | NF54, zero |
|---|---|---|---|---|
| Model 16 | 38.9 | 38.7 | 20339.7 | 20338.3 |
| Model 17b | 26.2 | 25.5 | 7203 | 7202.4 |
| Model 19 | 18.8 | **18.4** | 109.0 | **108.6** |

**The protocol is now `init = [0, 0, 0, 0.36]`** across `examples/run.py`,
`examples/scorecard.py` and the model pages: haemoglobin is built entirely by
delivery. This deletes an unsourced parameter at no cost. It is *not* a fix for
NF54 — its fitted lysis capacity is unchanged at 6.77 — and the figures show
why: the pool refills from zero within ~3 h and rejoins its previous
trajectory well before 20 h.

**2. Delivery ignores host depletion, and NF54's measured delivery declines.**
Model 16 onward uses `v_up = A·B·exp(B·t)`, a pure exponential that accelerates
indefinitely and is only "truncated when the finite host is spent". Taking
`d/dt` of each strain's own measured inventory (Hb + Hm + Hz, central
differences) gives the delivery that actually occurred:

| age | NF54 measured (fg/min) | fitted law | obs/model |
|---|---|---|---|
| 20 | 0.0239 | 0.0296 | 0.81 |
| 28 | 0.0504 | 0.0482 | 1.05 |
| **32** | **0.0927** | 0.0616 | 1.51 |
| 36 | 0.0852 | 0.0786 | 1.08 |
| 40 | 0.0699 | 0.1003 | 0.70 |
| 44 | 0.0744 | 0.1281 | **0.58** |

**NF54's delivery peaks near 32 h and then declines**, while the fitted law is
still accelerating and overshoots by 1.7× at 44 h. Dd2's ratios stay near 1
(0.90–1.31 over 29–44 h), so the law is adequate there and wrong for NF54.

A decline is what a depletion-limited process does: cytostomal uptake samples
host cytosol, so its rate should scale with the haemoglobin remaining, which is
Model 2a's original first-order form. The exponential was fitted to *cumulative*
inventory and is not a mechanism; in the model the host does deplete (NF54
reaches 0.4 % left at 44 h) but delivery does not respond to it until it hits
the truncation, giving a cliff where the data show a smooth roll-off.

This is the simplest generalizable candidate found so far, and it should be
settled **before** more work on the clock, since the required `k` is computed
from `v_up`. Note it makes NF54's clock harder, not easier: recomputed on
measured delivery, NF54's required `k` falls from 0.182 (28 h) to 0.047 (44 h),
a 3.9× decline, against the ⅔ clock's 2.65× rise.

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
