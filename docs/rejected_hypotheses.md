# Rejected hypotheses — what the Garnie Dd2 data ruled out

Hypotheses that were built, scored and **rejected**. They are recorded here
rather than as rungs because none survived: the ladder in `docs/models/` is the
record of what worked, this file the record of what did not, so neither is
retried by accident. Referenced as R1–R7.

**Numbering convention.** A withdrawn rung does *not* consume its model
number. R6 and R7 were briefly built as "Model 20" and "Model 21"; both were
removed, so **20 is the next free number** and the ladder stays contiguous.
Rejected work is cited as R*n*, never by the model number it briefly held,
precisely so a number can be reused without ambiguity. Enforced by
`test_docs_consistency.test_model_numbers_are_contiguous`.

**R5 is the important one**: it was briefly committed as "Model 18" and then
withdrawn when the Dd2 table it was fitted to turned out to be wrong.

Delivery is Garnie-calibrated `A·B·exp(B·t)` throughout (A, B fitted to the
Dd2 cumulative DV Fe series — the uptake parameters the project explicitly
sanctions fitting).

## What the Garnie Dd2 data constrains, independent of any model

All numbers below are recomputed on the Dd2 table **re-extracted from the
published workbook** (`components/garnie_source.py`, 2026-12-22). The earlier
hand-entered table was wrong at 13 of 27 entries and several conclusions in
this file's history rested on it; see R5.

**1. The Hb column is a real, well-behaved measurement.** Scatter about a
smooth (quadratic) trend is **11.5 %** of the mean, better than Hm's 14.3 % and
worse than Hz's 7.1 %. Hb and Hm residuals are not anti-correlated (r = +0.16),
so the fraction-1/fraction-2 split is not trading off. Mean Hb share of total Fe
is **3.52 %**, matching Garnie's published 3.5 ± 0.2 % for Dd2. The Hb column
should not be down-weighted or dropped.

**2. Growth factors across 20 → 44 h.** These are the shape constraints:

| | Hb | Hm | Hz | total Fe |
|---|---|---|---|---|
| 20 h | 1.215 | 1.479 | 23.05 | 25.74 |
| 44 h | 1.976 | 5.830 | 97.65 | 105.46 |
| factor | **1.63×** | 3.94× | 4.24× | 4.10× |

Hb is nearly flat while everything else quadruples. That is the single hardest
constraint in the dataset, and it is what the ladder currently misses: delivery
accelerates 3.73× over the window, so any model whose Hb removal does not
accelerate nearly as fast predicts Hb rising far too steeply.

**3. The required first-order sink on the Hb pool, solved from the data.**
With `k(t) = (v_up − dHb/dt) / Hb` and Hb smoothed by a quadratic:

| age | 20 | 26 | 32 | 38 | 44 |
|---|---|---|---|---|---|
| k required (h⁻¹) | 1.08 | 1.22 | 1.53 | 2.04 | 2.89 |

a **2.68× rise**. Regressed on candidate measured quantities:

| candidate | R² | predicted rise |
|---|---|---|
| Hz^(2/3) (crystal surface) | **0.984** | 2.30× |
| delivery `v_up` | 0.945 | 3.73× |
| Hz amount | 0.897 | 3.49× |
| age | 0.867 | 2.20× |
| `s_PM` (plasmepsin blot) | 0.797 | **2.48×** |
| 1/V_DV | −2.361 | 4.42× |
| V_DV | −5.154 | 0.23× |
| *required* | | *2.68×* |

No candidate reproduces both the shape and the size of the rise. `s_PM` comes
closest on magnitude; `Hz^(2/3)` tracks the shape best but is too shallow.

**4. The 24 h plasmepsin dip is real.** Earlier work here recorded it as an
artefact of a replicate the Figshare sheet drops at 24 h, and used that to
justify decoupling lysis from the blot. The raw sheet says otherwise: at 24 h
PM I reads 5.84 / 3.42 / 10.01 / 7.54 and PM IV reads 0.23 / 0.82 / 4.98 /
10.06, every one below its own 20 h and 28 h value, across two proteases and
four blots. Averaging all four replicates *deepens* the dip (s_PM = 0.256
against the shipped 0.312). The shipped knots are the conservative choice.
The observed Hb series has its own maximum at 26 h (2.105 fg, the highest
value in the series), which is what a release clock carrying the dip predicts.

**5. DV pH does not change, so acidification cannot be the accelerator.**
Garnie's pHrodo workbook reports intensity per unit volume of ~73,000 at every
timepoint from 20 to 40 h. The signal scales with lumen volume alone. A
maturing-pH term raising protease activity over the window is not available.

## The rejected hypotheses

### R1 — crystallisation second-order in haem (dimerisation). REJECTED.

Haemozoin is a dimer of Fe(III)PPIX, so the committed step might be
second-order. Refuted by the Hm series: a second-order drain makes free haem
stand at √(v_up/k), i.e. nearly flat — **1.72 → 2.22 fg against an observed
1.48 → 5.83 fg**. Hm χ²_red = 84–285 across six decades of the rate constant.

### R2 — second-order (aggregation) sink on the Hb pool. REJECTED.

Premise removed on inspection: the Combrinck assay quantifies **haem** as the
Fe(III)–pyridine complex, so apo-globin is invisible and globin aggregation
moves a reading only if haem goes with it. Numerically it also blows up — a
lumen concentration at `V_DV(16 h) = 0.0095 fL` is ~1.9 M, and a second-order
rate there diverges. (Separately: Garnie collected no data below 20 h, so the
16–20 h segment every model integrates is extrapolation.)

### R3 — haemozoin growth limited by crystal surface area. REJECTED.

`d[Hz]/dt = K_SURF · n_Hz^(2/3) · [Fe3]_aq`, motivated by Kapishnikov's
oriented nucleation at the DV membrane and Egan's lipid–water interfacial
growth: bulk `k_hz` implicitly assumes surface is never limiting. Chosen
because Hz^(2/3) was the best regressor for the required Hb sink (R² 0.980).
Refuted by Hm again: χ²_red 190–285 over K_SURF = 10¹⁰–10¹⁴.

### Saturated-protease integrator (zero-order digestion). REJECTED.

`dHb/dt = v_up(t) − Vmax·s_PM(t)`, a structure genuinely distinct from
`v_up/k`. Best fit Vmax = 4.35 fg Fe/h, Hb(20 h) = 0.95 fg → **Hb χ²/dof =
5.12**, and the trajectory diverges late (4.76 fg at 44 h) because a near
balance of two large terms is ill-conditioned.

### R4 — blot-shaped lysis clock with a faster mature anchor. REJECTED.

The conclusion above says the Hb sink needs a rate rising 2.48x, and `s_PM` is
the only measured quantity that gives exactly that rise. Model 13 already used
the raw blot but anchored it at Klemba's `ln2 / 20 min`, which puts the clock at
0.84 -> 2.08 h-1 against the 1.09 -> 2.70 h-1 the data require: too slow at both
ends, hence its high Hb bias. Klemba's 20 min is an **upper bound on the
half-life**, so a faster mature rate is permitted, and the data-implied
2.70 h-1 is `t_1/2` = 15.4 min, inside that bound.

Scanning the mature half-life with the blot shape intact:

| `t_1/2` (min) | 20 | 18 | **16** | 14 | 12 | 10 |
|---|---|---|---|---|---|---|
| chi2 | 60.9 | 45.9 | **40.9** | 45.8 | 60.6 | 85.2 |
| Hb chi2_red | 1.63 | 0.75 | 0.82 | 1.87 | 3.91 | 6.94 |
| Hm chi2_red | 4.92 | 4.12 | 3.46 | 2.93 | 2.51 | 2.18 |

Best chi2 = 40.9 (AICc 47.9, k = 3) at 16 min — better than Model 16 (60.9) and
Model 17 (50.2) but not Model 17b (32.8 / 39.8). **Rejected as an improvement**,
and the scan is the informative part: Hb and Hm pull in opposite directions
across the whole range, monotonically. A faster clock fixes Hm and breaks Hb and
vice versa, with no interior optimum that satisfies both. In a single chain
Hb -> Hm -> Hz, that is what it looks like when the error is *not* in the rate
connecting them.

Which is what sent the search to the reservoir instead.

### R5 — free haem held in a reservoir proportional to haemozoin mass. REJECTED (was "Model 18").

**Premise.** Models 7–17 hold assayable free haem in a bulk neutral-lipid pool
(Egan NLBs; Hoang logP 2.6 → `K_partition = 398`, `vol_fract_lip = 0.016`) in
rapid equilibrium with aqueous haem, so the pool tracks the *instantaneous haem
release flux*. Against the then-current Dd2 table, Model 16 fitted free haem at
χ²_red **4.92** — badly — while the measured Hm/Hz ratio looked flat. A
reservoir proportional to accumulated crystal instead of to release flux fitted
it at χ²_red 1.14, and that was committed as Model 18 (with Model 18b adding a
fitted lysis anchor).

**Why it was rejected.** The Dd2 table was then re-extracted from the published
workbook by `haem_kinetics/components/garnie_source.py` and found to disagree
with the source at 13 of 27 entries. Two Hm digits did the damage:

| age | shipped | source |
|---|---|---|
| 23 h | 3.115 | **2.344** |
| 32 h | 2.492 | **4.043** |

Together these manufactured a "stall" in free haem that the lipid reservoir
could not reproduce. On the corrected table Model 16 fits free haem at χ²_red
**0.68**. The reservoir was never broken, and the defect R5 was built to repair
does not exist.

Rescored on the corrected target, R5 cost a parameter for nothing:

| model | χ² | k | AICc | Hb | Hm | Hz |
|---|---|---|---|---|---|---|
| Model 16 | 38.94 | 2 | **43.44** | 2.85 | 0.68 | 0.79 |
| R5 ("Model 18") | 37.09 | 3 | **44.13** | 2.85 | 0.46 | 0.81 |
| Model 17b | 26.21 | 3 | **33.25** | 1.51 | 0.50 | 0.90 |
| R5b ("Model 18b") | 23.63 | 4 | 33.45 | 1.32 | 0.47 | 0.83 |

R5 is *worse than its own chassis* by AICc, and R5b buys nothing over 17b.

**What survives.** The data observation is real and strain-replicated: fitting
`Hm = c·Hz^p` SEM-weighted gives p = 0.969 ± 0.055 in Dd2 and 0.912 ± 0.051 in
NF54, with p = 1 beating p = 2/3 by roughly 6× in χ² in both. Free haem really
does scale with crystal mass. But the lipid reservoir already reproduces that,
so the observation does not discriminate between mechanisms and does not
license a new pool.

**What does not survive.** The mechanism. R5 held the pool as a disordered
monolayer on the β-haematin crystal faces, with the amplitude written as a
crystal width (91 nm) via the Pagola unit cell. There was never a measurement
behind that: a "published bracket" cited from the Kapishnikov SI was withdrawn
on reading the source (the "20 crystals of 500×50×50 nm³" there is a
hypothetical in an in-vitro rate conversion in octanol), and the Combrinck
assay mapping additionally required the layer to be SDS-soluble, i.e.
disordered, which was also unsupported. `models/surface.py` (the β-haematin
lattice geometry) was deleted with the model.

**Lessons recorded.**

1. A model motivated by a single residual is only as good as that residual.
   Model 16's Hm χ²_red of 4.92 was two wrong digits, not chemistry.
2. Check the target data against its published source *before* building on it,
   not after. `test_garnie_source.py` now pins both strain tables to the
   workbooks so this cannot recur silently.
3. The 23 h "outlier" that several earlier analyses had to argue around
   (Hm/Hz = 11.0 % against ~6.5 % either side) was an artefact. At the source
   value the ratio is 6.2 % and there is no outlier.

### R6 — lysis clocked by the measured DV volume. REJECTED.

**Premise.** Model 19 argues that inner-vesicle lysis is a membrane process,
so its capacity scales with area, and uses the parasite's growth exponent as a
stand-in (`k ∝ exp(⅔·B·t)`). R6 replaced the stand-in with the measured
vacuole: `k ∝ V_DV(t)^(⅔)`, with

```
V_DV = aqueous lumen (Garnie pHrodo, per strain)
     + crystal volume (from measured haemozoin Fe, Pagola cell)
```

The crystal term is exact and free of parameters — `V_Hz = 7.6337e-3 fL per
fg Fe`, implied density 1.446 g/cm³ against β-haematin's 1.4–1.5. That part
survives, in `models/haemozoin.py`.

**What it did.** Anchors refitted per strain, as A and B already are:

| | Dd2 χ² | NF54 χ² |
|---|---|---|
| Model 19 (growth clock) | **18.83** | 3005 |
| R6 (measured DV) | 91.96 | **115.7** |

A 26-fold gain on NF54 — by far the best NF54 fit this project has produced,
Hb χ²_red 419 → 6.8 — and five times worse on Dd2.

**Why it was rejected.** Three reasons, in increasing order of weight.

1. **The crystal term does no work where the model wins.** With `V_ref`
   finely optimised for each:

   | | lumen only | lumen + crystal |
   |---|---|---|
   | Dd2 | 159.1 | **91.9** |
   | NF54 | 116.3 | **115.7** |

   On NF54 the elaboration is worth 0.6 χ² out of 116. The mechanistic
   novelty — that the membrane encloses the crystal too — matters only in
   Dd2, the strain where the model fails. Where it succeeds it reduces to
   "lysis ∝ lumen^(⅔)".

2. **The two volumes are nearly the same curve.** Normalised to its own mean,
   lumen + crystal tracks lumen at **r = 0.992 (Dd2) and 0.988 (NF54)**. There
   was never much room for the crystal term to change the shape.

3. **It is close to fitting the data with itself.** The pHrodo lumen is
   independent of the fractionation assay, but the crystal term is built from
   haemozoin, which is **91 % of the iron being fitted**, so the clock depends
   on the model's own principal output. Both datasets also come from the same
   cultures in the same study.

Add that the strain difference still has to be absorbed into a 10×
difference in the anchor — 1.6 fL for Dd2, 0.15 fL for NF54, i.e. NF54 lysing
4.7× faster at equal DV volume — and the volume term is supplying shape within
a strain rather than explaining the difference between them.

**What survives.**

- `models/haemozoin.py`: crystal volume from iron, with no free parameter.
- `examples/dv_volume.py`: the measured DV composition for both strains. It
  shows that at 44 h haemozoin is **83 % of Dd2's vacuole**, so the apparent
  late "lumen collapse" (23× in aqueous terms) is only ~4× in
  membrane-enclosed terms — largely crystal displacing aqueous space.
- The observation itself: **a lumen-driven clock fits NF54 twenty times
  better than any growth-driven one.** That is a real feature of the NF54
  data and the next NF54 mechanism should explain it. It is not, on this
  evidence, a mechanism.

**Still open.** Whether Dd2's late DV membrane really shrinks at all. If it
does not, the quantity driving lysis is neither volume used here.

## What separates Dd2 from NF54, measured

Data only, from `examples/strain_comparison.py` and `examples/dv_volume.py`.
Both strains interpolated onto a common 20–44 h grid where compared.

**1. Haemoglobin differs most; haemozoin barely differs at all.** Mean share
of each strain's own total Fe:

| species | Dd2 % | NF54 % | Dd2/NF54 |
|---|---|---|---|
| Hb | 3.52 | 1.08 | **3.26** |
| Hm | 5.82 | 7.89 | 0.74 |
| Hz | 90.66 | 91.02 | **1.00** |

**2. The strains are not simply time-shifted.** Shift that best aligns NF54's
shape onto Dd2's:

| | Hz | Hm | Hb | aqueous lumen | total DV |
|---|---|---|---|---|---|
| best shift | **0.00 h** | 2.00 h | 12.00 h | **8.75 h** | 9.00 h |

Haemozoin is synchronous between the strains while their vacuoles are ~9 h
apart. Whatever sets the crystallisation schedule is not the vacuole.

**3. Of the three species, only haemoglobin tracks the vacuole.** Correlation
of each species' Dd2/NF54 difference with the volume difference across ages:

| species | vs lumen | vs total DV | log–log slope |
|---|---|---|---|
| **Hb** | **0.809** | **0.877** | **+0.348** |
| Hm | 0.157 | 0.204 | +0.024 |
| Hz | 0.651 | 0.631 | +0.035 |

Fitting `Hb_ratio ∝ (lumen_ratio)^p` gives **p = 0.348, R² = 0.879**. Hm and
Hz have slopes indistinguishable from zero — they do not respond to volume at
all. So the vacuole difference accounts for the haemoglobin difference and
nothing else.

**4. But volume does not normalise the amounts.** Converting each species to a
lumen concentration makes the strain gap *worse*, not better — the scatter of
the Dd2/NF54 ratio across ages rises from 50.8 % to 91.5 % for Hb, 16.8 % to
118.7 % for Hm and 11.7 % to 123.7 % for Hz. The species amounts are not set
by lumen concentration, which is why R6's volume-driven clock failed on Dd2.

**Reading.** The haemoglobin pool is vacuole-associated with a sub-linear
exponent (~⅓), while haem and haemozoin are volume-independent. A mechanism
for the Hb pool should therefore couple to vacuole size, and must do so
without making crystallisation volume-dependent — which the current rate law
already satisfies, since `dn_Hz/dt = k_hz · n_aq` is volume-free in amount
terms.

### Digging into the Hb–vacuole link: what the lysis rate actually requires

The Hb pool is set by `Hb_ss = v_up / k_release`, so asking what drives Hb is
asking what drives `k`. Solving it from each strain's own data,
`k(t) = (v_up − dHb/dt) / Hb` with Hb smoothed by a quadratic:

| age | Dd2 k (h⁻¹) | NF54 k (h⁻¹) | k ratio | V ratio |
|---|---|---|---|---|
| 22 | 1.11 | 6.35 | 0.17 | 5.61 |
| 30 | 1.41 | 6.21 | 0.23 | 2.73 |
| 38 | 2.04 | 5.03 | 0.41 | 0.25 |
| 42 | 2.56 | 4.70 | 0.54 | 0.16 |

Two things stand out. **NF54 lyses ~3.4× faster throughout** (strain means
1.68 vs 5.74 h⁻¹), and the two rates move in **opposite directions** with age —
Dd2's rises 2.68× while NF54's falls to 0.81×.

This is not an artefact of NF54's suspect absolute calibration: `k` is
scale-invariant, since a uniform calibration factor multiplies `v_up`, `Hb`
and `dHb/dt` alike and cancels.

**A single law does not fit both strains** if it must also reproduce their
levels. Pooled regression of `ln k` reaches R² ≤ 0.18 with 83–87 % mean error
on Dd2, whatever combination of volume and age is used.

**But one law does fit, once each strain has its own rate constant.** Fitting
`k_s(t) = C_s · X(t)^a` — one exponent `a` shared, prefactor `C_s` per strain:

| driver X | a | R² |
|---|---|---|
| **aqueous lumen** | **−0.189** | **0.944** |
| total DV | −0.222 | 0.925 |
| DV area (V^⅔) | −0.334 | 0.925 |
| delivery `v_up` | +0.189 | 0.898 |
| age | +0.013 | 0.902 |

with `C_Dd2 / C_NF54 = 0.290` in every case. A second driver adds almost
nothing (R² 0.944 → 0.964), so one suffices.

**Reading.** The vacuole does modulate the haemoglobin pool, weakly and
inversely — a bigger vacuole gives slower lysis, `k ∝ V^(−0.19)`. That
exponent has no obvious geometric meaning (it is neither ⅓ nor ⅔), so it is
empirical. What volume does **not** explain is the **3.45× difference in the
rate constant between the strains**, and that is the larger effect by far.

The volume association is nonetheless real rather than an age artefact: after
removing the common age trend, the partial correlation of the Hb ratio with
the volume ratio is **+0.70**, while the same control on haemozoin collapses
to **+0.05** — exactly as it should, since Hz is volume-independent.

**So the question has moved.** It is no longer "does volume drive Hb" — it
modulates it — but "what makes NF54's inner-vesicle lysis 3.4× faster than
Dd2's at every age". That is a strain property, not a geometric one. An
obvious candidate is PfCRT, which is mutant in Dd2 and sits in the DV
membrane, but nothing here tests that and no model should assume it.

**Not built as a rung.** `k ∝ C_s · V^(−0.19)` would fit well and explain
nothing: an empirical exponent plus a per-strain constant is two fitted
quantities standing in for a mechanism, which is what rule 1 forbids.

### R7 — the PfCRT peptide pool as a model rung. REJECTED.

**Premise.** `lysis_strain_difference.md` makes a well-supported literature
case that Dd2's slower haemoglobin processing follows from its CQR *pfcrt*
allele exporting peptides poorly. Shafik's measurement backs it
quantitatively: Dd2's isoform transports peptides at **40.5 %** of
PfCRT3D7's, against the **29.3 %** our fit predicted. R7 tried to turn that
into a rung.

**What was built, and why it resolved nothing.** The committed version added
an explicit peptide pool with Michaelis–Menten PfCRT export and **no
feedback**, because no defensible feedback form exists (competitive product
inhibition needs ~58 mM free peptide). It therefore changed no fit at all —
Hb/Hm/Hz identical to Model 19's to 3.4e-7. That is precisely the defect this
project already records against Model 3, a documented rung whose single change
does nothing. Building one knowingly is worse, not better.

**Two repairs were tried and both failed.**

1. **Throughput ceiling** — digestion cannot outrun clearance. A ceiling only
   ever *raises* standing Hb, but the model already over-predicts NF54's Hb by
   fourfold, so it moves NF54 the wrong way at every turnover. Dd2's fit was
   untouched until the ceiling bit, then both degraded together.

2. **Capacity-scaled clock** — `k_release ∝` the strain's measured PfCRT
   capacity. This looked excellent at first: NF54 improved from χ² 9653 to
   141–633 depending on the anchor, the first real movement on that strain.
   Then the arithmetic:

   > `k = k₀·exp(⅔·B·(t − t_ref))`, so multiplying by 1/0.405 = 2.469 is
   > **exactly** a shift of `ln(2.469)/(⅔·B)` = **24.7 h** in the anchor.

   Verified numerically: capacity-scaling at anchor 20 h and plain Model 19 at
   anchor −4.7 h give the same trajectories. **A constant capacity ratio is
   absorbed by the clock anchor.** With a free per-strain anchor it is a
   relabel; with a shared anchor it fits neither strain (best joint is Dd2 78
   / NF54 141, against Dd2 19 for Dd2 alone).

**The real conclusion, which is worth more than the rung.** *This data cannot
distinguish the PfCRT mechanism from an arbitrary per-strain rate constant*,
because the quantity the mechanism predicts — a constant ratio between the
strains — is exactly the quantity the lysis clock already absorbs. The
agreement between 0.405 and 0.293 remains real and striking, but it is not
something this dataset can be used to *test*.

**What would discriminate.** Two experiments, both specific:

1. **A third strain.** Shafik measured 7G8 at **71.7 %** and Ecu1110 at
   **61.5 %** of wild-type peptide transport. The mechanism predicts their
   haemoglobin-processing rates should sit between Dd2's and NF54's *in that
   proportion*. A per-strain rate constant predicts nothing. One
   fractionation series on either strain decides it.
2. **A vacuole-resolved peptide measurement.** The pool model predicts a
   ~56× DV peptide difference between the strains at kcat ≈ 300 s⁻¹; Shafik's
   whole-cell peptidomics shows 1.33×. The anchor cannot absorb that.

**Kept from the attempt.** The scan that turned the missing turnover number
into a prediction — **PfCRT's kcat should lie near 200–400 s⁻¹**, since below
~180 both strains' pools diverge and above ~450 both clear comfortably and no
strain difference is possible. That prediction stands independently of the
rung and is testable by targeted proteomics or single-molecule work.

`conc_pep` is left in `fit_metrics.SKIP_TOTAL`: peptide carries no iron, and
if a pool is ever reinstated that exclusion must be there from the start or
the model invents iron.

### R8 — no vesicle pool; peptide feedback on digestion; PfCRT rate-limiting. REJECTED.

**Premise.** Drop the inner-vesicle compartment, let haemoglobin stand in the
lumen, and make digestion self-limiting through the peptides it produces:

```
d[Hb]/dt = v_up − v_dig − [Hb]V̇/V
v_dig    = native-Hb MM / (1 + [P]/Ki)
d[P]/dt  = (N_pep/4)·v_dig − v_export − [P]V̇/V
v_export = kcat·n_PfCRT·a_strain·[P]/(Km_crt + [P])
```

The attraction: the strain difference would stop being fitted. Dd2 and NF54
would differ *only* in `a_strain` — PfCRT's measured 40.5 % vs 100 % — and
because capacity enters a **saturable** term, an anchor could not absorb it
the way R7 showed it absorbs a constant ratio.

**It needed one extra thing, and that was defensible.** Feedback scales the
*rate*, so with zero-order digestion the pool is still undetermined — verified
directly: at the peptide-assay Km, predicted Hb sits at its seed value
whatever the feedback. A standing pool requires digestion first-order in Hb,
i.e. `Km ≫ [Hb]`. That is the "peptide vs native-Hb kinetics" gap `AGENTS.md`
already flags, so raising it was legitimate.

**Metrics at the joint optimum** (kcat 800 s⁻¹, Ki 30 µM, Km × 1e5):

| | χ² | k | AICc | Hb | Hm | Hz |
|---|---|---|---|---|---|---|
| Model 19 Dd2 | **18.8** | 3 | **25.9** | 0.74 | 0.46 | 0.88 |
| R8 Dd2 | 212.2 | 5 | 225.1 | 22.05 | 0.40 | 1.13 |
| Model 19 NF54 | 3004.7 | 3 | 3012.1 | 419.2 | 9.06 | 1.01 |
| **R8 NF54** | **167.3** | 5 | 181.3 | 13.00 | 9.72 | 1.17 |

So NF54 improves 18-fold and Dd2 degrades 11-fold, for two extra parameters.
That alone would be arguable. What kills it is the direction.

**It gets the strain order backwards.**

| | observed | R8 |
|---|---|---|
| mean Dd2/NF54 assay Hb | **2.26** | **0.38** |

Dd2 holds *more* haemoglobin than NF54 in the data and *less* in the model.
No parameter set in the scanned range (kcat 50–800, Ki 1–1000 µM,
Km × 1e4–1e5) produced a ratio above 0.82.

**And PfCRT contributes nothing.** Holding delivery fixed and swapping only
the transport capacity:

| | mean Hb |
|---|---|
| NF54 delivery, NF54 PfCRT (1.0) | 0.510 |
| NF54 delivery, **Dd2 PfCRT (0.405)** | **0.510** |

**A factor of 1.00.** At the joint optimum PfCRT export is fast enough that
`[P] ≪ Ki`, the inhibition never engages, and the entire strain difference in
the model comes from the fitted delivery constants. The mechanism the rung
exists to test is inert in it.

**Why that happens, and what it means.** At steady state the peptide pool
adjusts until export carries the whole production, so `v_dig = v_up`
regardless of capacity — the pool absorbs the strain difference instead of
passing it to haemoglobin. For the feedback to bite, `[P]` must sit near `Ki`
in one strain and below it in the other, and the scan found no corner of the
parameter space where that coincides with a usable fit.

**Status of the PfCRT account after R7 and R8.** The literature case
(`lysis_strain_difference.md`) is unchanged and still strong, and the
agreement between Shafik's measured 0.405 and our fitted 0.293 still stands.
What two attempts have now shown is that **this dataset cannot be made to
test it**: as a constant ratio it is absorbed by the lysis anchor (R7), and as
a saturable feedback it is absorbed by the peptide pool (R8). Both failures
are structural, not numerical.

The discriminating experiments named in R7 are unchanged and are now the only
route: a third strain (7G8 at 71.7 %, Ecu1110 at 61.5 % of wild-type peptide
transport) or a vacuole-resolved peptide measurement.

---

## R9 — Vesicle lysis diluted by the vacuole (`k ∝ 1/V_DV`), shipped briefly as Model 20

**The hypothesis.** Every proteolytic rate in the ladder is driven by a
concentration obtained by dividing a per-parasite enzyme amount by the lumen
volume (`_enzyme_conc = n_E / V_DV(t)`, from `model3.py` onward). Inner-vesicle
lysis is the same kind of event — lumenal hydrolases attacking a membrane
suspended in that lumen — yet Models 6–19 applied `k_release` as a bare
constant, the one rate exempted from that bookkeeping. Removing the exemption
gives

    k_release(t) = k_htv_release · V_ref / V_DV(t)

with a single `V_ref` shared by both strains. The strain difference then comes
entirely from the measured volumes, with no per-strain parameter. This was
attractive because it is a *consistency correction* rather than a new term.

**Why it is rejected: it gets the strain order backwards.**

The binding requirement is one model fitting Dd2 and NF54. The sharpest
strain observable is standing haemoglobin, which is **2.26× higher in Dd2**.

| | mean assay Hb, Dd2 | NF54 | ratio | observed |
|---|---|---|---|---|
| raw lumen `V_DV(t)` (the mechanism) | 0.451 | 0.720 | **0.63** | 2.26 |
| running maximum `V_env(t)` (as shipped) | 1.187 | 0.966 | **1.23** | 2.26 |

Applied honestly the law predicts Dd2 holds *less* haemoglobin than NF54 — the
same sign error that killed R8. The shipped version only got the order right
because it replaced `V_DV(t)` with its running maximum, which **dilutes a
lumenal enzyme by a volume it does not occupy**. That substitution, not the
mechanism, was carrying the result: it also supplied the entire difference
between joint χ² 219 (envelope) and 247 (raw lumen).

**Why the raw lumen inverts the order.** Dd2's aqueous lumen collapses 23×
after 32 h as haemozoin displaces it (3.56 fL → 0.15 fL). A dissolved
hydrolase is concentrated by that collapse, so lysis *accelerates* late and
drains the haemoglobin the data say is still there. The envelope suppressed
exactly this prediction. It is a genuine consequence of the mechanism and
cannot be removed without abandoning it.

**The magnitude never worked either.** On mean volumes the law predicts a
lysis ratio k(NF54)/k(Dd2) of 1.21 against the 3.45 the data require, so even
with the sign repaired it supplies about 15 % of the gap on a log scale. The
remaining fit came from the *timing* of V(t) — the lumens peak eight hours
apart — not from the dilution itself.

**`V_ref` was admissible, which is not enough.** The fitted 4.25 fL exceeds
both strains' peak lumen (Dd2 3.56, NF54 2.74 fL), so the implied half-life
stays at 0.6–16.7 min throughout. Klemba 2004 reports t½ < 20 min as an
*upper* bound, so a capacity above it is permitted rather than contradicted.
The parameter was therefore legitimate; the law it parameterised was not.

### What R9 establishes for the next rung

1. **The sign problem is structural, not a tuning failure.** With *any*
   strain-blind clock the architecture predicts the wrong order. Holding
   Model 19's law and sharing its anchor across strains gives a ratio of
   0.76 at a 38 h anchor, 0.78 at 32 h and 0.75 at 44 h — essentially
   anchor-independent. NF54 stands higher because its iron budget is larger
   (124.7 vs 106.0 fg), and nothing in the clock overturns that.

2. **The standing pool is vesicular, and the data agree.** Dd2's measured Hb
   is nearly flat across the window (1.215 → 1.976 fg, 1.63×) while its
   aqueous lumen swings 23×. A lumenal pool would track the volume; a
   vesicular transit pool, set by `v_up / k_release`, does not. This supports
   the vesicle compartment and localises the strain difference to
   `k_release`, which must be **3.45× slower in Dd2**.

3. **DV acidity is not the lever — ruled out by Garnie's own data.** If
   acid-dependent hydrolases lysed the vesicle more slowly in a less acidic
   Dd2 vacuole, that would have the right sign. The pHrodo workbooks
   (`data/garnie/phrodo_Dd2.xlsx`, `pHrodo NF54.xlsx`) give lumen pHrodo
   concentration as intensity/volume:

   | strain | ages | mean intensity/volume |
   |---|---|---|
   | Dd2 | 24 h | 66 106 |
   | NF54 | 20–44 h | 63 738 – 67 114 |

   Strain- and age-invariant to within 5 %. The two vacuoles are equally
   acidic, so pH cannot supply a 3.45× difference in lysis.

4. **Delivery and crystal volume stay ruled out** (carried over from Model 20's
   scans): a shared `A, B` moves `v_up` by under 1.2× against a 2–10× deficit,
   and including the crystal volume moves the joint fit by 1 unit.

So the surviving requirement is sharp: a **measured, strain-resolved quantity
that slows inner-vesicle lysis ~3.45× in Dd2**, which is neither delivery,
nor lumen volume, nor pH, nor PfCRT peptide transport (absorbed structurally
in R7 and R8).

---

## R10 — No vesicle: rate-determining digestion via a native-Hb kcat rescale

**The hypothesis.** `docs/enzyme_kinetics.md` shows the shipped peptide `kcat`
values overstate digestive capacity ~1000×. If native-Hb turnover is that much
slower, digestion becomes rate-determining, haemoglobin is no longer pinned
near zero, and the inner-vesicle compartment — introduced precisely because
`dHb/dt = v_up − Vmax` has no stable fixed point when `Vmax ≫ v_up` — might be
unnecessary. That would be a simpler model: one haemoglobin pool, delivered
straight into the lumen, with digestion as its only sink.

It is also well-posed as a strain test. With **one shared** `kcat` scale
applied identically to both strains and no per-strain digestion parameter, any
difference in standing Hb would have to come from the measured delivery
constants `A` and `B` alone — zero fitted per-strain quantities.

**Built and scanned** (Model 16 chemistry, vesicle slot empty for all time,
`k_enzymes_native` kcat × one shared scale). Iron conserved throughout, drift
~1e-4 fg:

| scale | Dd2 χ² | Dd2 Hb | NF54 χ² | NF54 Hb | joint |
|---|---|---|---|---|---|
| 1.0 (peptide values) | 255.9 | 26.79 | 396.4 | 46.86 | 652 |
| 1e-2 | 255.9 | 26.78 | 396.2 | 46.83 | 652 |
| **6e-3 (best)** | **255.8** | **26.78** | **394.8** | **45.35** | **651** |
| 4e-3 | 243.0 | 25.02 | 1358.0 | 170.20 | 1601 |
| 3e-3 | 525.5 | 55.00 | 6387.0 | 873.18 | 6913 |
| 1e-3 | 18487 | 2034 | 574914 | 81999 | 593401 |
| 1e-5 | 64070 | 7058 | 2148535 | 306690 | 2212605 |

**Rejected: no scale fits, and the failure is structural.** The best joint is
651 against Model 19's 128, and Hb never approaches χ²_red 1 anywhere. Above
~6e-3 haemoglobin is pinned too *low* (χ²_red 26.8); below ~4e-3 it diverges.
There is no intermediate where it is right — the scan passes straight from
collapse to runaway.

### Why rescaling kcat cannot work, whatever the value

Because it changes `Vmax` but **not the order of the reaction**. Even in the
best-fitting no-vesicle run, lumenal haemoglobin sits far above every `Km`:

| age | [Hb] tetramer | [S]/Km (vs the smallest Km, 0.49 µM) |
|---|---|---|
| 20 h | 1.08e-5 M | 22 |
| 26 h | 7.63e-5 M | 156 |
| 32 h | 1.77e-4 M | 362 |
| 38 h | 7.01e-5 M | 143 |
| 44 h | 7.83e-5 M | 160 |

(`k_enzymes_native` Km: PM I 0.49 µM, FP-2 0.90 µM, PM II 2.6 µM.)

So digestion is saturated and therefore **independent of haemoglobin
concentration**: `v_dig ≈ Vmax`. With no Hb-dependence there is no negative
feedback, so `dHb/dt = v_up − Vmax` admits no stable standing pool — Hb
collapses if `Vmax > v_up` and grows without bound if `Vmax < v_up`. Scaling
`kcat` only moves which side of that knife-edge the model falls on, which is
exactly why the scan is flat across two orders of magnitude and then explodes.

For digestion to self-regulate, the lumen would have to hold `[Hb] ≲ Km`,
i.e. ~100–400× *less* haemoglobin than even this run carries and further still
from the measurement. No assay supports raising Km by the required ~1000×.

### What R10 establishes

**The vesicle compartment is a real inference, not an artefact of the bad
kcat.** This was the open worry in `docs/enzyme_kinetics.md`: that the ~1000×
capacity overstatement was what forced the vesicle to exist. It is not.
Saturation forces it, and saturation holds at the *observed* haemoglobin level
regardless of turnover number.

Strictly, what the argument requires is **a protease-inaccessible haemoglobin
compartment that drains at a finite rate** — not specifically a vesicle. But the
vesicle is the realisation with direct morphological support rather than an
invented device. Milani et al. (*mBio* 2015, `data/`) describe the cytostome
pinching off into a double-membrane haemoglobin-filled vesicle which is
transported to the DV, where "the outer membrane of the vesicle fuses with the
DV plasma membrane, resulting in the delivery of a single-membrane,
hemoglobin[-filled vesicle]" into the lumen. That single-membrane vesicle
sitting in the DV lumen, which must be lysed before its cargo meets the
proteases, is exactly `conc_hb_htv`. The same paper shows E64-treated cells
accumulate "undigested hemoglobin in the DV", confirming the cargo is intact Hb.

Three independent lines now support the compartment: saturation (this entry),
the measured flatness of Dd2's Hb (1.63×) against a 23× swing in its aqueous
lumen (R9), and Milani's morphology. What remains unsupported is the **rate**
at which it drains — `k_release` has only Klemba's upper bound, and the 6.77×
strain difference in it is fitted. The kcat artefact remains real and still matters
for anything that makes digestion rate-determining — it just cannot remove the
vesicle.

Also confirmed: the simpler architecture gets the **strain order wrong too**
(Hb ratio 0.03–1.00 against the observed 2.26 across the whole usable range),
so the measured delivery constants do not by themselves generate the strain
difference. That is now the third independent route to the same conclusion,
after R9 and the anchor/volume tests.

---

## R11 — Two vesicle populations: the Elliott "Big Gulp" and SHVs

> **Independently corroborated by Garnie et al. themselves**
> (`data/s42003-025-08991-z.pdf`), who reach the same conclusion from the same
> measurement: "A noteworthy observation is that the low levels of hemoglobin
> and gradual increase in total Fe over time do not support one of the modes of
> uptake previously suggested termed the 'big gulp'. Rather the data support
> the reliance on cytostomal invaginations as the primary method of uptake in
> line with other previous findings that have also contradicted the big gulp
> theory." Our refutation below was derived independently, by fitting, before
> that passage was read; the agreement is a check on both.

**The hypothesis.** Models 5–19 hold one inner-vesicle pool with one
first-order lysis rate, i.e. they assume the vesicle population is homogeneous
and unchanging. Elliott 2008 (*PNAS*, FCR3) measures otherwise — two
populations of very different size:

- the **Big Gulp**, a single large ring-stage haemoglobin vacuole, which in
  parasites ≤ 30 h old is **~95 % of haemoglobin-vacuole volume**;
- **SHVs**, small double-membrane vesicles **68 nm** across, each **0.15 %** of
  a Big Gulp by volume, formed continuously from the cytostome.

Lysis is a membrane process, so rate per unit *cargo* goes as surface/volume,
i.e. as 1/diameter. The measured volume ratio fixes the diameter ratio at
(1/0.0015)^⅓, so SHV cargo lyses **8.74× faster per unit** than Big Gulp cargo
— geometry from measured volumes, not a fitted factor:

    d[BG]/dt  = −k(t)·BG                  (drains; a one-off ring event)
    d[SHV]/dt = v_up(t) − 8.74·k(t)·SHV
    assay Hb  = BG + SHV + lumen Hb

The appeal was that one law gives two shapes: a Big-Gulp-dominated strain shows
a **high, declining** Hb share as that slow pool drains (Dd2 falls 5.56 → 1.71 %)
and an SHV-dominated one a **low, flat** share set by delivery ÷ lysis (NF54 is
flat, 0.94 → 1.30 %). The strain quantity would be an amount in fg with a
measurable value, not a dimensionless multiplier.

**Rejected: both strains want no Big Gulp at all.**

| Big Gulp (fg) | Dd2 χ² | NF54 χ² |
|---|---|---|
| **0** | **18.4** | **108.6** |
| 1 | 92.9 | 108.1 |
| 4 | 106.6 | 142.9 |
| 15 | 312.0 | 412.5 |
| 25 | 565.0 | 756.6 |

At BG = 0 the model reduces exactly to Model 19 (verified: Dd2 18.4 / Hb 0.73,
NF54 108.6 / Hb 5.76, at `REL = 1/8.74`), and every non-zero Big Gulp is worse.
NF54's apparent best at 1 fg (108.1 against 108.6) is within rounding of the
null and corresponds to a pool 1 % of the size Elliott's 95 % figure implies.

**Why it cannot work, independently of the numbers.** A Big Gulp is *seeded and
never replenished*, so its contribution can only **decay**. NF54's haemoglobin
**rises** 4.9× across the window, and no draining pool can produce a rising
pool. Dd2's absolute haemoglobin is roughly flat, which a draining pool cannot
produce either — its share declines only because the iron total grows beneath
it. So the two-population split is the wrong *sign* for NF54 and the wrong
*shape* for Dd2.

### What R11 establishes

**No initial-condition explanation can work.** This closes off a whole family
at once: anything seeded at t₀ and allowed to drain — a Big Gulp, the former
1.005 fg haemoglobin seed, any ring-stage carry-over — decays, while NF54's
standing haemoglobin grows in proportion to a throughput that quadruples. The
rising pool must come from a *supply* term, not from a starting condition.

Combined with the earlier scans, NF54's requirement is now very tightly
bounded: a **flat** `k_release` across 20–44 h, which no clock built on
parasite growth, lumen volume, cargo saturation, vesicle geometry or the
measured plasmepsin schedule has produced, while Dd2 simultaneously requires a
clock rising 2.4× — which the geometric ⅔ growth clock already delivers to
within 4 %.

---

## R12 — Peptide backup from PfCRT inhibiting LYSIS (not digestion)

**The hypothesis, and why it is not R8 again.** NF54 is the base case: its
required lysis rate is flat across 20–44 h, which is what a constant rate
constant gives. Dd2 is the modified one — 4–5× slower and rising 2.4×. So
something *slows* lysis in Dd2. Candidate: haemoglobin-derived peptides
accumulate because Dd2's mutant PfCRT exports them more slowly (Shafik 2020:
Vmax(Dd2)/Vmax(3D7) = **0.405 ± 0.008**, n = 5), and compete for the same
hydrolases that attack the inner-vesicle membrane.

R8 put this feedback on bulk **digestion**, where it was inert because
digestion runs at ~1000× excess over supply, so inhibiting it changes nothing.
**Lysis is different**: it is the rate-limiting step that sets standing Hb, and
the vesicle membrane is a poor substrate, so those enzymes are *not* saturated
with respect to it. Competition from an abundant peptide pool can bite there
while remaining irrelevant to bulk digestion. That made this worth testing
despite R7 and R8.

    d[P]/dt = N_pep·v_dig/4 − Vmax_crt·(V_ref/V_DV)·[P]/(Km + [P])
    k_lysis = k_release(t) / (1 + [P]/Ki)

`N_pep = 48.5` (574 residues ÷ 11.8 aa observed mean length) and the 0.405
ratio are measured; `Km ≈ 200 µM` is Shafik's apparent value; the absolute
turnover and `Ki` are scanned, as `peptide_transport_model.md` proposes. PfCRT
is a membrane transporter, so its capacity enters as a per-parasite **amount**
rate converted by `V_ref/V_DV(t)`, the same bookkeeping the enzymes use.

**Rejected on magnitude.** With the shared baseline set to NF54's rate so that
peptides have to slow Dd2 down from it — the correct form of "NF54 is the base
case" — the best joint is **273.7** against Model 19's 127.0, and Dd2's Hb
degrades to χ²_red 16.77 from 0.73.

| Vmax | Ki | Dd2 χ² | Dd2 Hb | NF54 χ² | joint |
|---|---|---|---|---|---|
| 3e-2 | 1e-3 | 463.7 | 48.55 | 104.6 | 568.3 |
| **6e-2** | **3e-4** | **163.6** | **16.77** | **110.2** | **273.7** |
| 1e-1 | 1e-3 | 187.5 | 19.45 | 108.1 | 295.7 |

**Why it is capped, independently of the scan.** At steady state export carries
production, so with Vmax(Dd2) = 0.405·Vmax(NF54):

    P_D/(Km + P_D) = 2.47 · P_N/(Km + P_N)

As `P_N → 0` this gives at most **P_D/P_N = 2.47**, and the inhibition factors
`(1 + P/Ki)` therefore differ by at most 2.47× as well. Above saturation Dd2
cannot export its production at all and the pool diverges — which is the
`Vmax = 1e-2` row, where both strains collapse past χ² 10 000.

**The lysis difference required is 6.77×.** So a measured 2.47× transport
deficit supplies about **47 % of it on a log scale** (ln 2.47 / ln 6.77). The
direction is right and the mechanism is real; the magnitude is roughly half
what the data demand, and forcing more drives the model into the divergent
regime where Dd2's haemoglobin blows up.

### Status of the PfCRT account after R7, R8 and R12

Three distinct tests, three different failure modes:

- **R7** — constant capacity ratio: absorbed by the lysis anchor.
- **R8** — feedback on digestion: absorbed by the peptide pool, because
  digestion is never rate-determining.
- **R12** — feedback on lysis: *not* absorbed, and in the right direction, but
  capped at 2.47× by the measured isoform ratio against a required 6.77×.

R12 is the most informative of the three: it is the first in which PfCRT
actually moves standing haemoglobin. It establishes that peptide backup is a
**contributing** factor and cannot be the whole explanation. Roughly half the
strain difference in lysis is still unaccounted for, and no candidate for the
remainder has survived (see R9–R11 and `unifying_both_strains.md`).

---

## R13 — Depletion-limited delivery, ruled out by NF54's late data

**The hypothesis.** `v_up = A·B·e^{Bt}` accelerates indefinitely and is only
truncated when the host is spent. Cytostomal uptake samples host cytosol, so
its rate should fall as that cytosol is consumed:

    v_up = A·B·e^{Bt} · host(t)/host(0)

with the closed form `H(t) = H₀·exp[−(A/H₀)(e^{Bt} − e^{Bt₀})]`. This was the
most mechanically defensible delivery change available, and it **fits the
inventory better** than the bare exponential — Dd2 R² 0.9487 against 0.930,
NF54 0.9895 against 0.979 — while reproducing the measured roll-off: NF54's
delivery peaks at 0.090 fg/min near 36 h against a measured 0.093 near 32 h,
where the old law runs to 0.128.

**Rejected: it empties the upstream pools exactly where the data fill them.**
Scanned with peptide-inhibited lysis and the crystallisation rate free (base
clock exponent, capacity, export capacity, Ki, `k_hz`), NF54's Hb cannot get
below χ²_red **6.67**, against 5.76 for Model 19 and 2.89 without the depletion
term. The trajectory shows why:

| age | Hb obs | Hb model | Hm obs | Hm model | total obs | total model |
|---|---|---|---|---|---|---|
| 36 | 0.978 | 0.520 | 6.019 | 5.511 | 85.9 | 83.2 |
| 40 | 1.271 | 0.446 | 7.584 | 5.131 | 101.6 | 103.6 |
| 44 | 1.587 | **0.242** | 9.499 | **3.234** | 119.5 | 118.0 |

Total iron tracks well throughout, so this is not a calibration failure. What
breaks is the partition: the host falls to 6.7 fg by 44 h, delivery stops, and
both upstream pools drain into crystal (model Hz 114.5 against 108.4 measured)
while the measurement shows **Hb and Hm still rising**.

**What that tells us, and it is not small.** NF54 has internalised 119.5 of
124.7 fg by 44 h — **96 % of its host** — and yet still holds 1.59 fg of
haemoglobin and 9.5 fg of free haem, both climbing. A pipeline that is still
full and filling is incompatible with a supply that is first-order in what
remains. So either

- the Fe budget is materially larger than the red-cell ceiling allows (but
  124.7 fg is already MCH 36, the top of the adult reference range - since
  2026-12-23 NF54 is quoted as mean + 3.5 SD = 129.29 fg instead, see
  Constants.STRAIN_RBC_INDICES), or
- **delivery is not limited by remaining host haemoglobin** over this window.

The second is the lesser evil but it leaves the bare exponential's late
overshoot (1.7× at 44 h) unexplained. This is the same knot as the Egan 2002
tension (trophozoites hold 61 ± 2 % of parasitised-cell iron against the ~96 %
these data imply) and it now blocks a delivery law that is otherwise better on
every other measure.


---

## R14 — A fitted lysis "damping" constant producing an Hb steady state

**The hypothesis.** Haemoglobin should approach a plateau rather than rise to
the last timepoint. Let lysis be damped as digestion proceeds, so the vesicle
pool settles; fit the damping strength per strain, with Dd2 reaching its
plateau sooner and higher than NF54.

The motivation is sound and comes straight off the data. Dd2's haemoglobin is
flat at ~1.95 fg from 26 h, while NF54's is still accelerating at 44 h:

| | 20 h | 26–28 h | 32 h | 38–40 h | 44 h |
|---|---|---|---|---|---|
| Dd2 | 1.22 | 2.11 | 1.99 | 1.95 | 1.98 |
| NF54 | 0.32 | 0.28 | 0.61 | 1.27 | 1.59 |

### Why it fails: the vesicle pool is already quasi-steady

Lysis equilibrates far faster than the window it is being asked to shape. On
Model 19 the lysis half-life is 16–39 min (Dd2) and 2–6 min (NF54), against a
24 h scoring window, and the integrated pool sits on its instantaneous
equilibrium at every age:

| age | Dd2 `H` (fg) | Dd2 `u/k` (×55.8) | NF54 `H` | NF54 `u/k` (×55.8) |
|---|---|---|---|---|
| 20 | 1.332 | 1.378 | 0.261 | 0.262 |
| 28 | 1.576 | 1.595 | 0.308 | 0.309 |
| 36 | 1.830 | 1.847 | 0.363 | 0.363 |
| 44 | 2.124 | 2.138 | 0.427 | 0.427 |

`H/(u/k)` is constant at 55.4 → 55.8 — the Fe mass factor — i.e. **the pool is
within 3 % of `u/k` at 20 h and within 1 % thereafter.** So haemoglobin is not
relaxing toward anything. It is a pointwise readout:

    Hb(t) = delivery(t) / k_lysis(t)

**There is no relaxation for a damping constant to govern.** A plateau in Hb
happens if and only if `u(t)/k(t)` is itself flat, i.e. if the lysis clock
grows exactly as fast as delivery. Dd2's observed plateau already *means* that
its lysis tracks its delivery — which is precisely what Model 19's 2/3 exponent
supplies (2.65× rise against the 2.66× required under the SEM-weighted `B`
adopted 2026-12-23; 2.41× against 2.29× before it), and why Dd2 scores 18.2.

### Damping has the wrong sign

Damping only ever makes `k` fall, so it makes `u/k` rise *faster*. Scanning the
damping strength freely and independently per strain (Model 20's chassis with
the measured PfCRT tie cut, `K_i` over 3e-6 … 1e-1, capacity 1 … 100) produces
an accelerating curve at every setting, never a plateau:

| strain | cap | K_i | χ² | Hb 20/28/36/44 h |
|---|---|---|---|---|
| Dd2 | 1 | 1e-1 | 36.8 | 1.33 / 1.58 / 1.84 / **4.11** |
| Dd2 | 30 | 3e-5 | 214.6 | 0.19 / 0.41 / 1.22 / **6.21** |
| NF54 | 10 | 1e-4 | 99.9 | 0.24 / 0.35 / 0.60 / 1.45 |

Dd2's best damped fit (36.8) is worse than undamped Model 19 (18.4), and its
44 h point runs away to 4.11 fg against 1.98 measured.

Saturable (Michaelis–Menten) lysis was tested in the same breath, on the same
reasoning — `flux = Vmax(t)·H/(K+H)`, which reduces exactly to Model 19 as
`K → ∞`. Both strains drive `K` to infinity; every finite value is worse
(Dd2 best 27.8, NF54 best 115.3, both at the no-saturation limit). Saturation
is positive feedback on the pool, not damping.

### What the data actually demands: opposite trends

Taking delivery as the measured inventory derivative and dividing by measured
haemoglobin — no model at all — gives the required lysis trend:

| | required `k`, relative |
|---|---|
| **Dd2** 28 → 44 h | 0.096 → 0.634, **rises ~6.6×** |
| **NF54** 30 → 44 h | 2.797 → 0.802, **falls ~3.5×** |

**The two strains require opposite lysis trends over the second half of the
cycle.** No single-signed mechanism — damping included — can supply both. This
is the structural reason Model 20's trade-off table has no shared setting, and
it is a property of the measurement, not of the chassis.

### The tension this exposes with Garnie's own interpretation

Garnie attributes the strain difference to PfCRT: "these differing observations
support the observations that PfCRT mutations in Dd2 parasites affect
hemoglobin processing relative to wild-type parasites", via impaired peptide
export in mutant PfCRT (Shafik 2020). But that mechanism damps lysis in **Dd2**,
and Dd2 is the strain whose lysis must *rise*. The peptide story predicts the
wrong strain. It explains the Hb **level** (Dd2 higher, 6.8× lower lytic
capacity) and gets the **trend** backwards — which is exactly how Model 20
behaves: NF54's Hb improves 3.1× and Dd2's degrades 30×.

## R15 — Seeding "iron already processed" and letting the model partition it

**The idea, and it is the right one.** The ladder seeds `init = [0, 0, 0, 0.36]`:
Hz at ~20.1 fg, every other pool empty. That seed was chosen because it was what
made the Hz curve come out right. The better formulation is to say that at t₀
the parasite has already processed **P fg of iron**, and let the model decide how
P is partitioned — the intermediates relaxing to their quasi-steady values at the
t₀ delivery rate, and Hz, the only terminal pool, taking the remainder.

That reformulation is sound, non-circular and was implemented and measured.
**It changes essentially nothing**, and the reason it cannot is worth recording.

### The seed has exactly one degree of freedom, and it is Hz

Relaxing the five non-terminal pools at t₀ (16 h), at each strain's own delivery
rate and lumen volume:

| pool | Dd2 (fg) | NF54 (fg) |
|---|---|---|
| `conc_hb_htv` | 0.1516 | 0.0434 |
| `conc_hb_dv` | ~0 | ~0 |
| `conc_fe2pp` | 0.0001 | 0.0001 |
| `conc_fe3pp_aq` | 0.0562 | 0.1245 |
| `conc_fe3pp_lip` | 0.3640 | 0.8090 |
| **total intermediates** | **0.572** | **0.977** |

So Hz takes **95–97 % of P whatever P is**. And because the intermediates relax
on a timescale of minutes against a 4 h gap to the first measurement, seeding them
at quasi-steady rather than at zero is invisible by the time anything is scored:

| | current seed | derived P | back-derived P |
|---|---|---|---|
| Dd2 Hb z at 20 h | −2.4 | −2.4 | −2.4 |
| NF54 Hm z at 24 h | −3.3 | −3.3 | −3.3 |

Nothing moves by more than 0.1 σ. **Hz is the only pool in which a seed
survives**, which is precisely why seeding Hz was what fixed the Hz curve. The
intermediates cannot be seeded in any meaningful sense: the rate laws overwrite
them before the first datapoint.

### The Dd2 seed is independently confirmed

Back-deriving P as (measured total DV Fe at the first age) − (the model's own
calibrated delivery over 16 → 20 h):

| | measured total | delivery 16→20 h | **P(16 h)** |
|---|---|---|---|
| Dd2 | 25.74 fg | 5.33 | **20.41** |
| NF54 | 30.84 fg | 6.30 | **24.54** |

Dd2's 20.41 fg lands within **1.5 %** of the 20.10 fg that was set by eye. That
is an independent confirmation by a different route, and it is the one positive
result here.

### Scored, fairly, on ages 2…n

A point used as an initial condition cannot also be scored, so the comparison
excludes the first age:

| seed | Dd2 χ² | NF54 χ² |
|---|---|---|
| current `[0,0,0,0.36]` | **20.5** | **81.0** |
| derived, P = 20.1 | **20.5** | **81.0** |
| derived, back-derived P | 20.7 | 126.6 |
| start the clock at the first measurement | 20.5 | 125.9 |

Dd2 is wholly insensitive. NF54 **rejects both its own back-derived P and its own
measured 20 h state** — and the two agree with each other, which is the tell.

### Why NF54 rejects its own measured starting state

Its measured Hz is biphasic:

```
NF54 d(Hz)/dt :  1.30  1.19 | 4.47  5.83  3.46  3.91   fg/h
                 20–28 h    | 28–44 h
```

Nearly flat to 28 h, then a ~4× acceleration — Garnie's own reported digestion
rates say the same (1.3, 5.1, 1.7 fg/h). Under smooth exponential delivery the
model's early Hz already climbs too fast against that plateau, so a head start
makes it worse. NF54's defect is a **delivery-shape** problem, not an initial
condition. See R16.

### What is retained

The reformulation is kept as the documented **initial-condition protocol**,
because it removes a real internal inconsistency — 20 fg of crystal with every
intermediate at zero describes a cell that has processed 20 fg of iron while
holding none of it in transit — and because it reduces the seed to one traceable
scalar instead of a per-pool guess. It is **not** a rung: it is fit-neutral
(Dd2 27.6 → 27.4, NF54 89.4 → 89.2) and would churn every published table for
~0.2 χ².

*(Those four numbers, and every score in R15 and R16 below, were measured on the
log-unweighted transport calibration, and with NF54's Fe budget at the old
124.68 fg rather than mean + 3.5 SD = 129.29 fg, both in force before 2026-12-23. The reweighting
moved the Model 21 baseline to Dd2 30.8 / NF54 77.0. These sections were not
re-run: the comparisons are internally consistent, the differences they turn on
are far larger than the recalibration, and none of their conclusions depends on
the absolute level. Do not mix a number from here with one from the current
scorecard.)*

**The transferable conclusion:** the one-sided early residuals (11 of 12 negative
across both strains) are **not** a seed artefact. They are a rate defect, and no
choice of initial condition addresses them.

## R16 — Biphasic delivery: demanded by the inventory, refuted by the standing pools

**Hypothesis.** Garnie reports digestion rates in two phases (Dd2 0.9 then
4.8 fg/h; NF54 1.3, 5.1, 1.7 fg/h), and the repo already carries a cited
breakpoint, `F_EXP_BREAK_AGE_H = 29.0` from Garnie Fig. 5B. If delivery is
genuinely biphasic, the single exponential `A·B·exp(B·t)` is the wrong shape.

### The cumulative inventory does support it

Cumulative delivered Fe equals measured total DV Fe, so the delivery law can be
fitted directly to the data. Fitting a two-phase form with the break **free**:

| | 1-phase χ² (k=2) | 2-phase χ² | best break |
|---|---|---|---|
| Dd2 (n=9) | 6.80 | 3.63 | 29.0 h |
| NF54 (n=7) | 8.16 | 4.64 | 28.0 h |

Both strains prefer a break, in the same window, independently.

### But the break is NOT sharply located

Profiling χ² against the breakpoint, Δχ² < 1 spans **27–31 h (Dd2)** and
**25–28 h (NF54)**; the entire 22–40 h range spans only Δχ² ≈ 3. The data say
"something changes somewhere in 25–31 h" and no more. Fixing the break at any
single hour, 29 h included, asserts more than the measurement supports — and a
*fitted* break is a parameter two strains of 7–9 points cannot afford (AICc rises
from 12.80 to 21.63 on Dd2 with the break free).

This favours a **smooth** transition over a knife edge, and Elliott 2008's cited
cytostome maturation window (24–30 h, already in `helpers.elliott_cytostome_maturity`)
coincides with the plateau. The gated form

    dT/dt = A·B·exp(B·t) · [ f₀ + (1 − f₀)·g(t) ],   g = Elliott smoothstep

has no fitted knot and fits the inventory better than one phase at equal
parameter count, **with B shared between strains**:

| | A | f₀ | P(16 h) | χ² (k=3) |
|---|---|---|---|---|
| Dd2 | 7.893 | 0.329 | 27.63 | 4.32 |
| NF54 | 10.072 | 0.473 | 27.92 | 3.92 |

**B unifies** — one shared 1.0120e-3 /min against separately fitted 9.1457e-4 and
1.0175e-3 — and the derived seeds land on top of each other, where single-phase
delivery gave divergent ones (18.8 vs 21.1 fg).

**But the uncertainties forbid reading that as unification:**

| | A | f₀ | P (fg) |
|---|---|---|---|
| Dd2 | 7.893 ± 0.943 | 0.329 ± **0.386** | 27.63 ± **6.00** |
| NF54 | 10.072 ± 0.870 | 0.473 ± 0.216 | 27.92 ± **3.82** |

P is pinned to only ±22 % (Dd2) and ±14 % (NF54), because the first-age total is
dominated by its Hz error bar (±4.51 and ±2.88 fg). The two seeds agreeing to
1.011 is agreement *within error* — consistent with a shared P, not evidence of
one. Worse, **Dd2's f₀ is consistent with both 0 and 1**: Dd2's own inventory does
not establish that its delivery is biphasic. Only NF54's does (f₀ = 0.473 ± 0.216,
excluding 1 at ~2.4 σ), which is the same asymmetry the measured Hz rates show.

### And the standing pools refute it

Run through the Model 21 chassis, with the lysis capacity refitted (it must be:
Hb is quasi-steady at delivery/`k_release`, so it cannot be held fixed while
delivery changes):

All rows on the pre-2026-12-23 calibration (see the note in R15):

| | Dd2 χ² | Hb/Hm/Hz | NF54 χ² | Hb/Hm/Hz |
|---|---|---|---|---|
| Model 21 | **27.6** | 1.85 / 0.52 / 0.70 | **89.4** | 2.60 / 9.15 / 1.02 |
| hard break, best cap | 109.3 | 7.88 / 3.78 / **0.48** | 163.5 | 3.99 / 18.29 / 1.08 |
| Elliott-gated, best cap | 148.4 | 10.17 / 5.89 / **0.44** | 195.6 | 3.80 / 23.33 / **0.81** |

**Hz improves and Hb collapses.** The delivery shape is right for the cumulative
curve — Hz χ²_red falls 0.70 → 0.44 on Dd2 and 1.02 → 0.81 on NF54 — and wrong for
the standing pools. Dd2 assay Hb at 20 h:

| age | measured | Model 21 | gated |
|---|---|---|---|
| 20 h | 1.22 ± 0.22 | 0.70 | **0.25** |
| 23 h | 1.44 ± 0.20 | 1.19 | 0.43 |
| 26 h | 2.11 ± 0.24 | 1.64 | 0.77 |

Biphasic delivery cuts Dd2's early rate to 0.53 fg/h, and a standing pool of
1.22 fg cannot be fed by it at any lysis capacity: raising the capacity to hold
Hb up wrecks the late points, lowering it wrecks Hz.

### Objection: the clock depends on B, so it must change too

A fair objection to the table above is that it is an **incoherent** test. Model 19's
clock is `exp(2/3 · B · (t − t_ref))` — the lysis exponent *is* the delivery
exponent, by the surface-to-volume argument. Changing delivery while holding the
clock fixed therefore tests a chimera. (Model 21's clock is volume-based and does
not read B at all, so on that chassis the clock never saw the change.)

The coherent statement: the parasite is built from what it ingests, so cumulative
delivered Fe `T(t)` is itself the growth proxy — delivery is `dT/dt` and lysis
area is `T(t)^(2/3)`. One curve drives both, and it reduces **exactly** to Model 19
when delivery is a single exponential. Tested on the Model 19 chassis, capacity
refitted:

| | Dd2 χ² | Hb/Hm/Hz | NF54 χ² | Hb/Hm/Hz |
|---|---|---|---|---|
| Model 19 baseline | **18.4** | 0.73 / 0.54 / 0.78 | **108.6** | 5.76 / 8.74 / 1.02 |
| gated delivery + `T^(2/3)` clock | 117.8 | 7.21 / 5.46 / **0.42** | 221.8 | 6.89 / 24.00 / **0.78** |

Same verdict, same signature: Hz improves, Hb and Hm collapse. Making the clock
biphasic alongside delivery does **not** rescue it, because both the growth clock
(`T^(2/3)`, rising 2.42× over 20–44 h) and the volume clock (2.76×) are far short
of what is needed.

### The constraint this establishes

The cumulative inventory (90 % Hz) wants **low early delivery with a late
acceleration**; the standing Hb and Hm pools at 20 h want **high early delivery**.
Both cannot hold while standing pool = delivery / clearance — *unless clearance is
also small early*. Model 21's clock is the opposite: `k ∝ V_DV^(−1/3)` is
**fastest when the vacuole is smallest**, i.e. at 16–20 h (0.0316 /min at 20 h,
falling to a minimum of 0.0182 at 32 h).

The requirement is quantitative. Standing Hb is quasi-steady at delivery/`k`, so

    required clock rise = (delivery rise) / (measured Hb rise)

Over Dd2's 20 → 44 h the gated law rises 0.53 → 6.93 fg/h (**13.1×**) while
measured assay Hb rises 1.22 → 1.98 fg (**1.62×**), so `k` must rise **8.1×**.
Available clocks:

| clock | rise, 20 → 44 h |
|---|---|
| required by biphasic delivery | **8.1×** |
| `T(t)^(2/3)` growth (this rung) | 2.42× |
| `V_DV^(−1/3)` (Model 21) | 1.64× |
| `exp(2/3·B·t)` (Model 19) | 2.65× |

(The Model 21 entry read 2.76× in the first version of this page. That is its
rise over **28 → 44 h**, not the 20 → 44 h window the rest of the table and the
8.1× requirement use; over 20 → 44 h it is 1.64×, because Dd2's lumen is still
small at 20 h. The Model 19 entry is 2.65× under the SEM-weighted `B` adopted
2026-12-23, 2.41× before.)

Every clock in the ladder sits at 1.6–2.7×, a factor of 3 or more short. That is the
whole of the failure, and it is why refitting the capacity cannot fix it: capacity
sets the *level* of `k`, not its *trend*.

So biphasic delivery is not refuted as biology — it is refuted *in combination with
every clock this ladder has*. Adopting it requires a clock rising ~8× across the
scored window, which is a second mechanistic change and belongs in its own rung.
Before spending one, note that Dd2's f₀ = 0.329 ± 0.386 does not establish that Dd2
is biphasic at all; on present evidence this is an **NF54** hypothesis, and the
cheaper test is whether a steeper clock alone helps NF54 under the existing
single-phase delivery.

### Settled on NF54 as baseline: the statistics choose ONE phase

R16 above tested biphasic delivery on the Dd2-developed chassis. The question was
then put properly: **make NF54 the baseline, fit transport with one and two phases,
and let model selection decide.** NF54 is the better baseline on two counts — its
measured Hz is monotonic where **Dd2's falls 6.67 fg between 23 and 26 h (0.86 σ),
which is impossible for a terminal crystal pool** — and its early error bars are
tighter (Hz SEM ±2.88 vs ±4.51 fg at the first age).

Cumulative transport `T(t)` **is** the measured total DV Fe: every iron atom in the
DV arrived by transport and none leaves. So this is a calibration against a direct
measurement, not a model fit. Every candidate carries a free seed so the phase
question is isolated from the seed question.

**Unconstrained fits are not identifiable.** At n = 7 the 4- and 5-parameter laws
return degenerate parameters — the gated form drives A to its bound (300 ± 1241),
and the hard break gives A = 0.013 ± 0.028 with a best break at 34.5 h, nowhere
near Garnie's 29 h. AICc is also unusable at this size: its small-sample term is
**+20** when k = 4, n = 7, so it rejects any extra parameter by construction while
BIC accepts it. Those two criteria disagreeing is an artefact of n, not evidence.

Constraining B to NF54's own independently fitted exponent makes `f₀` the only
extra parameter, so both models are k = 3 and every criterion reduces to χ²:

| | χ² | AICc | BIC | f₀ |
|---|---|---|---|---|
| 1-phase | 7.27 | 21.27 | 13.11 | — |
| 2-phase gated | **4.26** | **18.26** | **10.10** | 0.506 ± 0.224 |

All three now agree on two phases, and a parametric bootstrap — 2000 simulations
under the one-phase null, because the asymptotic LRT is unsafe at n = 7 — gives
**p = 0.013**.

**And it is one datapoint.** Leave-one-out:

| dropped | 20 h | 24 h | **28 h** | 32 h | 36 h | 40 h | 44 h |
|---|---|---|---|---|---|---|---|
| Δχ² | 2.15 | 2.97 | **0.06** | 2.33 | 2.65 | 2.80 | 2.86 |

Removing the 28 h point collapses the entire two-phase signal; removing any other
point leaves it untouched. That point carries the smallest SEM in the series
(±2.0 fg) and therefore dominates the weighted fit. A mechanism cannot be added on
the strength of one of seven observations (AGENTS.md rule 1).

**Dd2 shows no phase signal at all:** Δχ² = 0.769, f₀ = 0.285 ± 0.361 — consistent
with both 0 and 1 — and no single point drives it. So carrying the single-phase law
over to Dd2 is not a simplification imposed for convenience; it is what Dd2's own
inventory says.

**Verdict: transport is a single exponential in both strains.** On NF54's own
inventory that law gives χ²_red = 1.63 (p = 0.148) — no evidence of
misspecification. The structural form already in the ladder is correct.

### What this rules out, and where it redirects

Transport was the natural suspect because it feeds everything downstream. It is
not the problem: it is adequately specified, and the one apparent improvement
rests on a single point. NF54's remaining error is **77 % free haem**
(χ²_red ≈ 8.4–9.2) and that is downstream chemistry — the aqueous/lipid partition
and crystallisation that set the standing Hm pool — not delivery.

One genuine calibration defect did surface. The committed constants come from an
**unweighted least-squares fit on log T** (the docstring in `models/nf54.py` says
so, and they reproduce exactly), which discards the measured SEMs even though they
vary 6.6× across the series (2.0 → 13.2 fg). Refitting on linear T weighted by
those SEMs improves the transport fit itself by 22–26 %:

| | committed (log, unweighted) | SEM-weighted | transport χ² |
|---|---|---|---|
| Dd2 | A 9.0257, B 9.145697e-4 | A 7.0746, B 1.016546e-3 | 9.17 → **6.80** |
| NF54 | A 8.5753, B 1.017497e-3 | A 7.5721, B 1.068620e-3 | 10.43 → **8.16** |

**ADOPTED 2026-12-23.** Downstream it helps NF54 and costs Dd2, roughly
cancelling on the pair:

| Model 21 | Dd2 χ² | NF54 χ² | joint |
|---|---|---|---|
| log-unweighted (old) | 27.6 | 89.4 | 117.0 |
| SEM-weighted (now) | 30.8 | **88.6** | 119.4 |

NF54's free haem improves 9.15 → 8.36 and its Hb worsens 2.60 → 3.30; Dd2's Hb
worsens 1.85 → 2.17. It is adopted as the statistically correct calibration of a
directly measured quantity, **not** for what it does to the score. **A transport law must be judged against the transport
measurement; tuning it by downstream χ² would be fitting the wrong quantity.**

## R17 — `s_PM(t)` as NF54's lysis clock, and what the strains actually require

Garnie's Fig. 3 plasmepsin blot is **NF54 material** (lanes NF 1–4), so if any
strain should be clocked by it, NF54 is the one. Models 6–17 used `s_PM(t)` in
the lysis clock; Model 18 removed it. Putting it back, on the Model 21 chassis,
with the single lysis constant rescanned:

| NF54 clock | best χ² | Hb / Hm / Hz |
|---|---|---|
| `(V_ref/V_DV)^(1/3)` — Model 21 | **77.0** | 2.45 / 7.55 / 1.00 |
| `s_PM(t)` | 110.3 | 7.56 / 7.21 / 0.99 |

**Rejected.** And the reason was predictable before the run, which is the useful
part.

### What each strain requires, from the measurement alone

Standing Hb is quasi-steady at delivery/`k`, so `k_required(t) = delivery(t) /
Hb_measured(t)` — no model involved:

| rise, 20 → 44 h | **required** | `V_DV^(−1/3)` (M21) | `exp(⅔·B·t)` (M19) | `s_PM(t)` |
|---|---|---|---|---|
| **Dd2** | **2.66×** | 1.64× (with a *dip* at 32 h) | **2.65×** ✓ | 2.48× |
| **NF54** | **0.95× — flat** | 0.50× | 2.79× | 2.48× |

Three things follow, and they frame every remaining lysis question:

1. **Dd2 is solved.** Model 19's geometric ⅔ delivers 2.65× against 2.66×
   required — 0.4 %. Nothing needs to change there, and anything that flattens
   Dd2's clock will damage it.
2. **NF54 needs a FLAT clock.** Every law in the ladder rises. `s_PM` rises
   2.48× and so cannot help, whatever constant it is scaled by; the scan
   confirms it, bottoming out at 110.3.
3. **Model 21's volume clock also dips at 32 h**, where Dd2's lumen peaks. The
   measurement shows no such dip, and that dip is the origin of Dd2's
   mid-cycle Hb overshoot (measured/model falls to 0.67 at 35 h).

So the open problem is sharper than "the strains differ": **Dd2 requires a
2.66× rise and NF54 requires none**, and no single-signed law supplies both.

## R18 — Peptide backup explains the lysis LEVEL, but only half of it

PfCRT in Dd2 is a transport-impaired isoform, so Hb-derived peptides back up in
its vacuole; Garnie invokes exactly this for Dd2's larger DV. If peptides also
retard inner-vesicle lysis, Dd2 should hold **more** standing haemoglobin — and
it does, roughly 3.3× NF54's share. The model agrees without being asked: its
fitted lysis constants are 0.0277 /min (Dd2) against 0.1560 /min (NF54), i.e.
**NF54 lyses 5.62× faster**, which is Dd2 being inhibited.

That is a genuine mechanistic candidate for `K_LYSIS_REF_PER_MIN`, the model's
one unexplained strain knob. **It is bounded, and the bound is too small.**

Shafik 2020 Fig. 4a (source data, n = 5) measures the Dd2 isoform at
**40.5 ± 0.8 %** of PfCRT-3D7. If the peptide pool is quasi-steady — production
balanced by PfCRT export — and below `Km`, then `[P] ∝ 1/activity`, so Dd2's
pool sits at 1/0.405 = **2.47×** NF54's. With lysis inhibited as
`1/(1 + [P]/K_i)`, the achievable rate ratio is

| `[P]_NF54 / K_i` | 0.1 | 1 | 5 | 20 | 100 | → ∞ |
|---|---|---|---|---|---|---|
| lysis ratio | 1.13 | 1.74 | 2.22 | 2.40 | 2.46 | **2.47** |

The ratio **saturates at the transport ratio itself, 2.47×**, no matter how
strong the inhibition. The model needs 5.62×.

**So peptide backup can account for at most 2.47× — about half the strain
difference in log terms — leaving a residual 2.28× unexplained.** It is a real
contributor to the *level*, not a complete account of it, and it should not be
asked to carry the whole knob.

### Why it must not be made time-varying (this is Model 20's error)

Model 20 inhibits lysis with a peptide pool that **never saturates**: it grows
12.5× (Dd2) and 98.5× (NF54) over 20–44 h. A growing inhibition *flattens* the
clock. Against the table in R17 that is exactly right for NF54, which needs
flat, and exactly wrong for Dd2, which needs 2.66× of rise — which is the whole
of Model 20's record (NF54 Hb 2.18, Dd2 Hb 39.54).

Worse, it is backwards biologically: the strain with the peptide backup is
**Dd2**, and Dd2 is the strain that must not be flattened.

The resolution is that a **quasi-steady** peptide pool contributes a constant
per-strain factor and no time trend — which is what the measured 2.47× bound
describes, and what `K_LYSIS_REF_PER_MIN` already encodes. Model 20's pool is
not quasi-steady only because `VMAX_CRT` was fitted small; Shafik normalised
PfCRT expression rather than counting it, so no absolute turnover is available
to decide the regime from the literature.

## F1 — A non-turning-over haemoglobin RESERVOIR in Dd2 (a positive result)

Not a rejected hypothesis: a finding, recorded here because it reframes R14,
R17 and R18 at once. It came from asking what could make a seed *persist*.

A seed survives only if its pool is **not** in fast quasi-steady state. Every
intermediate in the ladder relaxes in minutes, which is why seeding them does
nothing (R15). So if any measured pool holds material that does not turn over,
it must be visible as a component that does **not scale with delivery**.

Testing that directly, with no model — fitting the measured series to
`X(t) = R + c · delivery(t)`, where `delivery` is each strain's own calibrated
`A·B·exp(B·t)`:

| | R (fg Fe) | significance | flux `c` (h) | χ² pure flux → +R |
|---|---|---|---|---|
| **Dd2 Hb** | **+1.253 ± 0.229** | **+5.5 σ** | 0.151 | 36.9 → **7.0** |
| Dd2 Hm | +0.119 ± 0.283 | +0.4 σ | 0.893 | 3.6 → 3.4 |
| NF54 Hb | −0.389 ± 0.123 | −3.2 σ | 0.234 | 24.5 → 14.6 |
| NF54 Hm | +0.459 ± 0.324 | +1.4 σ | 1.107 | 4.4 → 2.4 |

**Exactly one pool has a reservoir: Dd2's haemoglobin, at 1.25 fg, 5.5 σ from
zero.** NF54's is zero or negative. Neither strain's free haem has one — both
are pure flux, with a residence time near one hour (0.893 h Dd2, 1.107 h NF54,
only 1.24× apart, i.e. free haem is nearly unified already).

*(Model 22 later acts on exactly this 1.24×, calibrating the lipid-partitioning
capacity per strain and taking NF54's free haem from χ²_red 7.55 to 0.75. The
two readings are consistent — the gap is small in ratio and large in χ² because
NF54's Hm error bars are tight — but do not quote "nearly unified already" and
Model 22's strain difference as if they were independent findings. They are the
same number. Its significance, once the delivery calibration is propagated, is
1.4 σ.)*

### It explains the clock requirement, which is otherwise unexplainable

R17 showed Dd2 requires `k` to rise 2.66× while NF54 requires flat, and that no
single-signed law supplies both. But `k_required = delivery/Hb_measured`, so if
Hb = R + c·delivery then

    k_apparent = d / (R + c·d)

which **rises** when R > 0 (from `d/R` toward the asymptote `1/c`) and is
**exactly flat** when R = 0. For Dd2, d runs 1.46 → 6.32 fg/h, giving an
apparent rise of **2.89×** against the 2.66× required. For NF54, R = 0 gives
**flat**, as required.

**So the "opposite trends" are an artefact of modelling a reservoir-plus-flux
pool as pure flux.** The strains do not need different clocks. R14's conclusion
that no single-signed mechanism supplies both trends stands, but its premise —
that both pools are pure flux — is what fails.

### It also shrinks the unexplained strain knob

Fitting the flux parts alone gives `c` = 0.151 (Dd2) against 0.234 (NF54), a
lysis difference of **1.55×**, where treating both as pure flux demands
**5.62×** (`K_LYSIS_REF_PER_MIN`). The reservoir absorbs a factor of 3.6.

That matters for R18: the residual 1.55× sits **comfortably inside the 2.47×
ceiling** that Shafik's measured PfCRT transport ratio imposes on peptide
backup, where 5.62× did not. Reservoir plus peptide backup can therefore
account for the whole strain difference; neither can alone.

### What the reservoir physically is

Its volume is already in the repository as an anomaly. 1.253 fg Fe is 362 fg of
haemoglobin, which at RBC cytosol density is **1.06 fL of ingested cytosol**.
And at 44 h:

| Dd2, 44 h | fL |
|---|---|
| aqueous lumen (pHrodo) | 0.153 |
| haemozoin crystal (ρ ≈ 1.3) | 0.829 |
| **Hb needs** | **1.68** |

**1.53 fL of Dd2's haemoglobin cannot be in the pHrodo lumen at all.** This is
the unseen vesicle volume `AGENTS.md` already records as the resolution of the
Dd2 volume check. The reservoir is a measurement of it: haemoglobin inside the
DV envelope, outside the aqueous lumen, not turning over — i.e. cargo in
vesicles that have entered the vacuole but are not being lysed.

### Built and tested — and it does NOT earn a rung

The description implies a specific model: a **constant** lysis rate (no volume
term, no exponential) plus an inert reservoir, since `k_apparent` only needs to
*look* like it rises. Prototyped on the Model 21 chassis, scanning both:

| | Dd2 | NF54 | joint |
|---|---|---|---|
| Model 19 — rising clock `exp(⅔Bt)`, no reservoir | **18.2** | 97.5 | 115.7 |
| Model 21 — volume clock, no reservoir | 30.8 | **77.0** | 107.8 |
| F1 — constant clock + reservoir | 20.9 (R = 1.0) | 83.4 (R = 0) | **104.3** |

Best joint, but by 3.5 χ² over Model 21 **at one extra parameter**, which AICc
roughly cancels. And on Dd2 alone the rising clock still wins, 18.2 against
20.9. So the reservoir is a *viable alternative description, not a better one*.

### The literature contradicts it, and the bookkeeping is awkward

Milani, Schneider & Taraschi 2015 (*Eukaryot Cell* 14:415,
`data/milani-et-al-2015-...pdf`) reconstructed this pathway in 3D and state the
fate of the vesicle explicitly:

> "The HCv then fuses its outer membrane with the DV, likely using parasite
> SNARE proteins, resulting in the delivery of a single-membrane HCv to the DV.
> **Once inside the DV, the single-membrane HCv is digested in the acidic
> environment of the DV by resident lipases and proteases.**"

No persistent, non-digesting vesicle population is described anywhere in that
work. So F1 has **no literature support as a physical pool**.

The bookkeeping compounds this. A reservoir that stays constant **cannot be fed
by delivery** — any fixed fraction of uptake would accumulate with *cumulative*
delivery, reaching tens of fg, not 1.25. To remain at 1.25 fg it must be seeded
once before 16 h and then survive 28 h untouched in an acidic, protease- and
lipase-rich compartment. That is precisely what Milani says does not happen.

### What survives: the observation, not the mechanism

The measurement stands on its own and any model must reproduce it:

- **Dd2's haemoglobin is nearly constant** (1.2 → 2.0 fg, 1.62×) while its
  delivery rises 4.33×.
- **NF54's tracks delivery** (0.32 → 1.59 fg, 4.97×, against 4.66×).

A single first-order queue cannot do the first: with one rate, the standing
pool is `delivery/k` and must scale with delivery. So **either `k` rises in Dd2
(Models 19/21) or part of the pool is out of the queue (F1)** — and on Dd2
alone the two are degenerate, with the rising clock currently ahead. What
remains unexplained is why the same law should rise in one strain and not the
other, which is R17's open problem.

### Caveats on the fit itself

- `R` is inferred from 9 points with a 2-parameter fit; 5.5 σ is strong but the
  functional form (`R` strictly constant) is an assumption, not a measurement.
  A slowly-growing reservoir would fit nearly as well.
- A single shared `k` with `R_Dd2` free and `R_NF54 = 0` gives χ² = 31.86 on 16
  points (χ²_red ≈ 2.3): much better than 5.62× separate clocks implies, but it
  under-predicts NF54 late (z = −2.5, −2.8 at 36 and 40 h). The strains are
  **closer** than the ladder currently says, not identical.
- NF54's R is *negative* at −3.2 σ, which is unphysical and means its Hb rises
  faster than linearly in delivery. Something is still missing at NF54's early
  ages, where the model is worst.

## R19 — Peptide retardation on the measured-volume chassis: redundant, not wrong

Model 20 put PfCRT peptide inhibition on **Model 19's** exponential clock and
rescued NF54 (110.6 → 79.8) while destroying Dd2. Rebuilt here on **Model 21's**
measured-volume clock, with the lysis rate left free per strain:

| Ki (M) | Dd2 χ² (Hb) | NF54 χ² (Hb) |
|---|---|---|
| 2e-3 | 341.4 (36.34) | **76.1 (2.19)** |
| 1e-1 | 133.7 (13.37) | 77.0 (2.45) |
| 1e+2 | 30.9 (2.19) | 77.0 (2.45) |
| **1e+6 (no inhibition)** | **30.8 (2.17)** | **77.0 (2.45)** |

With the rate also refit, NF54's best is 75.5 — a gain of **1.5 χ²** — and
**Dd2 drives Ki to infinity, i.e. switches the mechanism off entirely.**

**Rejected as redundant.** Two fitted parameters (`KI_PEP_M`, `VMAX_CRT`) buy
1.5 χ² on one strain and must be disabled on the other.

### Why Model 20 looked so much better

Model 20's NF54 gain was never really about peptides. It was about **flattening
NF54's clock**, which `exp(⅔·B·t)` had rising 2.79× when the data requires 0.95×
(R17). Peptide inhibition can only fall, so it supplied the flattening.

Model 21 already supplies it, from the measurement: NF54's lumen *grows*
0.14 → 2.74 fL, and `k ∝ V^(−1/3)`, so filling the vacuole slows lysis. The two
mechanisms are **redundant**, and the volume one is measured where the peptide
one is fitted. Once the volume clock is in, peptides have nothing left to do.

### The shape asked for is already in the model

"NF54 fast then slow, Dd2 slow throughout" is Model 21's shipped clock:

| age | Dd2 t½ (min) | NF54 t½ (min) |
|---|---|---|
| 20 | 21.9 | **2.3** |
| 32 | 38.2 | 5.2 |
| 40 | 19.3 | **6.2** |
| 44 | 13.4 | 4.6 |

NF54 runs **2.69× faster at 20 h than at 40 h** — fast then slow — while Dd2
stays inside 0.018–0.052 min⁻¹ throughout. Both follow from each strain's own
measured lumen trajectory, with no fitted time dependence.

### What peptides are still good for

The division of labour this establishes:

- **SHAPE** — NF54's slowdown and Dd2's near-constancy — is accounted for by
  the measured DV volume, already in Model 21.
- **LEVEL** — the 5.62× ratio in `K_LYSIS_REF_PER_MIN` — is not, and remains the
  one unexplained strain knob. Peptide backup can supply at most **2.47×** of it
  (R18, bounded by Shafik's measured transport ratio).

So peptide retardation should be carried as a candidate account of the *level*,
where it is bounded and biologically right-signed in Dd2, and not as a time
course, where it is the wrong sign for Dd2 and redundant for NF54.

## R20 — Seeding the processed iron across species rather than all into Hz

Asked directly: seed the same 20.104 fg of already-processed iron at t₀ split
between Hb, free haem and Hz instead of all into Hz.

| Hb | Hm | Hz | Dd2 χ² | Dd2 Hb χ²_red | NF54 χ² | NF54 Hb χ²_red |
|---|---|---|---|---|---|---|
| 0 | 0 | 20.10 | 30.82 | **2.17** | 77.01 | **2.45** |
| 0 | 2.5 | 17.60 | 30.15 | **2.17** | 76.43 | **2.45** |
| 1 | 2.5 | 16.60 | 29.90 | **2.17** | 76.20 | **2.45** |
| 3 | 5 | 12.10 | 29.25 | **2.17** | 75.27 | **2.45** |

**The haemoglobin χ²_red does not move at all** — not in the third decimal —
across a seed range from 0 to 3 fg. The small total gain is entirely from
removing iron from Hz, whose curve was marginally high; it is not the seed doing
work in Hb or Hm.

This is R15 measured a second way and it closes the question: the rate laws
overwrite any Hb initial condition within ~30 min and any free-haem one within
~4 h, against a 4 h gap to the first scored age. **Only Hz, being terminal,
retains a seed.** A persistent non-zero Hb or Hm at t₀ cannot be imposed; it
would have to be produced by the rate laws, which is what F1 and R17 are about.

## R21 — Starting the model at 20 h, and why no initial condition can survive

Asked directly: start at 20 h seeded with the measured state, instead of at
16 h from zero. Scored on ages 2…n, since a point used as the initial
condition cannot also be scored:

| | start 16 h from zero | start 20 h from measurement |
|---|---|---|
| Dd2 | **23.12** | 23.25 |
| NF54 | **68.18** | 95.11 (Hz χ²_red 0.94 → 3.69) |

**No gain on Dd2, large loss on NF54**, and a scored point given up in both.

### Why — the initial condition is erased within one sampling interval

Tracking the difference between the two runs:

| Dd2, free haem | 20 h | 23 h | 26 h | 29 h |
|---|---|---|---|---|
| gap between the runs (fg) | 0.233 | 0.073 | **0.005** | 0.000 |

| NF54, free haem | 20 h | 24 h | 28 h | 32 h |
|---|---|---|---|---|
| gap between the runs (fg) | 1.021 | **0.027** | 0.001 | 0.000 |

By the **second** measured age the two trajectories are identical. NF54 is
worse only because seeding its measured 27.83 fg of Hz instead of 20.10 fg
raises the crystal curve, which then overshoots for the rest of the cycle.

### The underlying number, straight from the measurement

Residence time = pool / throughput, with no model involved:

| | τ at the first age | fraction of a seed surviving 4 h |
|---|---|---|
| Dd2 Hb | 0.83 h | 0.8 % |
| Dd2 Hm | 1.01 h | 1.9 % |
| NF54 Hb | **0.18 h** | **0.00 %** |
| NF54 Hm | 1.53 h | 7.4 % |

For a seed to still be half-present at the first scored age it would need
τ ≈ 4/ln2 = **5.8 h**, which is 4–30× longer than anything measured. **A
persistent non-zero Hb or Hm initial condition is excluded by the data, not
merely by our model.** This closes R15, R20 and this entry together: the
starting values are not the problem, and no choice of them — zero, measured, or
invented — can be.

### What the non-zero values at 20 h actually are

They are **steady-state levels**, set by production ÷ clearance *at that
moment*, not by history. So the only way to raise them is to change a rate, and
the measurement says exactly which:

| required τ (h) | 20 h | 44 h | model | verdict |
|---|---|---|---|---|
| **Dd2 free haem** | 1.01 | 0.92 | 0.85 → 1.00 | within scatter, ~1.1× short |
| **NF54 free haem** | **1.53** | 1.17 | 0.95 → 0.98 (flat) | **1.61× too short at 20 h, 1.19× at 44 h** |

So NF54's crystallisation is too fast, worst early, converging late — the
free-haem residence time must be longer **and declining**, where the model's is
constant. Dd2's is already right. That is the remaining defect, and it is a
rate-shape problem in the Fe(III) → haemozoin step, not an initial condition.

## R22 — The envelope-volume clock, and why Dd2's Hb hump is hard to remove

Model 21 deferred this rung explicitly: clock lysis on the **envelope**, aqueous
lumen plus haemozoin crystal, rather than on the lumen alone. The motivation is
the project's settled reading of the late "collapse" — the crystal displacing
water rather than the organelle shrinking — which implies the vesicles are never
concentrated the way `V_aq^(−1/3)` assumes.

Built, with the crystal volume taken from the model's own Hz at ρ = 1.3 g/cm³,
and the lysis constant rescanned per strain:

| clock | Dd2 χ² (Hb) | NF54 χ² (Hb) | joint |
|---|---|---|---|
| `V_aq^(−1/3)` — Model 22 | 30.8 (2.17) | **29.8 (2.45)** | **60.6** |
| `V_env^(−1/3)` | 42.2 (3.49) | 32.8 (2.89) | 75.0 |
| `V_env^(−1/3)` × growth | **20.4 (0.95)** | 51.3 (5.55) | 71.7 |
| `exp(⅔Bt)` growth only — Model 19 | **18.2 (0.71)** | 53.0 (5.78) | 71.2 |

**Rejected.** The envelope alone is worse on both strains; with the growth term
it is indistinguishable from the growth clock alone, so the envelope contributes
nothing of its own.

### What Dd2's haemoglobin residual actually is

Under Model 22 the error is a clean S-shape, not scatter:

| age | 20 | 23 | 26 | 29 | 32 | 35 | 38 | 41 | 44 |
|---|---|---|---|---|---|---|---|---|---|
| z | **−2.47** | −1.31 | −1.81 | **+1.65** | +1.12 | **+1.96** | +0.49 | +0.64 | +0.21 |

Too low to 26 h, too high 29–35 h, right thereafter. The model peaks at
**2.73 fg at 33.3 h** against a measured mean of 1.83 fg from 23 h onward.

The cause is exact: **Dd2's lumen peaks at 32 h (3.557 fL), so `k ∝ V^(−1/3)`
is at its minimum there** — lysis is slowest precisely when delivery is largest,
and the standing pool humps. The measurement shows no such hump.

Under the growth clock the same residual has **no systematic trend at all**
(+0.85, +0.41, −1.97, +0.66, −0.27, +0.48, +0.25, +0.50, +0.73), the one
outlier being the anomalously high 26 h point (2.11 ± 0.24, above both
neighbours).

### Why it cannot simply be fixed

Three candidate explanations were eliminated:

1. **A mis-calibrated lysis constant.** Both strains' constants are already at
   their optimum; ×0.9 and ×1.1 are worse for each (Dd2 34.6 / 31.7 against
   30.8; NF54 33.6 / 32.2 against 29.8).
2. **One bad datapoint.** Leave-one-out moves Dd2's Hb χ²_red from 2.17 to at
   best 1.68, and NF54's from 2.45 to 1.95. Both are systematic.
3. **The envelope volume**, above.

What remains is a genuine fork. **Dd2's haemoglobin requires a monotonic clock
and NF54's requires the volume clock**, and the two cannot be had together:

| | Dd2 Hb | NF54 Hb | joint | balance |
|---|---|---|---|---|
| volume clock (Model 22) | 2.17 | **2.45** | **60.6** | 30.8 vs 29.8 — even |
| growth clock (Model 19) | **0.71** | 5.78 | 71.2 | 18.2 vs 53.0 — lopsided |

NF54's residual under the growth clock is not scatter either: it is a *growing*
under-prediction (z = −1.79, −3.18, −3.97, −2.25 from 32 h), because the growth
clock rises 2.79× where NF54 requires 0.95×.

So the volume clock is kept, not because Dd2's curve is good — it visibly is
not — but because it is the only option that fits **both** strains comparably,
which is the project's stated target. Dd2's Hb hump is the price, and it is
recorded here rather than tuned away.

---

## F2 — The lipid compartment has the WRONG SIGN against the only experiment that perturbs lipid

Asad et al. 2021 (*BMC Biol* 19:159, `data/12915_2021_Article_1042.pdf`) is the
only study that removes digestive-vacuole-associated neutral lipid and then
measures haemozoin. It is therefore the only direct test of the lipid
compartment that Models 7–24 carry.

**What they measured.** Inducible knock-down of PfLPL1 (PF3D7_1476700), a
lysophospholipase, gave **~40 % less total haemozoin** in late trophozoites
(chloroquine positive control ~45 %), alongside reduced TAG in the
food-vacuole-associated neutral lipid body (NLB) and abnormal vacuole
morphology "without clearly developed hemozoin". Complementation with 30 µM
C16:0 + 45 µM C18:1 **fully restored haemozoin**; excess LPC did not. The
direction is unambiguous: **less neutral lipid, less haemozoin.**

**What the ladder predicts.** From Model 12a onward — so Models 12a, 16, 18, 19,
21, 22, 23, 24 — haemozoin forms from the **aqueous** pool,

    _hz_rate = k_hz · [Fe3]_aq

and `_d_fe3pp_lip = _exchange_rate + _dilution`, i.e. the lipid pool has **no
removal term at all**. It is a thermodynamic dead-end sink that *competes* with
crystallisation. (Models 7–11 did form Hz from the lipid pool; Model 12a moved
it to the aqueous phase on Kapishnikov's "crystallisation occurs in the aqueous
rather than lipid phase".)

Scaling `VOL_FRACT_LIP` down on the Model 22 chassis, Hz at 30 h:

| `f_lip` × | Dd2 Hz (fg) | Δ | NF54 Hz (fg) | Δ |
|---|---|---|---|---|
| 1.00 (baseline) | 40.900 | — | 46.742 | — |
| 0.75 | 41.359 | **+1.1 %** | 47.523 | **+1.7 %** |
| 0.50 | 41.825 | **+2.3 %** | 48.324 | **+3.4 %** |
| 0.25 | 42.300 | **+3.4 %** | 49.143 | **+5.1 %** |
| 0.10 | 42.589 | **+4.1 %** | 49.644 | **+6.2 %** |

Removing 90 % of the lipid **raises** haemozoin by 4–6 %. The measurement says
it should fall by ~40 %. This is not a magnitude disagreement that a constant
could absorb — **the sign is wrong**, so no value of `vol_fract_lip` or
`K_partition` reconciles the two.

**Why the model behaves this way.** Throughput is delivery-limited, not
crystallisation-limited. The lipid pool only buffers iron in transit, so
draining it returns that iron to the aqueous phase and slightly *speeds*
conversion. The model's lipid is **passive sequestration**; Asad's lipid is
**required for crystallisation** — which is also what the lipid-mediated
β-haematin literature (Egan; Pisciotta 2007; Kapishnikov 2012) says it is.

**The honest reading.** `vol_fract_lip` reproduces the measured free-haem levels
(NF54 7.55 → 0.75 fg, Model 22) and the per-strain φ difference is real in the
fit. But the compartment is **the wrong kind of lipid**: a sink where the
chemistry says catalyst/nucleator. Model 22's φ should not be presented as a
measured lipid volume fraction with mechanistic support until the sign is fixed.

**Caveat, stated and not load-bearing.** PfLPL1 knock-down also cut growth
60–80 %, so part of the 40 % could be sick parasites rather than lipid per se.
The authors argue against reduced Hb uptake ("no reports of involvement of
neutral lipids in haemoglobin uptake"). But the caveat cannot rescue the model:
the predicted sign is *positive*, so even a heavily confounded decrease is
irreconcilable.

**What this does NOT do.** It does not support Model 24's `k_release` clock.
Asad place PfLPL1 **outside** the vacuole — "a large vesicular lipid rich body
next to the food-vacuole", with no signal in the lumen — and explicitly do not
claim it degrades the haemoglobin transport vesicle membrane. See
`docs/models/model24.md`.
