# Rejected hypotheses — what the Garnie Dd2 data ruled out

Hypotheses that were built, scored and **rejected** on the way to
[Model 18](models/model18.md). They are recorded here rather than as rungs
because none of them survived: the ladder in `docs/models/` is the record of
what worked, and this file is the record of what did not, so neither is retried
by accident. Referenced as R1–R4.

**Full specification of the two surviving models:**
[`models/model18.md`](models/model18.md) — every term integrated, every constant's
provenance, and what is explicitly not established. Plots are the standard ones
from `python examples/run.py`: `examples/model18.png`, `examples/model18b.png`.

Delivery is Garnie-calibrated `A·B·exp(B·t)` throughout (A, B fitted to the
Dd2 cumulative DV Fe series — the uptake parameters the project explicitly
sanctions fitting).

## What the Garnie Dd2 data constrains, independent of any model

**1. The Hb column is a real, well-behaved measurement.** Scatter about a
smooth (quadratic) trend is **14.5 %** of the mean, *better* than Hm's 16.9 %
and worse than Hz's 4.0 %. Residuals of Hb and Hm are **not** anti-correlated
(r = +0.21), so the fraction-1/fraction-2 split is not trading off — these are
independent measurements, not a partition artifact. Mean Hb share of total Fe
is 3.81 ± 0.40 %, matching Garnie's published 3.5 ± 0.2 % for Dd2. **The Hb
column should not be down-weighted or dropped.**

**2. The required sink on the Hb pool, solved from the data.** With
`k(t) = (v_up − dHb/dt) / Hb` and Hb smoothed by a quadratic:

| age | 20 | 26 | 32 | 38 | 44 |
|---|---|---|---|---|---|
| k required (h⁻¹) | 1.09 | 1.18 | 1.45 | 1.92 | 2.70 |

a **2.48× rise** across the window. Regressed on candidate measured quantities:

| candidate | R² | predicted rise |
|---|---|---|
| Hz^(2/3) (crystal surface) | **0.980** | 2.62× |
| delivery `v_up` | 0.882 | 4.00× |
| age | 0.863 | 2.20× |
| Hz amount | 0.826 | 4.24× |
| **`s_PM` (plasmepsin blot)** | 0.781 | **2.48× — exact** |
| 1/V_DV | −2.469 | 4.42× |
| V_DV | −5.096 | 0.23× |

`s_PM` is the only candidate that reproduces the required rise exactly; its
lower R² comes entirely from the 23 % dip at 24 h, which is the one blot age
where the Figshare sheet dropped an outlier (n = 3 against n = 4 elsewhere).

**3. Hm rises ~4×, i.e. linearly with delivery.** This is the sharpest
constraint in the dataset and it kills two families of model (below).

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

### Model 18 — the non-crystalline haem pool as a layer on the crystal. ACCEPTED, narrowly.

`haem_kinetics/models/model18.py`, `surface.py`. The one change is the
reservoir that holds assayable free haem: out goes the Myburgh bulk-lipid
partition (`K_partition` = 398, `vol_fract_lip` = 0.016, so [lip]/[aq] = 6.5),
in comes a haem layer on the β-haematin crystal faces,

    n_ads = f_mono · n_Hz

imposed as `dn_ads/dt = f_mono · dn_Hz/dt` with the haem drawn from the aqueous
pool. The crystallisation rate law is untouched (`dn_Hz/dt = k_hz [Fe3]_aq V`),
per the standing conclusion. Chassis: Model 16.

**Scores.** On Model 16's chassis: χ² = 26.9, AICc 34.0 at k = 3 (A, B, f_mono)
against Model 17b's 32.8 / 39.8 at the same k — so the best-fitting model on
either family that uses no fitted dimensionless fraction. Hb/Hm/Hz χ²_red =
1.63 / 1.14 / 0.22, all three runs tests non-significant. Total Fe constant to
1e-4 fg, no negative species, `n_ads/n_Hz` constant to 1e-16 as designed, and
the seeded DV iron is partitioned out of the Hz seed so it is identical
(21.109 fg) to Models 17, 17b and Model 18b.

#### What is actually established

**One thing: the pool scales with crystal mass, not with the surface area of a
fixed number of growing crystals.** SEM-weighted least squares of
Hm = c·Hz^p through the origin, **all nine Garnie Dd2 ages**:

| p | 1 | 2/3 | 1/2 |
|---|---|---|---|
| χ² (8 dof) | **6.6** (c = 0.0642) | 28.2 | 50.4 |

So the habit is near-constant and the crystal *number* grows — continuous
nucleation through the trophozoite stage, which is what a mass-proportional
surface requires.

**And one more: the two reservoirs are separated by the plasmepsin blot dip.**
The lipid pool is proportional to instantaneous aqueous haem, i.e. to the
release flux; the surface pool to accumulated crystal. They differ only where
the flux is not smooth, and the only such feature is the 23 % dip in the Garnie
Fig. 3 blot at 24 h, which Model 16's release clock carries into the flux.
Optimum against optimum, **both amplitudes free**, at equal k = 3:

| chassis | bulk lipid | surface pool | gap |
|---|---|---|---|
| Model 16 (measured `s_PM` clock) | 40.65 (K = 450) | **27.15** (w = 90–92 nm) | **13.5** |
| Model 17b (fitted f = 0.5) | 23.46 (K ≈ 431) | 21.08 (w ≈ 93 nm) | 2.4 |

13.5 χ² over 27 points is resolvable; 2.4 is not. Model 17b's fitted `f` exists
precisely to damp that dip, so it removes the feature that discriminates — which
is why an earlier pass through this work, run on the 17b chassis, concluded the
reservoirs were degenerate and could not be told apart. They can, on the chassis
that keeps the measurement.

#### What is NOT established, and three claims withdrawn

The amplitude `f_mono` is **a single free parameter with no literature bracket**,
counted as one. It cannot be derived here: the coverage (haem per unit-cell
footprint) is an assumption that moves it by more than 2×, the choice of crystal
face moves it 21 %, and this project has no habit measurement it can defend.

Withdrawn, after an adversarial review checked the sources:

1. **The "published bracket" of 4.89–10.07 % does not exist.** Both endpoints
   misread the Kapishnikov SI. "20 crystals with dimensions 500x50x50 nm3" is a
   *hypothetical* inside an in-vitro rate conversion — "would grow by
   1600 nm3/s" — applying Olafson's growth rate for synthetic β-haematin in
   octanol; it is not a measurement, not a habit, and not about a parasite.
   V(Hz) = 2.13e8 nm³ is the segmented haemozoin volume of their cell 8, for
   which the SI gives no crystal count. The two were never descriptions of the
   same objects, so there was no inconsistency to bracket. A defensible
   amplitude needs a real measured habit — Kapishnikov *PNAS* 109:11188 (2012),
   or Noland/Pisciotta — which has not been read yet.
2. **"The surface pool's amplitude is better sourced than the lipid pool's" is
   backwards.** `K_partition` = 398 is 10^2.6 from Hoang's *measured* logP for
   neutral Fe(III)PPIX (`docs/models/model12.md:81`), and the optimum K = 450 is
   logP 2.653 — inside a logP error of ±0.1 (K = 316–501). The lipid amplitude
   has the better bracket of the two; the surface pool has none.
3. **"It predicts the flatness of the ratio" is empty.** Model 17's lipid pool
   already predicts a flat Hm/Hz — CV 1.3 % against the data's own 7.7 %
   scatter — because both pools are driven by the same delivery. Flatness has no
   discriminating power at all.

Also withdrawn: **Kapishnikov's 13 ± 8 mM non-crystalline heme is not support for
this pool.** Their SI defines it as iron measured "within the DV but away from
the hemozoin crystals", times the DV volume "excluding that occupied by the
crystals", with the remainder assigned to Fe(Hz) by subtraction. A layer *on*
the crystal faces sits inside their crystal mask and is counted in their Fe(Hz).
`docs/model_interpretation.md:264` reads the same sentence as undigested
haemoglobin; both readings cannot hold, and that tension is now open.

And the statistic that first motivated this: **an unweighted CV of Hm/Hz is
withdrawn.** It favours mass-proportionality only if the 23 h point is dropped,
and 23 h is the series' largest *ratio* — so dropping it assumes the conclusion.
With all nine points the CV comparison reverses, 23.3 % against 19.9 %. The
SEM-weighted fit above replaces it and uses every point. (A related error: 23 h
was called the series' largest SEM. 44 h is, 1.699 against 0.9283.)

#### What the reservoir does not touch

Nothing on the Hb side: Model 18's assay-Hb trajectory is identical to its
chassis's to 3e-9 fg, so **the entire gain is in Hm**, and the +0.94 fg Hb bump
at 25.3 h is intact and unexplained.

### Model 18b — Model 18's reservoir with the lysis anchor fitted inside Klemba's bound.

R4 showed the blot *shape* is right for the release clock and only its
mature anchor is in question, Klemba's `t_1/2` < 20 min being an upper bound
rather than a value — but on the lipid reservoir, fitting the anchor traded Hb
against Hm with no interior optimum satisfying both. With the surface pool that
trade disappears: Hm becomes nearly independent of the clock (χ²_red 1.06–1.34
across `t_1/2` = 10–20 min, against 4.92 → 1.83 before), because Hm is now
slaved to accumulated crystal rather than to release flux. The anchor is then
free to serve Hb alone.

`t_1/2` = 18 min, w = 91 nm: **χ² = 19.1 at k = 4, AICc 28.9**, Hb/Hm/Hz χ²_red
0.75 / 1.13 / 0.24 — the best fit on either family. Its fourth parameter is a
half-life bounded by the one citation bearing on the step (18 < 20 min), where
Model 18b's is a dimensionless mixing fraction with no bound at all. Better
justified than 17b's `f`, and still a calibration.

This also settles what R4 could not: the Hb/Hm tug-of-war was never a
property of the release clock. It was the reservoir, read through the clock.

## Standing conclusions

- **Crystallisation is first-order in haem with a constant rate constant.**
  Twice confirmed, by two unrelated attempts, both killed by the same series.
  The cited `k_hz` stands and should not be replaced.
- **The Hb sink is first-order** (zero-order refuted) **with a rate rising
  2.48×**, and `s_PM` is the only measured quantity that reproduces that rise.
- Which means the *form* of Model 16 is what the data wants. Its known defect —
  the spurious 26 h Hb bump — traces entirely to the least-replicated point in
  the plasmepsin blot, not to the structure.
- **The release clock is not where the remaining error lives.** R4's scan
  shows Hb and Hm respond to it monotonically and in opposite directions, with
  no interior optimum — the signature of a misplaced error in a single chain.
- **`K_partition = 398` is not the optimum for its own reservoir.** Models 7–17
  all inherit it; retuning it alone takes Model 16 from χ² 60.9 to 40.7
  (K = 450) and Model 17b from 32.8 to 23.5 (K ≈ 431). Since 398 = 10^2.6 is
  Hoang's measured logP and 450 is logP 2.653, this is a shift well inside the
  measurement's own error bar — so about 11–20 χ² units of the ladder's standing
  residual were a reservoir-amplitude error, not a kinetic defect.
- **The free-haem pool tracks crystal mass, not release flux.** Hm = c·Hz
  (χ² 6.6 / 8 dof, all nine points) beats Hz^(2/3) (28.2), and a
  mass-proportional reservoir beats the flux-proportional lipid one by 13.5 χ²
  at equal parameter count on the chassis that keeps the plasmepsin blot intact.
  On Model 17b's chassis the two are indistinguishable, because its fitted `f`
  damps the blot feature that separates them.
- **The Hb side is untouched by any of this.** Every reservoir change leaves the
  assay-Hb trajectory bit-identical; the 26 h bump and Hb's standing residual
  are a separate, still-open problem.
