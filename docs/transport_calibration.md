# Transport calibration: why one phase, and why these constants

**Up:** [Models index](models.md) · **See also:** [garnie_fractionation.md](garnie_fractionation.md) ·
[rejected_hypotheses.md](rejected_hypotheses.md) (R16)

This page records the calibration of haemoglobin delivery to the digestive
vacuole and, in particular, **why a single-exponential law was retained against
two-phase alternatives**. It is written to be defensible: the alternatives were
fitted, scored by several criteria, and rejected on stated evidence.

---

## 1. What is being calibrated, and why it is not a model fit

Every iron atom in the DV arrived through transport, and none leaves: haemozoin
is terminal and the parasite exports no appreciable Fe. So the **cumulative
delivered iron is the measured total DV iron**:

    T(t) = Hb(t) + Hm(t) + Hz(t)        (fg Fe/cell, all three DV-localised)

That makes this a **calibration against a directly measured quantity**, not a
fit of a model to indirect data. The downstream chemistry — the aqueous/lipid
partition, oxidation, crystallisation — does not enter. This matters for the
argument below: a transport law must be judged against the transport
measurement. Tuning it by the downstream Hb/Hm/Hz χ² would be fitting the
wrong quantity, and would make the delivery law absorb errors that belong to
the chemistry.

(That all three fractions are DV-localised is settled; see
[garnie_fractionation.md](garnie_fractionation.md). The measurement is of iron
*within* the DV.)

## 2. The estimator: weight by the measured error bars

The committed constants were previously obtained by **unweighted least squares
on log T**. That is the wrong estimator for this series, for two reasons:

1. It discards the SEMs, which Garnie reports and which **vary 6.6× across the
   series** — from ±2.0 fg at NF54's 28 h to ±13.2 fg at its 44 h. Points known
   to ±2 fg and points known to ±13 fg were given equal influence.
2. Fitting on log T weights by *relative* error, which systematically
   over-weights the large late values where the absolute uncertainty is worst.

The calibration now minimises χ² on linear T with each point weighted by its
own SEM:

    χ² = Σ [ (T_obs(tᵢ) − A·exp(B·tᵢ)) / σᵢ ]²

This adds no parameters and changes no rate law. It is a change of estimator,
made because the measurement's error structure calls for it.

### Result

| strain | A (fg) | B (/min) | χ² | dof | χ²_red | p |
|---|---|---|---|---|---|---|
| **Dd2** | 7.0746 ± 1.3970 | 1.016546e-3 ± 9.68e-5 | 6.80 | 7 | 0.971 | 0.450 |
| **NF54** | 7.5721 ± 0.9300 | 1.068620e-3 ± 6.50e-5 | 8.16 | 5 | 1.632 | 0.148 |

Against the previous log-unweighted constants, the fit to the measurement's own
error bars improves from χ² = 9.17 → 6.80 (Dd2) and 10.43 → 8.16 (NF54), a
22–26 % reduction with no added freedom.

**A and B are strongly anti-correlated** (r = −0.983 Dd2, −0.981 NF54), as they
must be for an exponential constrained by data far from t = 0. Neither is
meaningful in isolation: quote the pair, or quote T(t). Do not interpret A as
"the amount at invasion" or compare B between strains without the covariance.

### Conditioning

Dropping the two largest-SEM points moves Dd2's A by **+18.1 %** but NF54's by
only **−2.4 %**. NF54 is the better-conditioned strain for calibration, which is
one of the reasons it is the preferred baseline (see §5).

## 3. One phase or two? The alternatives were fitted

Garnie reports digestion rates in phases (Dd2 0.9 then 4.8 fg/h; NF54 1.3, 5.1,
1.7 fg/h), and the repository already carries a cited breakpoint,
`helpers.F_EXP_BREAK_AGE_H = 29.0` from Garnie Fig. 5B. So a two-phase transport
law is the obvious alternative and had to be tested, not assumed away.

Candidates, each carrying a free seed P = T(t₀) so that the **phase** question is
isolated from the **seed** question:

| law | form | k |
|---|---|---|
| 1-phase | `T = A·exp(B·t)` | 2 |
| 1-phase + free seed | `T = P + A[exp(B·t) − exp(B·t₀)]` | 3 |
| 2-phase, hard break | piecewise exponential, break free | 5 |
| 2-phase, gated | rate = `A·B·exp(B·t)·[f₀ + (1−f₀)·g(t)]`, `g` = Elliott 24–30 h smoothstep | 4 |

The gated form uses `helpers.elliott_cytostome_maturity` — Elliott *et al.*
PNAS 2008, where the cytostomal pathway "increases its contribution to total
hemoglobin uptake" over the 24–30 h trophozoite window. That window is **cited,
not fitted**, so the gated law has no free knot.

### 3a. At n = 7 the richer laws are not identifiable

Fitted on NF54 without constraint, the two-phase laws return degenerate
parameters:

- gated: A → its bound, **300 ± 1241**
- hard break: **A = 0.013 ± 0.028**, with a best break at **34.5 h** — nowhere
  near the cited 29 h, and inconsistent with the Dd2 optimum

A fit whose parameters are unbounded or meaningless is not evidence for the
mechanism it encodes, however well it reproduces the curve.

### 3b. AICc is unusable at this sample size

With k = 4 and n = 7, AICc's small-sample term is

    2k(k+1)/(n−k−1) = 40/2 = **+20**

which rejects any fourth parameter by construction. BIC, with a penalty of
k·ln(7) ≈ 1.95k, accepts it. The two criteria therefore disagree:

| | χ² | AICc | BIC |
|---|---|---|---|
| 1-phase | 8.16 | **15.16** ✓ | 12.05 |
| gated 2-phase | 1.36 | 29.36 | **9.15** ✓ |

**That disagreement is an artefact of n, not evidence either way**, and neither
criterion should be quoted alone here. Reporting only AICc ("the data prefer one
phase") or only BIC ("the data prefer two") would both be misleading.

### 3c. A fair comparison, and it favours two phases

Constraining B to NF54's own independently fitted exponent leaves `f₀` as the
only extra parameter, so both laws are k = 3 and every criterion reduces to χ²:

| | χ² | AICc | BIC | f₀ |
|---|---|---|---|---|
| 1-phase | 7.27 | 21.27 | 13.11 | — |
| 2-phase gated | **4.26** | **18.26** | **10.10** | 0.506 ± 0.224 |

All three agree. A **parametric bootstrap** — 2000 datasets simulated under the
one-phase null with the measured SEMs, both laws refitted each time, because the
asymptotic likelihood-ratio distribution is not trustworthy at n = 7 — gives

    p(Δχ² ≥ 3.01 | one phase true) = **0.013**

By the usual standard that is significant.

### 3d. …and it is one datapoint

Leave-one-out on NF54:

| dropped | 20 h | 24 h | **28 h** | 32 h | 36 h | 40 h | 44 h |
|---|---|---|---|---|---|---|---|
| Δχ² (1-phase − gated) | 2.15 | 2.97 | **0.06** | 2.33 | 2.65 | 2.80 | 2.86 |

Removing the 28 h point **annihilates the entire two-phase signal**; removing any
other point leaves it intact. That point carries the smallest SEM in the series
(±2.0 fg) and therefore the largest weight, and it is the only one that departs
from the single exponential (residual −2.07 σ).

So the significant p-value rests on **one of seven observations**. A mechanism
cannot be added to the ladder on that basis (AGENTS.md rule 1: every model change
needs a scientific reason, not a better plot).

### 3e. Dd2 shows no phase signal at all

| | Δχ² (1-phase − gated) | f₀ |
|---|---|---|
| Dd2 | 0.769 | 0.285 ± 0.361 |

f₀ is consistent with **both 0 and 1** — Dd2's inventory does not distinguish
"all delivery is pre-cytostomal" from "none of it is" — and no single point drives
the comparison. Carrying the single-phase law over to Dd2 is therefore **not** a
simplification imposed for convenience; it is what Dd2's own data says.

## 4. Verdict

**Transport is a single exponential in both strains.**

- On NF54's own inventory it gives χ²_red = 1.632, p = 0.148: no evidence of
  misspecification. There is nothing for a second phase to repair.
- The two-phase preference that does exist is confined to NF54, is worth
  Δχ² ≈ 3, and vanishes entirely when a single datapoint is removed.
- The two-phase laws are not identifiable at this sample size.
- Dd2 provides no support for a phase change whatsoever.

This is a decision about **evidence**, not taste. If a future dataset resolves
the 24–32 h window with more than one tightly measured point, the gated form —
with its cited, unfitted Elliott window — is the alternative to revisit first,
and §3c gives the comparison to beat.

## 5. Why NF54 is the preferred baseline

1. **Its haemozoin is monotonic.** Dd2's measured Hz *falls 6.67 fg between 23
   and 26 h* (0.86 σ). Haemozoin is a terminal crystal: it cannot dissolve. That
   is a measurement defect, and it sits inside the window where a phase change
   would have to be detected.
2. **Tighter early error bars** — Hz SEM ±2.88 fg at the first age against Dd2's
   ±4.51 fg.
3. **Better-conditioned calibration** — §2, 2.4 % vs 18.1 % sensitivity to the
   least certain points.

Dd2 remains the strain the numbered ladder was developed against, and is still
the default `STRAIN`; this page concerns which strain the *transport
calibration* should be anchored to.

## 6. What this does not fix

Transport was a natural suspect because it feeds everything downstream. It is not
the limiting error. After reweighting, NF54's remaining χ² is **~77 % free haem**
(χ²_red ≈ 8.4), which is downstream chemistry — the aqueous/lipid partition and
the crystallisation rate that set the standing Hm pool — not delivery. The
reweighting is adopted because it is the correct estimator for a directly
measured quantity. Downstream it helps NF54 (Model 21 χ² 89.4 → 88.6, free haem
9.15 → 8.36) and costs Dd2 (27.6 → 30.8). It was **not** adopted for its effect
on the score. (NF54 later improved again, to 77.0, when its Fe budget was
requoted as mean + 3.5 SD of the red-cell iron distribution — a separate change,
see the `STRAIN_RBC_INDICES` note in `components/constants.py`.)

One side effect is worth recording because nothing was tuned to produce it:
Model 19's geometric ⅔ clock now matches the standing-pool requirement to
**0.2 %** (2.653× delivered against 2.658× required), where under the old `B` it
was 2.41× against 2.30×, a 4.8 % mismatch. `B` was refitted against the transport
measurement alone, with no reference to the haemoglobin series.

## Reproducing

```python
# Calibration (SEM-weighted, linear T)
import numpy as np, math
from scipy.optimize import curve_fit
from haem_kinetics.components.experimental_data import ExperimentalData

e = ExperimentalData(); e.load_strain('NF54')
n = len(e.time)
t = np.array(e.time, float) * 60.0                       # minutes from invasion
T = np.array([e.hb[i][0] + e.hm[i][0] + e.hz[i][0] for i in range(n)])
s = np.array([math.sqrt(e.hb[i][1]**2 + e.hm[i][1]**2 + e.hz[i][1]**2)
              for i in range(n)])
p, cov = curve_fit(lambda t, A, B: A*np.exp(B*t), t, T,
                   p0=[9.0, 1e-3], sigma=s, absolute_sigma=True)
# -> A = 7.5721 +/- 0.9300 fg, B = 1.068620e-3 +/- 6.50e-5 /min
```

Constants live in [`models/model16.py`](../haem_kinetics/models/model16.py)
(`UPTAKE_A_FG`, `UPTAKE_B_PER_MIN`, Dd2) and
[`models/nf54.py`](../haem_kinetics/models/nf54.py)
(`NF54_UPTAKE_A_FG`, `NF54_UPTAKE_B_PER_MIN`).
