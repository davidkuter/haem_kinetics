# Model 25 — haemozoin crystallises at the lipid–water interface

**File:** `haem_kinetics/models/model25.py` · **Parent:** [Model 24](model24.md)
· **Free parameters:** 5 (unchanged)

> Model 24 with the lipid moved from a dead-end sink to the crystal surface.

| | rate law |
|---|---|
| Models 12a–24 | `v_hz = k_hz · [Fe3]_aq` — lipid absent from the rate |
| **Model 25** | `v_hz = k_hz · (f_lip / f_ref) · [Fe3]_aq` — lipid *is* the interface |

---

## Why the old term had to go: it had the wrong sign

From Model 12a onward haemozoin formed from the **aqueous** pool and
`_d_fe3pp_lip` carried **no removal term at all**. The lipid pool was a
thermodynamic dead end that *competed* with crystallisation — draining it
returned iron to the aqueous phase and made **more** haemozoin.

**Asad *et al.* 2021** (*BMC Biol* 19:159, `data/12915_2021_Article_1042.pdf`)
is the only experiment that removes DV-associated neutral lipid and then
measures haemozoin. PfLPL1 knock-down gave **~40 % less haemozoin**, reduced TAG
in the food-vacuole-associated neutral lipid body, and vacuoles *"without
clearly developed hemozoin"*; 30 µM C16:0 + 45 µM C18:1 restored it fully.

Scaling `VOL_FRACT_LIP` down on the Model 22 chassis gave Hz at 30 h:

| `f_lip` × | Dd2 | NF54 |
|---|---|---|
| 0.75 | +1.1 % | +1.7 % |
| 0.50 | +2.3 % | +3.4 % |
| 0.25 | +3.4 % | +5.1 % |
| 0.10 | **+4.1 %** | **+6.2 %** |

A predicted *rise* against a measured 40 % *fall*. **No value of
`vol_fract_lip` or `K_partition` reconciles a sign error.** Recorded in full as
**F2** in [`rejected_hypotheses.md`](../rejected_hypotheses.md).

## The rate law, and where it comes from

β-haematin forms at the **lipid–water interface** — not in bulk lipid, not in
bulk water (Egan; Pisciotta 2007; Kapishnikov 2012, which has nucleation at the
interface with growth in the aqueous phase). This project's own
`vol_fract_lip` is derived from **Pisciotta's lipid:heme = 0.15:1 measured on
sucrose-purified haemozoin** — the lipid co-purifies with the crystal.

Aqueous Fe(III) is the substrate; the lipid supplies the surface. For lipid
dispersed as spheres of radius `r`, interfacial area per unit DV volume is

```
a_lw = 3 · f_lip / r
```

so a rate first order in substrate and first order in area is

```
v_hz = k_surf · (3·f_lip / r) · [Fe3]_aq
     = k_hz · (f_lip / f_ref) · [Fe3]_aq
```

### Identifiability, stated up front

Only the lumped product `3·k_surf/r` is identifiable; `r` is not separately
constrained by anything here — exactly as φ lumps `vol_fract_lip` with
`K_partition`. **The content of this rung is the linear scaling with `f_lip`**,
not the value of any surface rate constant. The normalisation at
`f_ref = LIPID_AREA_REF_FRACT = 0.01414` (Model 22's Dd2 value, where `k_hz`
was adopted) lets `k_hz` keep its cited value; it is bookkeeping, not a
parameter.

### No new free parameter

`N_FREE_PARAMS` stays **5**. The lipid fraction was already a fitted per-strain
parameter in Model 22; this rung gives it a second, physically obligatory job.

## Fitted values

| | Model 22 | **Model 25** | optimum |
|---|---|---|---|
| Dd2 `VOL_FRACT_LIP` | 0.01414 | **0.00890** | shallow: 0.0088 → 16.365, 0.0089 → **16.363**, 0.0090 → 16.365 |
| NF54 `VOL_FRACT_LIP` | 0.01895 | **0.00365** | 0.0036 → 29.831, 0.00365 → **29.782**, 0.0037 → 29.796; sharply bounded below (0.0020 → 136.5) |

## What it buys, and what it does not

| | Dd2 χ² | Hm | NF54 χ² | Hm | joint |
|---|---|---|---|---|---|
| Model 22 | 30.8 | 0.75 | 29.8 | 0.75 | 60.6 |
| Model 24 | 16.6 | 0.85 | 29.8 | 0.75 | 46.4 |
| **Model 25** | **16.4** | **0.68** | 29.8 | 0.75 | **46.1** |

**The fit is unchanged to within rounding.** That is the honest headline: the
data cannot distinguish a lipid *sink* from a lipid *surface*, because
throughput is delivery-limited in both strains. The gain is that Model 25 has
the right sign under the one available perturbation, at the same parameter
count — the same kind of gain Model 24 made over Model 23.

Dd2's AICc is **29.2**, the best on the ladder.

### Independent confirmation that crystallisation is not rate-limiting

Fitting `Hz(t) = C·exp(g·(t−20))` to the measured series, SEM-weighted:

| | Hz(20 h) | `g` (h⁻¹) | doubling | χ²_red |
|---|---|---|---|---|
| Dd2 | 21.15 ± 2.01 fg | 0.0630 ± 0.0064 | 11.0 ± 1.1 h | 0.86 |
| NF54 | 24.75 ± 1.31 fg | 0.0646 ± 0.0043 | 10.7 ± 0.7 h | 1.37 |

Difference 0.0016 ± 0.0077 h⁻¹, **z = 0.21** — indistinguishable. And
`g/B` = **1.032** (Dd2) and **1.007** (NF54) against each strain's own delivery
exponent: haemozoin tracks delivery one-for-one in both strains.

## Three objections

**1. The magnitude is still wrong.** At ×0.10 lipid — matching Asad's ~90 %
protein loss — Hz at 30 h falls by only **10.3 %** (Dd2) and **21.3 %** (NF54),
not 40 %, because the backed-up iron appears as free haem instead:

| `f_lip` × | Dd2 Hz | Dd2 Hm | NF54 Hz | NF54 Hm |
|---|---|---|---|---|
| 0.75 | −0.4 % | +6.6 % | −1.1 % | +12.3 % |
| 0.50 | −1.3 % | +19.9 % | −3.1 % | +36.1 % |
| 0.25 | −3.8 % | +58.5 % | −8.8 % | +101.6 % |
| 0.10 | **−10.3 %** | **+160.6 %** | **−21.3 %** | **+246.3 %** |

The **sign** and the **phenotype** are now right — less Hz, haem accumulating,
*"no clearly developed hemozoin"*. The magnitude is not, and reaching 40 % needs
crystallisation to become rate-limiting. Recorded, not tuned.

**2. The per-strain lipid difference reverses.** Model 22 needed NF54 to hold
**more** lipid than Dd2 (0.01895 vs 0.01414, 1.34×); Model 25 needs it to hold
**less** (0.00365 vs 0.00890, 0.41×). NF54's high measured free haem is
explained either by more lipid **storage** or by less lipid **surface**, and the
Hm series cannot tell them apart. **Model 22's φ narrative does not survive this
rung and should not be quoted alongside it.**

**3. Nucleation versus growth.** Kapishnikov puts nucleation at the interface
and growth in the aqueous phase. If lipid sets crystal *number* rather than
rate, the dependence is weaker than linear — e.g. `N^(2/3)` — and Model 8's
`K_xtal = 3δ/R` already has that geometry. The linear law is taken as the
simpler first rung, not as the settled form.

## Next hypothesis

The ~30 % magnitude gap in objection 1 is the live question. Reaching Asad's
40 % requires crystallisation to limit throughput, which the measured Hz
exponentials say it does not in healthy parasites — so either the knock-down
phenotype includes a second lesion (their parasites lost 60–80 % of growth), or
the interfacial area is not linear in lipid volume. Objection 3 is the testable
half of that.
