# Model 21 — the peptide pool, and whether PfCRT can clear it

`haem_kinetics/models/model21.py`. Chassis: Model 19. Adds one state.

```
d[P]/dt = (N_pep/4)·v_haem_release(t) − v_export(t) − [P]·V̇/V
v_export = Vmax_crt·[P]/(Km_crt + [P]),   Vmax_crt = kcat·n_PfCRT/V_DV(t)
```

**It changes no fit, by design.** Hb/Hm/Hz are identical to Model 19's to
integrator tolerance (3.4e-7 relative). This rung is accounting plus a
question: *given the digestion rate we already fit, can PfCRT clear the
peptides it produces — and does the answer differ between strains?*

There is deliberately **no feedback term**. Competitive product inhibition is
already ruled out on arithmetic (~58 mM free peptide needed at Ki = 1 µM), and
nothing in the literature supplies another form. Inventing one to move the fit
is what rule 1 forbids.

## Inputs, and where each comes from

| quantity | value | source |
|---|---|---|
| `N_pep` | **48.5** per tetramer | **derived**: 574 residues ÷ 11.8 aa mean peptide length (Shafik peptidomics) |
| `n_PfCRT` | 8.74 ppm → ~1660 copies | PaxDB Lasonder asexual, PF3D7_0709000 |
| `Km_crt` | 200 µM | Shafik 2020 Fig. 4a (166–253 µM across isoforms) |
| strain capacity | Dd2 **40.5 %**, NF54 100 % | Shafik 2020 Fig. 4a source data, n = 5, expression-controlled |
| `kcat_crt` | **scanned** | no source — see below |

Only `kcat` is unknown, because Shafik normalised oocyte expression *to*
PfCRT3D7 rather than counting transporters, so `pmol/oocyte/h` cannot be
converted.

## The result: a window where the strains diverge

Peak lumen peptide concentration, each strain on its own measured capacity:

| kcat (s⁻¹) | NF54 (100 %) | Dd2 (40.5 %) | ratio |
|---|---|---|---|
| 180 | 2.49 mM | diverges | — |
| 200 | 1.00 mM | diverges | — |
| 250 | 0.40 mM | diverges | — |
| 275 | 0.31 mM | 460 mM | 1490× |
| **300** | **0.25 mM** | **14.0 mM** | **56×** |
| 350 | 0.18 mM | 1.12 mM | 6× |
| 450 | 0.12 mM | 0.39 mM | 3.3× |

**Between ~200 and ~350 s⁻¹, NF54 clears its peptide load and Dd2 does not** —
exactly the behaviour the 3.4× processing gap requires. Below ~180 s⁻¹ both
diverge and PfCRT cannot be the exporter at all; above ~450 s⁻¹ both clear
comfortably and PfCRT cannot explain any strain difference.

So the missing number becomes a **prediction: PfCRT's kcat should lie near
200–400 s⁻¹**, falsifiable in both directions. Independently, the mean peptide
flux at peak digestion needs ~120 turnovers/s per transporter, and
Michaelis–Menten kinetics require Vmax well above the mean flux to hold a low
standing pool — consistent with the window.

Shipped value is **300 s⁻¹**, the lowest scanned turnover at which both pools
stay finite.

## What it does not claim

The peptidomics motivating this is directionally right but **not specific**.
In Shafik's isogenic C4^Dd2 vs C2^GC03 comparison, peptides inside PfCRT's
4–11 residue window accumulate 1.38× against 1.28× for longer peptides it
cannot transport (Welch t = +1.07, ns), and both fall short of the 2.47× the
transport ratio predicts. That measurement is on whole infected erythrocytes
rather than isolated vacuoles, which may explain it — but the weakness is
real. This model predicts a 56× DV peptide difference; the measured whole-cell
difference is 1.33×. Reconciling those needs a vacuole-resolved measurement.
