# A peptide-transport model: what it would look like and what it needs

Generalising `lysis_strain_difference.md` from "Dd2 is 3.4× slower" to a
mechanism: **haemoglobin digestion is limited by the parasite's ability to
clear the peptides it produces, and PfCRT is the clearance route.**

## Why this is worth building

It is the only candidate so far that could explain **both** measured strain
differences with one defect:

| observation | Dd2 | NF54 |
|---|---|---|
| standing haemoglobin | 3.26× higher | — |
| haemozoin | **no difference (1.00×)** | — |
| DV volume | peaks 3.89 fL at 32 h | 3.45 fL at 40 h |
| *pfcrt* | CQR allele | wild type |

Impaired peptide efflux slows haemoglobin processing without touching
crystallisation — the exact specificity in the data. And because peptides are
osmotically active, it can also move vacuole volume: **a 1 % shortfall in
export builds 44 mM/h of osmolyte in Dd2 against 14 mM/h in NF54**, on a DV
of ~300 mOsm. Peptide handling is not a side reaction; it dominates the DV's
osmotic budget. Pulcini et al. 2015 (*Sci Rep* 5:14552) independently show
PfCRT mutations enlarge the food vacuole.

## The model

One new state, the exportable peptide pool `P` (4–11 residues, Shafik's
substrate range):

```
dn_P/dt = N_pep · v_dig(t)  −  v_export(t)  −  v_downstream(t)

v_export   = kcat_crt · n_PfCRT · [P] / (Km_crt + [P])
v_dig      = existing protease term, but now capped by clearance
```

and one coupling, to be chosen by the data rather than by taste:

- **(i) throughput cap** — digestion cannot outrun clearance:
  `v_dig ≤ (v_export + v_downstream) / N_pep`. Simple, no new free parameter
  beyond the transport constants.
- **(ii) osmotic** — `P` enters the DV osmotic balance, `V_DV` becomes a state
  rather than the measured schedule, and volume feeds back on concentrations.
  Richer, and the only version that also predicts the volume difference.

**Already ruled out:** simple competitive product inhibition of the
plasmepsins. It needs `1 + P/Ki ≳ 58 000`, i.e. ~58 mM free peptide at
Ki = 1 µM, which is not a plausible lumen concentration.

## The falsifiable prediction, available now

If clearance sets digestive throughput, then the isoform Vmax ratio must
match the processing ratio we measured:

> **Vmax(Dd2 CQR isoform) / Vmax(wild type) = 1.68 / 5.74 = 0.29**

So Shafik's peptide-transport Vmax for the resistant isoform should be about
**3.4× lower** than wild type. If it is ~0.3, this model is strongly
supported. If it is 0.02 or 0.9, it is wrong. That single comparison decides
it before any code is written.

## Data needed, in priority order

### P0 — blocking: PfCRT peptide-transport kinetics per isoform

From **Shafik SH et al., *Nat Commun* 11:4005 (2020)**, full text + SI:

- `Km` for haemoglobin-derived peptides, wild-type and CQR isoforms (µM or mM)
- `Vmax`, same, with the **normalisation** used (per oocyte, per µg protein,
  per transporter) — without this it cannot be converted to a DV flux
- any **surface-expression** estimate that lets Vmax become a `kcat` (s⁻¹)
- the substrate size range and which peptides were tested

*Nothing can be built without a kcat in s⁻¹. Everything else is refinement.*

### P1 — stoichiometry and validation: the peptide pool itself

From **Lewis IA et al., *PLoS Genet* 10:e1004085 (2014)**, SI:

- identities and length distribution of the accumulating peptides → `N_pep`,
  exportable peptides per haemoglobin tetramer (currently a guess of 20–50,
  which moves the required PfCRT turnover from 50 to 125 s⁻¹)
- relative abundances in CQR vs CQS progeny → the size of the defect,
  independently of our fit
- absolute concentrations if given → direct validation of `[P]`

### P2 — the osmotic coupling, if we take route (ii)

- DV membrane **water permeability** and whether the DV is osmotically
  equilibrated on the minute timescale
- baseline DV **osmolarity**, and how much of it is peptides vs ions
- the Lew / Tiffert / Ginsburg osmotic framework for the infected cell —
  Garnie cite this idea (haemoglobin digested "to maintain osmotic pressure")
  at their refs 35–36; those two papers would be the entry point

### P3 — strain-specific PfCRT abundance

We have 8.7 ppm from PaxDB (3D7/NF54 lineage, asexual) = ~1650 copies/cell.
Needed: **is PfCRT expressed at the same level in Dd2?** Resistant lines can
compensate by over-expressing. A quantitative western or proteomic comparison
would settle whether the 3.4× is a `kcat` effect, a copy-number effect, or
both.

### P4 — the volume link, quantitative

**Pulcini V et al., *Sci Rep* 5:14552 (2015)** full text: how much do PfCRT
mutations enlarge the food vacuole, and does the magnitude scale with the
loss of transport activity? Note their mutations (C101F, L272F) *increase*
CQ sensitivity, so the direction has to be handled carefully — it is evidence
that PfCRT function sets FV size, not that resistance does.

## What can be done before any of it arrives

1. Build the pool and the throughput cap with `kcat_crt` as a **scanned**
   parameter, and report the range that reproduces both strains. That turns
   P0 into a prediction with error bars instead of a blank.
2. Test whether route (ii) can generate the measured DV volume trajectories
   from peptide load alone — the volume schedule becomes an output instead of
   an input, which would be the strongest validation available, since it uses
   data the model is not fitted to.
