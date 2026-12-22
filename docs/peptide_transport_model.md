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

---

# Data hunt: what the papers gave and what they did not

## P0 — PfCRT kinetics. Ratio: settled. Absolute: not available.

**The ratio is solid, and expression-controlled.** Shafik's SI (Supplementary
Fig. 4) reports that PfCRT isoform levels in the oocyte membrane were
semiquantified by western blot and that "there were no significant differences
in expression levels between the various PfCRT isoforms (P > 0.05; one-way
ANOVA)", concluding that transport differences "can thus be attributed to
differences in their transport properties rather than variations in expression
levels." So **Dd2's 40.5 % is a genuine per-molecule deficit**, not an
artefact.

**The absolute is a dead end in this paper.** Expression was normalised *to
PfCRT3D7*, not to an absolute transporter count, so `pmol/oocyte/h` cannot be
converted into a `kcat` in s⁻¹. Shafik's apparent constants are Km ~166–253 µM
and Vmax ~10–41 pmol/oocyte/h, but without transporters per oocyte the
throughput scale stays unknown.

## Useful numbers Shafik supply in passing

From Supplementary Note 2, their own DV arithmetic:

- the parasite consumes **50–80 % of host haemoglobin** — an independent
  bracket on the consumption question, and consistent with Egan's 61 ± 2 %
- intraerythrocytic **[Hb] ≈ 5 mM**, erythrocyte **≈ 75 fL**
- **DV "estimated to reach ~7 fL" in the trophozoite** — against Garnie's
  measured peak of 3.89 fL total DV (lumen + crystal) for Dd2, a 1.8× gap
  worth reconciling
- peptide copies per haemoglobin tetramer: **VF-6 ×2, DL and HL ×6, VD ×8**
- if nothing were exported or degraded, VF-6 alone would reach **27–43 mM**

## P1 — peptidomics. Partly answered by Shafik, not Lewis.

Shafik's Supplementary Data 3 (`41467_2020_17781_MOESM7_ESM.xlsx`) is a
peptidomic comparison of **C4^Dd2 against C2^GC03 — isogenic lines differing
only in *pfcrt***, which is a cleaner comparison than Lewis's cross progeny.

- **125 of 144** quantified peptides are haemoglobin-derived (HBA 55, HBB 42,
  HBD 28)
- median accumulation in the Dd2-*pfcrt* line: **1.33×**; the top peptides
  reach **3.5–8.6×** (VAHVDDMPNAL 8.6×, FSDGLAHLDN 6.2×, VNVDEVGGEA 5.7×)
- median length 11 residues; **51 %** fall in Shafik's 4–11 transport window

**Direction confirmed, specificity not.** If export capacity falls to 0.405×
and production is unchanged, peptides should rise **2.47×** in the first-order
regime. Measured median is 1.38× for in-window peptides. And the accumulation
is **not length-specific**: in-window 1.38× against out-of-window 1.28×,
Welch t = +1.07 on 142 df — not significant. A PfCRT-specific block should
have spared the >11-residue peptides it cannot transport.

Caveat that may explain both: the peptidomics is on **whole infected
erythrocytes**, not isolated vacuoles, so peptides that have already left the
DV dilute the signal.

## P3 — PfCRT copy number. Does not exist.

No absolute quantification was found. PaxDB's P. falciparum datasets give
PfCRT anywhere from **8.7 to 537 ppm** — a 60× spread — so PaxDB cannot
supply an absolute abundance for this protein:

| dataset | PfCRT ppm |
|---|---|
| Lasonder mixed infected erythrocyte (**asexual**) | **8.74** |
| F gametocyte | 18.2 |
| Tao 2014 **Dd2** gametocyte | 34 |
| integrated | 38.4 |
| M gametocyte | 94 |
| GPM 2014 | 498 |
| Tao 2014 **GiRBC (NF54)** gametocyte | 537 |

**Can the sexual-stage numbers stand in for a Dd2 vs NF54 ratio?** Tempting,
because Tao measured both in one study, which controls for method: it gives
Dd2/NF54 = 34/537 = **0.063**. But it should not be used.

1. Wrong life stage — stage V gametocytes, the same trap that put gametocyte
   plasmepsin abundances into this project for months.
2. Spectral counting on a 10-TM membrane protein, n = 1 per arm.
3. It would **over-explain**. To close the gap between the isoform ratio
   (0.405) and the processing ratio we measure (0.293) needs an expression
   ratio of only **0.72** — Dd2 with ~28 % less PfCRT. The gametocyte numbers
   claim 94 % less, which would make Dd2 far slower than observed.

So the honest position on P3 is that the number does not exist in the
literature and would need targeted quantitative proteomics (PRM-MS or SILAC)
on asexual Dd2 and NF54. What the model can say meanwhile is that the
remaining 27 % of the gap is **consistent with a modest (~0.7×) expression
deficit**, and that is a prediction rather than an input.

## P1 revisited: N_pep is derivable, not a literature lookup

Peptides per haemoglobin tetramer does not need a paper. A tetramer is
2 α (141 aa) + 2 β (146 aa) = **574 residues**, so

    N_pep = 574 / (mean exported peptide length)

Shafik's own peptidomics gives the length distribution directly: 125
haemoglobin-derived peptides, mean length **11.8**, median 12.

| mean length | N_pep | required PfCRT turnover at peak |
|---|---|---|
| 7 aa | 82 | ~205 s⁻¹ |
| **11.8 aa (observed)** | **48.5** | **~121 s⁻¹** |
| 14 aa | 41 | ~102 s⁻¹ |

So **N_pep ≈ 50**, and the required turnover is **~120 s⁻¹** — comfortably
inside the 1–1000 s⁻¹ band for transporters, but high enough that PfCRT must
be working hard. That is the regime in which a 60 % loss of Vmax becomes
rate-limiting, which is the mechanism's central claim.

This closes P1 without Lewis.

## What remains genuinely missing

Only one thing blocks an absolute model: **transporters per oocyte**, which
converts Shafik's `pmol/oocyte/h` into a `kcat` in s⁻¹. It is not in that
paper (expression was normalised to PfCRT3D7, not counted) and no other source
was found. Absolute PfCRT copies per parasite (P3) is equally unavailable.

Consequence for how the model gets built: **throughput becomes a scanned
parameter rather than an input.** The ratio 0.405 is fixed by measurement,
N_pep ≈ 50 is fixed by arithmetic, and the scan reports which absolute
turnover reproduces both strains — turning the missing number into a
prediction with error bars that a future PRM-MS experiment can test.
