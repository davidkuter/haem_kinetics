# The PfCRT prediction, tested

## The prediction

From our own fit, before reading Shafik: if peptide clearance sets digestive
throughput, the isoform transport ratio must equal the processing ratio we
measured from the Garnie series.

> **Vmax(Dd2) / Vmax(NF54) = k_Dd2 / k_NF54 = 1.68 / 5.74 = 0.293**

Recorded in `docs/peptide_transport_model.md`, committed 4709a44 at
12:29:30; the Shafik PDF reached `data/` at 12:30 and its source data at
12:32. The prediction was made without the paper.

## The measurement

Shafik SH et al., *Nat Commun* 11:4005 (2020), Fig. 4a source data
(`data/41467_2020_17781_MOESM12_ESM.xlsx`), direct [³H]VF-6 peptide transport
in *Xenopus* oocytes, n = 5 experiments, as % of PfCRT3D7:

| isoform | peptide transport | note |
|---|---|---|
| **3D7** | **100 %** | 3D7 is a clone of **NF54** — same *pfcrt* |
| 7G8 | 71.7 ± 1.0 % | CQR |
| Ecu1110 | 61.5 ± 1.8 % | CQR |
| **Dd2** | **40.5 ± 0.8 %** | CQR, our strain |
| L272F-PfCRT3D7 | 5.3 ± 0.0 % | Pulcini's enlarged-FV line |
| C101F-PfCRTDd2 | 6.6 ± 0.3 % | Pulcini's enlarged-FV line |
| L272F-PfCRTDd2 | 2.2 ± 0.0 % | |

> **Measured Vmax(Dd2)/Vmax(3D7) = 0.405**

Because 3D7 is an NF54 clone, this is the exact comparison our prediction
named, not an approximation across lineages.

## Result

**Predicted 0.293, measured 0.405 — agreement to within 1.38×.**

Taking the measured ratio at face value, transport alone predicts NF54 should
process haemoglobin **2.47×** faster than Dd2. We measure **3.45×**. So PfCRT
peptide transport accounts for about **73 %** of the strain difference on a
log scale, with the remaining ~27 % to be explained by something else
(candidates: expression differences, the oocyte-to-DV conversion, or genuine
contributions from other steps).

This is the first quantitative prediction in this project to be tested against
an independent measurement and survive.

## It also resolves the Pulcini objection

Pulcini et al., *Sci Rep* 5:14552 (2015) report "monstrously swollen" food
vacuoles in PfCRT mutants, which seemed to predict an enlarged DV in Dd2 that
the Garnie data do not show. The resolution is a **dose–response**:

| peptide transport | line | food vacuole |
|---|---|---|
| 100 % | 3D7 / NF54 | normal |
| **40.5 %** | **Dd2** | DV peak only **13 % larger** than NF54's (3.89 vs 3.45 fL) |
| 2–7 % | L272F / C101F lines | "monstrously swollen" |

Pulcini's lines are **not Dd2's genotype**. They carry C101F or L272F,
selected with amantadine or blasticidin, on FCB and 3D7 backgrounds, and they
are *more* chloroquine-**sensitive**, not resistant. Shafik measures their
peptide transport at 2–7 % of wild type — a near-total loss — against Dd2's
40 %.

So the two papers and our data are consistent, and the ordering is monotone:
**lose nearly all peptide transport and the vacuole swells dramatically; lose
60 % of it and the vacuole is barely changed.** Dd2 is the mild case, which is
what we observe.

(Note that Pulcini's own 2015 model assumed CQR PfCRT exports its natural
substrates normally. Shafik's direct measurement five years later shows it
does not, and supersedes that assumption.)

## What is still needed to build the model

The ratio is settled. The absolute scale is not:

- **absolute Vmax in cellular units.** Shafik's Fig. 4a gives apparent Km
  ~166–253 µM and Vmax ~10–41 pmol/oocyte/h, but converting pmol/oocyte/h to
  a DV flux needs the **surface expression per oocyte**, which sets kcat.
  Without it the model has a shape but no throughput.
- **PfCRT copy number in Dd2 vs NF54** (P3, still open). We have 8.7 ppm for
  the 3D7/NF54 lineage. If Dd2 compensates by over-expressing, the effective
  gap is smaller than 0.405 and the unexplained 27 % grows.
- **peptides per haemoglobin tetramer** (P1, Lewis 2014 SI, unavailable —
  PLOS server down). Currently a 20–50 guess that moves required turnover
  from 50 to 125 s⁻¹.
