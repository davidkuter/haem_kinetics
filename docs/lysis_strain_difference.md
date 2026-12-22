# Why NF54 processes haemoglobin ~3.4× faster than Dd2

The measured difference, from `docs/rejected_hypotheses.md`: solving
`k(t) = (v_up − dHb/dt)/Hb` from each strain's own data gives mean rates of
**1.68 h⁻¹ (Dd2) against 5.74 h⁻¹ (NF54)**, a 3.45× gap that no volume, age or
delivery term absorbs. Dd2 correspondingly holds **3.26×** more undigested
haemoglobin, while haemozoin is strain-invariant (ratio 1.00).

This file records the best account found for that gap. It is a literature
account with a quantitative feasibility check, **not a model** — see
"Why this is not a rung yet".

## The chain

**1. Dd2 is the chloroquine-resistant parent; NF54 is sensitive.** Dd2 carries
a CQR allele of *pfcrt*.

**2. CQR *pfcrt* alleles impair haemoglobin catabolism.** Lewis IA, Wacker M,
Olszewski KL, Cobbold SA, Baska KS, Tan A, Ferdig MT, Llinás M. "Metabolic QTL
analysis links chloroquine resistance in *Plasmodium falciparum* to impaired
hemoglobin catabolism." *PLoS Genet* 10(1):e1004085 (2014),
doi 10.1371/journal.pgen.1004085. Metabolic QTL mapping on the **HB3 × Dd2**
cross — so Dd2 is literally the resistant parent — found haemoglobin-derived
peptides elevated in resistant progeny, with peptide accumulation, resistance
and reduced fitness all linking to CQR *pfcrt*. Their conclusion: "mutations
in pfcrt interfere with hemoglobin digestion by the parasite."

**3. The transport function explains why.** Shafik SH, Cobbold SA, Barkat K,
Richards SN, Lancaster NS, Llinás M, Hogg SJ, Summers RL, McConville MJ,
Martin RE. "The natural function of the malaria parasite's chloroquine
resistance transporter." *Nat Commun* 11:4005 (2020),
doi 10.1038/s41467-020-17781-6. PfCRT exports host-derived peptides of 4–11
residues from the DV. Critically: **the drug-resistance-conferring isoforms
recognise far fewer peptides and have markedly lower maximum transport rates.**

**4. Direction and specificity both match.** Impaired peptide efflux backs up
haemoglobin processing without touching crystallisation — which is exactly the
pattern in the data: Hb differs 3.26×, Hz differs 1.00×, and Hz is synchronous
between the strains (best shift 0.00 h) while Hb is not.

## Is it quantitatively feasible?

PfCRT abundance is **8.7 ppm** (PaxDB, Lasonder asexual blood stage,
PF3D7_0709000) = **~1650 copies per cell** — about 500× rarer than PM IV.
Peptide production must be exported essentially in full: letting it accumulate
would put the lumen at absurd molarity.

Required PfCRT turnover at the peak of digestion:

| peptides per Hb tetramer | Dd2 | NF54 |
|---|---|---|
| 20 | 50 /s | 50 /s |
| 30 | 75 /s | 76 /s |
| 50 | 125 /s | 126 /s |

Transporter turnover numbers are typically 1–1000 /s, so **PfCRT must run
fast — plausibly near saturation.** A transporter operating near its ceiling
is exactly the kind that becomes rate-limiting when its Vmax drops, which is
what Shafik report for the resistance isoform. The mechanism is therefore
quantitatively available rather than merely directionally right.

## What does NOT work

**Simple product inhibition of the proteases.** For peptide build-up to make
digestion first-order in haemoglobin — which is what a stable standing pool
needs — the apparent Km must rise to meet the substrate concentration. In the
DV that means `1 + P/Ki ≳ 58 000`, i.e. **58 mM free peptide at Ki = 1 µM**.
That is not a plausible lumen concentration, and the arithmetic rules this
variant out. Whatever PfCRT does to haemoglobin processing, it is not simple
competitive product inhibition of the plasmepsins.

## Why this is not a rung yet

Building it would need PfCRT's per-isoform Vmax in cellular units. Shafik
measured transport in *Xenopus* oocytes, and converting that to a DV flux
needs assumptions this project cannot presently source. Without it, a "PfCRT"
model would be a strain-specific rate constant wearing a citation — the thing
rule 1 forbids. The honest position is that the 3.45× is **measured here and
explained in the literature**, and that closing the gap needs a transport
number, not another fit.

## Testable predictions

1. A *pfcrt*-reverted Dd2, or the CQS parent HB3, should show **NF54-like**
   standing haemoglobin — low Hb, high free haem — on the same fractionation.
2. In the HB3 × Dd2 progeny, **DV haemoglobin should segregate with *pfcrt***,
   as the peptides did in Lewis 2014.
3. PfCRT knockdown should **raise** standing haemoglobin.
4. In all three, **haemozoin should be unaffected** — the prediction that
   distinguishes this account from anything acting on crystallisation.
