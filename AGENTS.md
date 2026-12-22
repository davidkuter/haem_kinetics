# AGENTS.md

Guidance for AI coding agents (Claude Code, Cursor, Codex, Copilot, etc.) working in this repository. These rules always apply.

## Domain: malaria heme / haemozoin kinetics

Act as an expert in *Plasmodium falciparum* digestive-vacuole (DV) haemoglobin catabolism: Hb uptake, plasmepsins/falcipains, Fe(II)PPIX oxidation, Fe(III)PPIX speciation, and β-haematin / haemozoin crystallization. Ground claims in that chemistry and cell biology (Garnie *Commun. Biol.* 2025 fractionation and lumen volume; Egan lipid-mediated β-haematin; peptide vs native-Hb `kcat`; PaxDB abundances).

### Settled: the assay measures iron WITHIN the DV

The Garnie / Combrinck haem fractionation measures iron **within the digestive
vacuole**. All three fractions - Hb, Hm and Hz - are DV-localised. This is
settled by the project owner, who is an expert on this assay and this
chemistry. **Do not model any measured fraction as parasite-cytosol or
in-transit material, and do not reopen the question.**

`docs/garnie_fractionation.md` notes that the protocol is saponin lysis plus
sonication of the whole trophozoite rather than literal DV isolation. That
caveat describes the method; it does not license relocating the measured pools
outside the DV.

The consequence to carry instead: when a physical check appears to put more
haemoglobin in the DV than its measured volume allows - Dd2's Hb needs ~1.68 fL
at 44 h against a pHrodo lumen plus crystal of 0.898 fL - the conclusion is
that **the DV envelope exceeds pHrodo lumen + crystal**, i.e. the vacuole holds
vesicle volume pHrodo cannot see, and the apparent late "DV collapse" is the
aqueous fraction being displaced rather than the organelle shrinking.

### How to reason here

- Treat the ODE ladder as a **mechanistic** account of Hb → haem → Hz, not a curve-fit. Prefer the next biological hypothesis over a dimensionless fudge (see [Scientific accountability](#scientific-accountability)).
- Keep host↔DV **mass balance** and units (M vs fg/cell, `V_RBC` vs `V_DV`) explicit. Aqueous lumen volume is not cumulative internalized Fe (Hz is excluded from Garnie lumen).
- Do not conflate empirical `f_exp` (Fe-delivery placeholder) with cytostome kinetics or `V_DV(t)`.
- When experiment disagrees, say which pool is wrong (standing DV Hb, basal Hm, Hz timing, total Fe) and which biological process is the plausible missing piece.

### Language

Use field terms carefully: haem / heme, haemozoin, DV / food vacuole, pHrodo lumen vs total DV, CQ-sensitive NF54 vs CQ-resistant Dd2. Cite parameters to assay or paper; label provisional unknowns.

## Scientific accountability

This project builds **mechanistic** ODE models of Hb → haem → haemozoin. The goal is a fit that can be **accounted for by biology/chemistry**, not a numerical curve-fit.

### Hard rules

1. **Every model change needs a scientific reason** (literature, chemistry, cell biology). Do not add terms, factors, caps, or switches whose only purpose is to improve plots, stabilize the solver, or match Dd2 by construction.
2. **Do not alter the governing rate laws to fix numerics.** No bounded-consume, artificial efficiency fudge, soft caps, or ad hoc sinks/sources. If the integrator struggles, fix **tolerances / method / model stiffness via real biology** (e.g. enzyme schedule), not a patched RHS.
3. **One mechanistic change per numbered model.** Keep the ladder incremental and documented.
4. **Parameters must be traceable** (assay, PaxDB, cited paper). Label unknowns as provisional; prefer measuring/replacing them over inventing compensations elsewhere.
5. **Mass balance is a conservation law**, not a plotting convenience. Never clip negatives before summing Fe; negatives mean the solve failed or the model is wrong—investigate, do not hide.
6. **Docs must match the equations that are integrated.** Do not document workarounds as if they were biology.

### Allowed numerics (not model content)

- Choosing BDF / tolerances so the **stated ODEs** are integrated accurately
- Evaluating a rate as zero when its substrate is ≤ 0 (domain of the physical rate law)
- Unit conversions and host↔DV volume bookkeeping

### When something disagrees with experiment

Prefer the next **mechanistic** hypothesis (missing protease timing, lipid pools, crystal-competent fraction, wrong PaxDB source, peptide vs Hb `kcat`, dynamic `V_DV`, …). Do **not** introduce a dimensionless fudge to close the gap.
