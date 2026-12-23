# Model 20 — lysis inhibited by the peptides it produces

**Code:** [`model20.py`](../../haem_kinetics/models/model20.py) ·
**Figure:** [`model20.png`](../../examples/model20.png) ·
**Parent:** [Model 19](model19.md)

## The single change

A lumenal peptide pool is tracked, and the inner-vesicle lysis rate constant is
divided by a product-inhibition term in it:

```
d[P]/dt = N_pep · v_dig(t)/4  −  Vmax_crt · (V_ref/V_DV) · [P]/(Km + [P])
k_lysis = k_release(t) / (1 + [P]/Ki)
```

PfCRT is a membrane transporter, so its capacity enters as a per-parasite
**amount** rate converted by `V_ref/V_DV(t)` — the bookkeeping every enzyme
amount already gets. Production is already a lumen concentration rate, so both
scale alike and the balance is volume-independent.

## Why

NF54's haemoglobin is the ladder's worst-fitted series (Model 19 χ²_red 6.43,
systematically low from 32 h). Inverting the ODE against **measured** delivery —
the derivative of NF54's own inventory, not the exponential law, which
overshoots 1.7× by 44 h — shows the required lysis rate **declines 3.9×** from
28 h (0.181 → 0.046 /min). Lysis must start fast and slow down.

Product inhibition gives exactly that: the pool builds as digestion proceeds, so
the rate falls. The mechanism is ordinary enzymology — Hb-derived peptides
compete for the same hydrolases that attack the inner-vesicle membrane — and
lysis is the one place such feedback can act, because it is rate-limiting and
the vesicle membrane is a poor substrate, so those enzymes are **not** saturated
with respect to it. Bulk Hb digestion runs at ~1000× excess and is unaffected,
which is why the same feedback was inert in [R8](../rejected_hypotheses.md).

## Scores

| | Dd2 χ² | Dd2 Hb | NF54 χ² | NF54 Hb | joint |
|---|---|---|---|---|---|
| Model 19 | **18.2** | **0.71** | 110.6 | 6.43 | **128.8** |
| Model 20 | 372.1 | 39.54 | **79.8** | **2.08** | 451.9 |

**NF54's haemoglobin improves 3.1×**, every residual inside ±1.9σ — the best
fit any rung has achieved to that series, and the first time it has been fitted
on a mechanism rather than a tuned clock. Iron is conserved in both strains
(drift ~1e-4 fg), no negative species.

## This rung costs Dd2, badly

Dd2 goes 18.2 → **372.1** even with its own capacity refitted to 45. The
inhibition NF54 needs is more than Dd2 can absorb: Dd2's haemoglobin is flat, so
its lysis must keep pace with a delivery rising 3.7×, and a falling rate
constant cannot. There is no shared setting that improves both:

| Vmax, Ki | NF54 χ² (Hb) | Dd2 χ² (Hb) | joint |
|---|---|---|---|
| 4e-2, 2e-5 *(shipped)* | **79.8 (2.08)** | 372.1 (39.54) | 451.9 |
| 5e-2, 3e-3 | 134.1 (9.42) | 26.3 (1.52) | 160.4 |
| 1e-1, 1e-2 | 136.5 (9.78) | 18.2 (0.71) | 154.7 |

The last row is the no-inhibition limit, where the rung reduces to Model 19. So
**Model 20 is an NF54-targeted rung and a regression on Dd2**, kept because the
NF54 mechanism is the first that works and Dd2 is next. **Model 19 remains the
better model for Dd2 and for the pair.**

## Measured vs fitted

**Measured:** `N_PEP` = 48.5 (574 residues ÷ 11.8 aa observed mean length),
`KM_CRT_M` ≈ 200 µM (Shafik 2020 Fig. 4a, range 166–253), and the **0.405**
isoform transport ratio (Shafik Fig. 4a source data, n = 5; 3D7 is an NF54
clone, so NF54 is the 100 % arm).

**Fitted to NF54, empirically:** `VMAX_CRT`, `KI_PEP_M`, and each strain's
`LYSIS_CAPACITY_REL`. This is a fit, not a derivation. Shafik normalised PfCRT
expression rather than counting it, so no absolute turnover is obtainable and
`VMAX_CRT` cannot be sourced.

## Tension with the 20 min bound — and how strong that bound is

The implied vesicle half-life runs 22 min at 20 h to **1070 min at 40 h**: the
model says lysis very nearly stops after ~30 h, far outside `k_htv_release`'s
t½ < 20 min.

**The authors of that bound qualify it themselves.** Klemba 2004
(`data/200307147.pdf`), verbatim:

> "The half-time for biosynthesis and maturation of untagged PMs has been
> estimated to be 20 min (Francis et al., 1997a; Banerjee et al., 2003). **If**
> PM II is trafficked exclusively through the cytostome, we can estimate that
> the half-time for the delivery of cytostomal vacuolar contents to the food
> vacuole is less than 20 min; **however, our data do not exclude the
> possibility of alternate PM II trafficking pathways**"

So Klemba et al. (i) attribute the 20 min to **Francis and Banerjee** for
plasmepsin *biosynthesis and maturation*, not to any measurement of their own;
(ii) make the delivery figure explicitly **conditional** on exclusive cytostomal
routing; and (iii) decline to exclude alternative routes.

They also name two escape routes they cannot exclude: **direct ER → food
vacuole transport**, and **maturation occurring in transport vesicles en route**
— the second would break the inference outright, since maturation would no
longer require arrival.

**And it bounds a different step from ours.** PM I and II are "type II
**integral membrane** proenzymes … with the membrane-spanning domain in the
proregion", and maturation "require[s] an acidic environment". So proPM II rides
in the *vesicle membrane* and is cleaved when that membrane fuses with the food
vacuole and exposes it to the acidic lumen. **Maturation therefore happens at
outer-membrane fusion — before the inner vesicle lyses to release haemoglobin.**

**And `k_release` never covered that step anyway.** `A, B` are fitted to
Garnie's *cumulative DV inventory* (Hb+Hm+Hz) — iron already measured inside the
vacuole — and `conc_hb_htv` is defined as "inner vesicles already inside the DV
after outer-membrane fusion". So the uptake law already carries traffic and
fusion, there is deliberately no transit compartment, and `k_release` covers
only the inner-membrane rupture that follows. An earlier comment in
`constants.py` claimed it lumped all three; that was wrong and is corrected.

If anything Klemba **justifies** the delivery treatment: a transit step
completing in under 20 min is short against the 20 min integration grid, so
modelling arrival as instantaneous is right. [model14.md](model14.md) flagged
the same distinction ("Klemba's <20 min bounds PM **trafficking**, not
necessarily vesicle-membrane lysis").

**There is therefore no measured lysis rate for this rung to contradict.**

What survives is indirect and worth keeping: if vesicles persisted ~17.8 h as
this rung implies late, PM II riding those same vesicles would arrive
correspondingly late, which sits awkwardly with PM II being mature and active in
the DV throughout the trophozoite stage. A real tension — but an inference about
protease trafficking, not a bound on lysis.

The rate is also not quite monotone — it recovers slightly at 44 h, because
NF54's lumen collapses from 2.74 to 1.12 fL there, raising `V_ref/V_DV` on
export and relieving the inhibition. That comes from the measured volume
schedule, not the inhibition term.
