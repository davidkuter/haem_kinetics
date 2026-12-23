# Model 23 — the lysis clock takes a different form in each strain

![Model 23](../../examples/model23.png)

**Code:** [`haem_kinetics/models/model23.py`](../../haem_kinetics/models/model23.py)
**Up:** [Active models](../models.md) · **Prev:** [Model 22](model22.md)

## The change

```
Dd2    k_release(t) = K · exp(⅔ · B · (t − t_ref))     parasite growth
NF54   k_release(t) = K · (V_ref / V_DV(t))^(1/3)      lumen encounter
```

Every earlier rung shares one functional form and differs only in fitted
constants. **This one does not.** That is a change in kind, and the rest of this
page is about whether it is earned.

## Why a shared form cannot work

Standing Hb is quasi-steady at delivery/`k`, so the clock each strain requires
is `k_required(t) = delivery(t) / Hb_measured(t)` — no model integrated. Over
20–44 h:

| | required |
|---|---|
| **Dd2** | **2.66×, rising monotonically** |
| **NF54** | **0.95×, flat** |

**Opposite signs.** Every form tried on a shared basis — `exp(⅔Bt)`, the
measured lumen, `s_PM`, crystal area, packing fraction, the envelope, peptide
retardation — fits one strain and fails the other (R14, R17, R19, R22).

## Precedent, and its limits

Garnie *et al.* did not impose a shared form either. On uptake:

> *"In contrast to the Gompertz growth curve fit to NF54 uptake, for Dd2 a more
> flexible sigmoidal curve (variable slope) was fitted."*

They also record five structural differences:

| | Dd2 | NF54 |
|---|---|---|
| cycle length | **46 h** | 48 h |
| lumen plateau | reached ~32 h | never reached before collapse |
| nuclei at lumen peak | 3/20 diffuse | 11/32 diffuse, 11 multinuclear |
| late Hz and total Fe | exponential throughout | steepness decreases 36–44 h |
| DV growth rate | faster | slower |

**The limit of that precedent:** Garnie's differing forms are for the *uptake*
curve, not for inner-vesicle lysis. It establishes that the strains need not
share a functional form. It does **not** establish that *these two* forms are
the right ones.

## Post-hoc: the mechanistic story

Garnie's own explanation for the volume difference is that *"the Dd2 DV grows
faster than that of NF54, thus reaching a point where the volume to expand is
limited sooner than in NF54."* If Dd2's vacuole is space-constrained from ~32 h
while NF54's is still expanding, lysis in Dd2 would track biosynthetic capacity
while in NF54 it is diluted by a growing lumen — exactly the pair of forms used
here.

> **This reasoning was constructed *after* seeing which form won on each strain,
> and is labelled post-hoc at the project owner's instruction.** It is a
> candidate explanation, not evidence, and must not be cited as a derivation.

## How the forms were chosen: by fit

| | Dd2 χ² (Hb) | NF54 χ² (Hb) |
|---|---|---|
| growth clock | **18.2 (0.71)** | 53.0 (5.78) |
| volume clock | 30.8 (2.17) | **29.8 (2.45)** |

Two candidates per strain, each keeping the better. That is a model-selection
step and it is counted — see [Accounting](#accounting).

## What it buys

| | Dd2 χ² | Hb/Hm/Hz | NF54 χ² | Hb/Hm/Hz | joint |
|---|---|---|---|---|---|
| Model 22 | 30.8 | 2.17 / 0.61 / 0.64 | 29.8 | 2.45 / 0.75 / 1.05 | 60.6 |
| **Model 23** | **18.2** | **0.71** / 0.60 / 0.72 | 29.8 | 2.45 / 0.75 / 1.05 | **48.0** |

**NF54 is untouched** — same clock, same constants as Model 22. The whole gain
is Dd2's, and specifically its haemoglobin **shape**:

| age | 20 | 23 | 26 | 29 | 32 | 35 | 38 | 41 | 44 | trend |
|---|---|---|---|---|---|---|---|---|---|---|
| Model 22 z | −2.47 | −1.31 | −1.81 | +1.65 | +1.12 | +1.96 | +0.49 | +0.64 | +0.21 | **S-shape** |
| Model 23 z | +0.85 | +0.41 | −1.97 | +0.66 | −0.27 | +0.48 | +0.25 | +0.50 | +0.73 | none |

The cause of the S was identified exactly: **Dd2's lumen peaks at 32 h, so
`k ∝ V^(−1/3)` is at its minimum there** — lysis slowest precisely when delivery
is largest, producing a model peak of 2.73 fg at 33.3 h against a measured mean
of 1.83. The measurement shows no such hump.

## Accounting

`N_FREE_PARAMS = 5`, one more than Model 22. The extra parameter **is the form
selection**: two candidate clocks were tried per strain and the better kept, so
the choice is fitted and counted as such.

| AICc | Model 22 | Model 23 |
|---|---|---|
| Dd2 | 40.64 | **31.10** |
| NF54 | **40.30** | 43.80 |
| joint | 80.94 | **74.92** |

NF54's AICc *worsens* because it pays for a parameter it does not use — the
mirror of Dd2 paying for the lipid fraction in Model 22.

## Known limits

- **This is the first rung where the strains do not share a functional form.**
  The project's target is one central model fitting both; after this rung that
  claim should be stated as *"one chassis, one shared chemistry, two clock
  forms"* rather than *"one model"*.
- The forms are **selected, not derived**. A third strain would have no
  principled way to pick one.
- NF54's haemoglobin is untouched at χ²_red 2.45 and remains the pair's worst
  series. Per point, NF54 is **1.419** against Dd2's **0.676** — they do not
  score alike.
- The 5.62× per-strain lysis **level** is still unexplained (R18 bounds the
  peptide contribution at 2.47×). That is independent of this rung, which
  concerns the clock's **shape**.
