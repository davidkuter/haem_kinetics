# Model 18 / 18b — the crystal-surface haem reservoir

What is integrated, term by term, with the provenance of every constant.
Companion to `../rejected_hypotheses.md` (which records *why* each was tried and what
survived).

Plots: `examples/model18.png`, `examples/model18b.png` (`python examples/run.py`).

Code: `haem_kinetics/models/model18.py`, `haem_kinetics/models/surface.py`.
Tests: `haem_kinetics/tests/test_models/test_model18.py`.

---

## 1. The one-sentence version

**Model 18** is Model 16 with the bulk-lipid haem reservoir deleted and replaced by
a non-crystalline haem layer on the haemozoin crystal faces, whose size is slaved
to crystal *mass*.

**Model 18b** is Model 18 with one further change: the mature inner-vesicle lysis
half-life is fitted (18 min) inside Klemba's published upper bound of 20 min,
instead of being pinned at that bound.

Everything else — delivery, protease kinetics, oxidation, crystallisation rate
law, the DV volume schedule, host mass balance, the scoring map — is inherited
unchanged from Model 16.

---

## 2. The chassis Model 18 inherits (unchanged from Model 16)

Model 18 subclasses `Model16`, so it inherits the Model 16 → 12a → 7 → 6 → 5 → 4b
→ 3 → 2b → 2a → 1 chain. Nothing in that chain is retuned.

| Component | Form | Source |
|---|---|---|
| Delivery | `v_up = A·B·exp(B·t_abs)`, absolute (not ∝ remaining host), truncated only when the host pool is spent | `A = 7.9471 fg`, `B = 9.62985e-4 /min` **fitted** to the Garnie Dd2 cumulative DV Fe series, R² = 0.990 |
| Inner-vesicle Hb (HTV) | cargo appears in HTV, lyses into the lumen at `k_release(t)` | Milani/Elliott HTV morphology; `k_htv_release = ln2 / 20 min` |
| Lysis clock | `k_release(t) = (ln2/20 min) · s_PM(t)` | Klemba t½ ≤ 20 min; `s_PM` from the Garnie Fig. 3 plasmepsin blot |
| Enzyme schedule | `[E](t) = s_PM(t) · n_E / V_DV(t)` | PaxDB abundances; same blot |
| Hb proteolysis | Michaelis–Menten on the native tetramer, PM I / PM II / FP-2 summed | Banerjee 2002 / Goldberg ordered pathway |
| Fe(II) → Fe(III) | `k_ox·[Fe2]·[O2]`, `k_ox = 1.938e5 /M/min`, `[O2] = 1 mM` | literature |
| Fe(III) → Fe(II) | `k_red·[Fe3]·[O2⁻]`, `k_red = 1.8e-7`, `[O2⁻] = 0` | literature; the reverse term is currently inert |
| Crystallisation | `dn_Hz/dt = k_hz·[Fe(III)PPIX]_aq·V_DV(t)`, `k_hz = 0.12 /min` | Myburgh Model 3 eq. 4.53, **aqueous** substrate at the lipid–water interface |
| Lumen volume | Garnie Dd2 pHrodo schedule: Gompertz to 32 h (A = 3.7 fL), linear join to 36 h, linear collapse to 0 at 46 h; `V_DV(16 h) = 0.0095 fL` | Garnie *Commun. Biol.* 2025 |
| Dilution | every lumen species carries `−[X]·V̇/V` (chain rule for `C = n/V`) | bookkeeping |
| Host | `d[Hb]_RBC/dt = −v_up·V_DV(t)/V_RBC`; total Fe budget 105.976 fg/cell | mean-cell MCHC |
| Integrator | `solve_ivp`, BDF, `rtol = 1e-8`, `atol = 1e-12` | numerics, not model content |

Run convention: `t` in minutes from 16 h post-invasion; `age = 16 + t/60`;
standard call `run(t=[0,1700], init=[0.018, 0.0, 0.0, 0.36], t_eval=range(0,1700,20))`.

---

## 3. What Model 18 changes

### 3.1 The lipid reservoir is removed, not retuned

Models 7–17 hold assayable free haem in a bulk neutral-lipid pool in rapid
equilibrium with the aqueous pool:

```
exchange = k_lipid_exchange · ( [Fe3]_aq − [Fe3]_lip / k_eff )
k_eff    = f(vol_fract_lip = 0.016, K_partition = 398) = 6.50
```

Model 18 overrides `_exchange_rate()` to return **0**. `conc_fe3pp_lip` is kept in
the state vector as a permanently-zero component so the layout stays comparable
with Models 7–17; it is not a tuned-down reservoir, it is a dead one.

### 3.2 The new state: a surface layer slaved to crystal mass

A seventh DV species `conc_fe3pp_ads` is inserted between `conc_fe3pp_lip` and
`conc_hz`:

```
DV_SPECIES = [conc_hb_htv, conc_hb_dv, conc_fe2pp,
              conc_fe3pp_aq, conc_fe3pp_lip, conc_fe3pp_ads, conc_hz]
```

governed by

```
dn_ads/dt = f_mono · dn_Hz/dt          (+ the usual dilution term)
```

so that `n_ads = f_mono · n_Hz` holds identically for all `t`. The haem is drawn
from the aqueous pool, so the aqueous balance picks up a `(1 + f_mono)` sink:

```
d[Fe3]_aq/dt = ox_rate
             − k_red·[Fe3]_aq·[O2⁻]
             − (1 + f_mono)·k_hz·[Fe3]_aq
             − [Fe3]_aq·V̇/V
```

**The crystallisation rate law itself is untouched** — `dn_Hz/dt` is still
`k_hz·[Fe3]_aq·V_DV(t)` with the literature `k_hz`. The `(1 + f_mono)` factor is
not a new rate constant; it is the statement that growing one unit of crystal
also consumes the haem that lands on its new surface.

### 3.3 Initial condition: the monolayer is partitioned *out of* the seed

The 16 h seed (`init[3] = 0.36`) is the DV haem inventory already present. The
surface haem is part of that inventory, not extra:

```
Hz(0)  = seed / (1 + f_mono)
ads(0) = f_mono · Hz(0)
```

This keeps seeded DV Fe at **21.109 fg**, bit-identical to Models 17 and 17b, so
the comparison is like-for-like. (Getting this wrong matters: seeding `ads = 0`
makes the ratio climb from ~1 % — an initial-condition artifact that blew Hm
χ²_red to 70–140. Seeding it *on top of* the crystal injects ~1.1 fg of Fe and
biases Hz high, runs-test p = 0.039.)

Because `f_mono` is needed before the base constructor seeds the states, it is
computed **before** `super().__init__()`.

### 3.4 The amplitude `f_mono`

For a brick w × w × L of fixed habit:

```
f_mono = n_surface / n_bulk = (V_cell / A_face) × (N_f / n_cell) × (2/L + 4/w)
```

- `V_cell = 1.4158 nm³` — Pagola *et al.*, *Nature* 404:307 (2000), β-haematin
  triclinic P-1, a = 12.196, b = 14.684, c = 8.040 Å, α = 90.22°, β = 96.80°,
  γ = 97.92°, 2 haem (one cyclic dimer) per cell.
- `A_face = A{100} = 118.06 Å²` is the default. `A{010} = 97.37 Å²` differs by
  **21.3 %**, so the face choice is part of the amplitude uncertainty, not a detail.
- `N_f / n_cell = 2/2 = 1` is a **coverage assumption** (one unit-cell-thick
  layer, d₁₀₀ = 1.199 nm), not a cancellation. Flat-lying monomers at ~1.4 nm²
  per haem would be ~0.42× this.
- `w = 91 nm`, aspect 10:1 → **`f_mono` = 5.535 %**.

`f_mono` is **one free parameter**, counted as one, with **no literature
bracket**. See §6 for what was withdrawn here.

### 3.5 The assay map

```
FREE_HAEM_COLS = [conc_fe3pp_aq, conc_fe3pp_lip, conc_fe3pp_ads]
assay Hb = conc_hb_htv + conc_hb_dv
assay Hz = conc_hz
```

Combrinck 2015 takes the sonicated pellet up in SDS + pyridine and reads the
Fe(III)PPIX-bis-pyridine complex; only the SDS-insoluble residue is dissolved in
NaOH and counted as haemozoin. **This mapping requires the surface layer to be
non-crystalline** — a disordered outer layer, which SDS/pyridine solubilises. It
is *not* consistent with the layer being ordered β-haematin, which is
SDS-insoluble by the assay's own construction and would report as Hz. That is an
assumption, stated as one.

---

## 4. What Model 18b changes on top of Model 18

One line:

```
k_release(t) = (ln2 / 18 min) · s_PM(t)      instead of  (ln2 / 20 min) · s_PM(t)
```

Klemba's 20 min is an **upper bound** on inner-vesicle lysis, not a measured
value, so the mature anchor is legitimately free inside it. R4 (`../rejected_hypotheses.md`) established
that the blot *shape* is right and only the anchor is in question.

On the lipid reservoir this did not work: fitting the anchor traded Hb against Hm
with no interior optimum satisfying both. With the surface pool the trade is
gone — Hm is nearly independent of the clock (χ²_red 1.06–1.34 across
t½ = 10–20 min, against 4.92 → 1.83 before) — so the anchor is free to serve Hb
alone. That is why Model 18b exists only in this family.

`N_FREE_PARAMS = 4` (A, B, w, t½).

**Model 18b** is a third variant: Model 18 with Model 17b's fitted lysis fraction
`k_release = k_Klemba·(f + (1−f)·s_PM)`, f = 0.5, k = 4. It fits slightly worse
than Model 18b on a parameter with no bound at all, and its `f` damps the blot dip
that distinguishes the two reservoirs — so it is recorded as an upper bound, not
as support.

---

## 5. Results

### 5.1 Scorecard (27 points: Hb, Hm, Hz × 9 ages)

| model | χ² | k | AICc | BIC | Hb / Hm / Hz χ²_red |
|---|---|---|---|---|---|
| Model 16 | 60.92 | 2 | 65.42 | 67.51 | 1.63 / 4.92 / 0.22 |
| Model 17 | 50.24 | 2 | 54.74 | 56.83 | 3.41 / 1.83 / 0.34 |
| Model 17b | 32.78 | 3 | 39.82 | 42.67 | 1.03 / 2.32 / 0.30 |
| **Model 18** | **26.94** | **3** | **33.99** | **36.83** | 1.63 / 1.14 / 0.22 |
| Model 18b | 22.28 | 4 | 32.10 | 35.46 | 1.03 / 1.17 / 0.28 |
| **Model 18b** | **19.10** | **4** | **28.92** | **32.29** | 0.75 / 1.13 / 0.24 |

Model 18 beats Model 17b at the same parameter count and carries no fitted
dimensionless fraction.

### 5.2 The pool tracks crystal mass, not crystal surface area

SEM-weighted least squares of `Hm = c·Hz^p` on **all nine** ages:

| p | interpretation | χ² (8 dof) | c |
|---|---|---|---|
| **1** | constant habit, **growing crystal number** | **6.6** | 0.0642 |
| 2/3 | fixed number, growing crystals | 28.2 | 0.1893 |
| 1/2 | — | 50.4 | 0.3225 |

So the habit is near-constant and the crystal *number* grows: continuous
nucleation through the trophozoite stage.

### 5.3 The discriminator is the 24 h blot dip, not flatness

The lipid pool is proportional to instantaneous aqueous haem, i.e. to the
haem-release **flux**; the surface pool to accumulated crystal **mass**. Both
predict a flat Hm/Hz ratio (Model 17's lipid pool: CV 1.3 %), so flatness does
not discriminate. They separate only where the flux is not smooth — the 23 % dip
in the plasmepsin blot at 24 h.

Optimum against optimum, **both amplitudes free**, at equal k = 3:

| chassis | bulk lipid | surface pool | gap |
|---|---|---|---|
| Model 16 (measured `s_PM` clock) | 40.65 (K = 450) | **26.94** (w = 91 nm) | **13.7** |
| Model 17b (fitted f = 0.5) | 23.46 (K ≈ 431) | 21.08 (w ≈ 93 nm) | 2.4 |

On Model 16's chassis the gap is resolvable; on 17b's it is not, because 17b's
fitted `f` exists precisely to damp the blot dip.

### 5.4 Conservation and sanity

- Total Fe constant at 105.9756–105.9757 fg (drift ~0.08 ag) for every variant.
- No negative species anywhere in `t = [0, 1700]`.
- `n_ads/n_Hz` constant to 1e-16, equal to `f_mono` exactly.
- Model 18's assay-Hb trajectory is identical to Model 16's to < 1e-6 fg — the
  reservoir has no back-action on haemoglobin, so **the entire gain is in Hm**.
- Model 18 is not a relabel of Model 16: Hm moves > 2.0 fg, Hz by 1.02 fg (1.1 %).
- Removing the `(1 + f_mono)` back-action (mass balance deliberately broken, for
  diagnosis only) moves Hz 4.0 % and χ² 3.7 — genuine feedback, but small; most
  of the effect is the amplitude term `f·n_Hz`.
- 93 tests pass.

---

## 6. What is **not** established

- **That the reservoir is specifically a crystal-surface layer.** The evidence
  supports a *mass-proportional* reservoir. A surface layer is one mechanism that
  produces one; it is not the only one.
- **The amplitude.** `f_mono` is a free parameter with no literature bracket: the
  coverage assumption moves it > 2×, the face choice 21 %, and no defensible
  habit measurement has been read.
- **The ordering of the layer.** §3.5's assay mapping requires it to be
  disordered; nothing here shows that it is.

**Withdrawn claims** (all were in earlier drafts, all failed on checking):

1. A "published bracket" of 4.89–10.07 % from the Kapishnikov SI. The
   "20 crystals with dimensions 500×50×50 nm³" is a *hypothetical* inside an
   in-vitro rate conversion in buffer-saturated octanol, and V(Hz) = 2.13e8 nm³ is
   cell 8's segmented volume with no crystal count given. The two numbers were
   never about the same objects.
2. "The surface amplitude is better sourced." Backwards: `K_partition = 398` is
   10^2.6 from Hoang's **measured** logP; the optimum K = 450 is logP 2.653,
   inside ±0.1. The lipid amplitude has the better bracket; the surface pool has
   none.
3. "It predicts the flatness of the ratio." Empty — Model 17 already does.
4. The unweighted CV-of-ratio statistic. It favours p = 1 only if the 23 h point
   is dropped, and 23 h is the series' *largest* ratio. On all nine points it
   reverses (23.3 % vs 19.9 %). Pinned by a test so it cannot return.
5. Kapishnikov's 13 ± 8 mM non-crystalline haem as support. Their SI defines it
   as iron "within the DV but away from the hemozoin crystals", with the rest
   assigned to Fe(Hz) by subtraction — a layer *on* the crystal faces falls in
   their Fe(Hz). (Citation also corrected: *Sci. Rep.* **7:7610**,
   doi 10.1038/s41598-017-06650-w.) Note this repo reads the same sentence as
   undigested haemoglobin at `docs/model_interpretation.md:264`; both readings
   cannot hold.

**Also established along the way:** `K_partition = 398` is not its own
reservoir's optimum (450 is), so 11–20 χ² units of the ladder's standing residual
were a reservoir-amplitude error rather than a kinetic defect. Propagated into
`docs/models/model7.md` and `docs/models/model12.md`.

---

## 7. Open

- The **Hb side is untouched**: the +0.94 fg bump at 25.3 h is intact and
  unexplained, and Model 18b reaches Hb χ²_red 0.75 only by fitting the lysis
  anchor. Hb is the one series still carrying a calibrated parameter.
- The 32 h / 35 h Hm step (obs 2.49 → 3.88 fg) is steeper than any smooth
  production curve and survives in every model on either family (~2σ, ~1.6σ).
- Reading **Kapishnikov *PNAS* 109:11188 (2012)** (cryo-TEM/tomography) or
  Noland/Pisciotta for a real measured habit is the single change that would most
  strengthen Model 18 — it would convert `f_mono` from free to bracketed.
- A **chloroquine-treated fractionation series** would separate the two
  reservoirs independently of the blot dip.

---

## 8. Figures

Standard three-panel plots from `python examples/run.py`, same as every other
model in the repo: `examples/model18.png`, `examples/model18b.png`. Left panel Hb / Hm pools against the Garnie points,
middle Hz, right the total-Fe conservation check against the 106 fg budget.
