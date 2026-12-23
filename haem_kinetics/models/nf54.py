"""NF54 variants of the active models: a separate target, not a validation set.

Why NF54 is run separately
--------------------------
NF54 (chloroquine-sensitive) and Dd2 (chloroquine-resistant) are not the same
system with different noise. On the re-extracted Garnie tables they differ in
three measured ways, two of them large:

* **DV lumen trajectory.** NF54's aqueous lumen peaks at 40 h and 2.77 fL;
  Dd2's at 32 h and 3.70 fL (Garnie pHrodo workbooks, per-cell means). At 36 h
  Dd2 is already collapsing, 0.76 fL, while NF54 is still filling, 2.20 fL.
  A model cannot be run on the wrong strain's schedule.
* **Pool partition.** Mean share of each strain's own total Fe:

      strain    Hb %     Hm %     Hz %
      Dd2       3.52     5.82    90.66
      NF54      1.08     7.89    91.02

  Dd2 holds ~3.3x the haemoglobin and ~0.74x the free haem of NF54, while the
  haemozoin share is indistinguishable (Welch t = -0.62). The Hb:Hm ratio is
  0.62 in Dd2 against 0.14 in NF54, a 4.4-fold difference (t = +5.58). So both
  strains convert the same fraction of their iron to crystal, but hold it in
  different pools on the way.
* **Delivery.** Fitting the sanctioned uptake law to each strain's own
  cumulative DV inventory gives NF54 A = 7.5721 fg, B = 1.068620e-3 /min
  against Dd2's 7.0746 / 1.016546e-3 - NF54 starts higher and accelerates
  faster. Both are SEM-weighted; see docs/transport_calibration.md for the
  one- versus two-phase model selection that retained this form.

The partition difference is the interesting one and is consistent with a
resistance phenotype: a CQ-resistant parasite that keeps iron as haemoglobin
and minimises its standing free-haem pool offers chloroquine less
Fe(III)PPIX to complex. This module does not test that claim. Two cautions
against reading it as established: the comparison is drug-free, so it is a
constitutive difference rather than a drug response; and PfCRT's effect on DV
physiology could produce the same partition as a side effect, with no
adaptive direction implied.

What is shared and what is not
------------------------------
Shared, because it is chemistry rather than strain: every rate law and every
rate constant (k_hz, protease kcat/Km, oxidation, lipid partition), the
seed, the scoring machinery, and `s_PM(t)` - the plasmepsin blot is itself
NF54 data, so if anything it is the Dd2 runs that borrow it.

Strain-specific, because each is measured per strain: the DV volume schedule,
the fractionation target, and the delivery constants A and B. A and B are the
uptake parameters this project explicitly sanctions fitting, and they are
refitted here to NF54's own inventory rather than carried over.

Host Fe budget
--------------
The budget is positioned in a DISTRIBUTION, not under a hard ceiling
(changed 2026-12-23). Treating the adult reference ranges as central 95 %
intervals gives red-cell iron of 105.98 +/- 6.66 fg per cell. Each strain is
quoted by where it sits:

    Dd2  (34.0, 90.0)   = the population MEAN,  105.98 fg
    NF54 (37.3324, 100) = mean + 3.5 SD,        129.29 fg

NF54 previously sat at (36, 100) = 124.68 fg, which the old framing called
"the ceiling" but which is really mean + 2.81 SD. That bound ~20 min before
the last timepoint: the host was exhausted, uptake switched off, and standing
Hb fell 0.924 -> 0.179 fg between 43.67 and 44.00 h. The cliff was an artefact
of the budget binding, and it cost 11.6 chi2 - Model 21 NF54 goes 88.6 -> 77.0
and Model 19 110.6 -> 97.5 once it is gone.

The score SATURATES above the threshold (126.4, 127.3, 129.5 and 133.0 fg all
give 77.01 exactly), so this is not a tuned value: the admissible band runs
from the model's own demand, 126.16 fg, to the assay's error on the measured
44 h inventory, 119.49 + 13.20 = 132.69 fg, and every value in it gives one
identical answer. 3.5 SD sits mid-band. 3.0 SD (125.96 fg) is NOT enough.

What this does not fix: the measured MEAN consumption, 119.5 fg, still exceeds
the MEAN cell content, 105.98 fg. A population mean cannot do that, so the
absolute fg/cell over-read at late timepoints is unresolved. See
Constants.STRAIN_RBC_INDICES for the full accounting and for the Egan 2002
measurement that makes the face-value reading contradictory.

The conclusion is not that NF54 parasites eat more. It is that the assay's
ABSOLUTE fg/cell over-read at late timepoints; the percentages Garnie lead
with are not in question.

Raising the budget removes a confounder and fixes nothing on its own: NF54
free-haem chi2_red falls from 30.8 to 8.8, while Hb stays at ~1290 across every
budget from 88.7 to 174.5 fg. The partition failure is not a budget artefact.
(That scan predates the move to mean + 3.5 SD and used the lysis anchor left at
Dd2's 38 h; it remains the reason the budget is not treated as a fix.)

Partition, resolved
-------------------
That Hb of ~1290 was measured with the lysis anchor left at Dd2's 38 h. It is
not a property of the model: the anchor had only ever been scanned down to
22 h, and NF54's optimum is near -9 h. Carried as an explicit relative lytic
capacity (NF54_LYSIS_CAPACITY_REL = 6.7727 on the shared 38 h anchor, which is
the same thing), NF54 scores chi2 109.0 with Hb/Hm/Hz 5.76/8.69/1.11, and the
two strains together score 127.8. The capacity itself is UNMEASURED and
labelled provisional - see Model19.LYSIS_CAPACITY_REL - so the strain
difference is parameterised, not explained. Free haem (8.69) is now NF54's
worst series rather than Hb.

"""
from haem_kinetics.models.model16 import Model16
from haem_kinetics.models.model17 import Model17
from haem_kinetics.models.model17b import Model17b

#: NF54 delivery: chi^2 fit of T(t) = A exp(B t) to its own cumulative DV
#: inventory at the seven measured ages, each weighted by its own SEM.
#: chi2 = 8.161 on 5 dof (chi2_red 1.632, p = 0.148) - no evidence that the
#: single exponential is the wrong form. REWEIGHTED 2026-12-23 from
#: A = 8.5753, B = 1.017497e-3, which minimised unweighted residuals on
#: log T and so ignored SEMs spanning 2.0-13.2 fg; see model16.py and
#: docs/transport_calibration.md. A and B are anti-correlated (r = -0.981):
#: quote the pair, not either alone.
NF54_UPTAKE_A_FG = 7.5721
NF54_UPTAKE_B_PER_MIN = 1.068620e-3

#: NF54 carries wild-type pfcrt. Shafik 2020 Fig. 4a uses PfCRT3D7 as the
#: reference isoform and 3D7 is a clone of NF54, so NF54 is the 100 % arm and
#: Dd2's 40.5 +- 0.8 % (n = 5) is the measured deficit.
NF54_PFCRT_ACTIVITY = 1.0

#: NF54 inner-vesicle lytic capacity, relative to Dd2 (Model 19 and later).
#: PROVISIONAL AND UNMEASURED - see Model19.LYSIS_CAPACITY_REL. Fitted to
#: NF54's own fractionation table on the shared 38 h anchor; equivalently an
#: anchor age of -9 h, which is why the capacity form is used instead.
NF54_LYSIS_CAPACITY_REL = 6.7727



def as_nf54(cls, model_name=None):
    """Return `cls` reconfigured for NF54: volume schedule, budget, target.

    Delivery is refitted where the model exposes the Garnie exponential
    constants (Model 12b and later). Earlier rungs parameterise uptake through
    `f_exp`, whose coefficients were fitted to Dd2; those are NOT refitted
    here, so an NF54 run of an early rung shows that rung's chemistry on NF54's
    organelle and target while still being fed at the Dd2 rate. That is a
    like-for-like view of the chemistry, not a fair test of the early rung, and
    figures built from it should be read accordingly.
    """
    attrs = {'STRAIN': 'NF54'}
    if hasattr(cls, 'UPTAKE_A_FG') and hasattr(cls, 'UPTAKE_B_PER_MIN'):
        attrs['UPTAKE_A_FG'] = NF54_UPTAKE_A_FG
        attrs['UPTAKE_B_PER_MIN'] = NF54_UPTAKE_B_PER_MIN
    if hasattr(cls, 'CLOCK'):
        # Model 23 onward: the lysis clock's FORM is per strain, not just its
        # constant. See Model23.CLOCK.
        attrs['CLOCK'] = getattr(cls, 'NF54_CLOCK', cls.CLOCK)
    if hasattr(cls, 'VOL_FRACT_LIP'):
        # Model 22 onward: the DV lipid fraction is a per-strain measurement,
        # not a shared constant. See Model22.VOL_FRACT_LIP.
        attrs['VOL_FRACT_LIP'] = getattr(
            cls, 'NF54_VOL_FRACT_LIP', cls.VOL_FRACT_LIP)
    if hasattr(cls, 'K_LYSIS_REF_PER_MIN'):
        # Model 21 onward states lysis as ONE fitted rate per strain rather
        # than a base constant times a ratio; see Model21.K_LYSIS_REF_PER_MIN.
        attrs['K_LYSIS_REF_PER_MIN'] = getattr(
            cls, 'NF54_K_LYSIS_REF_PER_MIN', cls.K_LYSIS_REF_PER_MIN)
    if hasattr(cls, 'LYSIS_CAPACITY_REL'):
        # A rung may fit its own NF54 capacity (Model 20 does, because the
        # peptide term changes what the capacity has to absorb). Its own value
        # wins over the module default.
        attrs['LYSIS_CAPACITY_REL'] = getattr(
            cls, 'NF54_CAPACITY_REL', NF54_LYSIS_CAPACITY_REL)
    name = f'{cls.__name__}NF54'
    variant = type(name, (cls,), attrs)
    variant.__doc__ = f'{cls.__name__} on NF54 (see nf54.as_nf54).'
    if model_name is not None:
        original_init = variant.__init__

        def __init__(self, *a, **kw):
            kw.setdefault('model_name', model_name)
            original_init(self, *a, **kw)
        variant.__init__ = __init__
    return variant


class _NF54Mixin:
    """Strain switch plus NF54's own delivery calibration.

    `STRAIN` drives the volume schedule, the Fe budget and the scoring target
    through KineticsModel and ExperimentalData; A and B are refitted here.
    """

    STRAIN = 'NF54'

    # SEM-weighted chi^2 fit of T(t) = A exp(B t) to the NF54 cumulative DV
    # inventory (Hb + Hm + Hz) at the seven measured ages, t in minutes from
    # invasion. Kept in step with NF54_UPTAKE_A_FG / NF54_UPTAKE_B_PER_MIN.
    UPTAKE_A_FG = NF54_UPTAKE_A_FG
    UPTAKE_B_PER_MIN = NF54_UPTAKE_B_PER_MIN


class Model16NF54(_NF54Mixin, Model16):
    """Model 16 chemistry on NF54's volume schedule, budget and target."""

    def __init__(self, model_name: str = 'Model 16 (NF54)'):
        super().__init__(model_name=model_name)


class Model17NF54(_NF54Mixin, Model17):
    """Model 17 chemistry on NF54."""

    def __init__(self, model_name: str = 'Model 17 (NF54)'):
        super().__init__(model_name=model_name)


class Model17bNF54(_NF54Mixin, Model17b):
    """Model 17b chemistry on NF54."""

    def __init__(self, model_name: str = 'Model 17b (NF54)'):
        super().__init__(model_name=model_name)
