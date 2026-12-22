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
  cumulative DV inventory gives NF54 A = 8.5753 fg, B = 1.017497e-3 /min
  against Dd2's 9.0257 / 9.145697e-4 - NF54 starts lower and accelerates
  faster.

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
NF54's measured total reaches 119.5 fg Fe/cell at 44 h, which the
population-mean 106 fg host cannot supply - the parasite cannot internalise
iron the cell does not contain. NF54 therefore uses MCHC 36 g/dL and MCV
100 fL (124.7 fg), the top of the adult reference range and the smallest
in-range value that accommodates the measurement; Dd2 keeps the mean
(34, 90). See Constants.STRAIN_RBC_INDICES.

This removes a confounder rather than fixing anything: freeing the host drops
NF54 free-haem chi2_red from 30.8 to ~16, and leaves Hb at ~1290 across every
budget from 88.7 to 174.5 fg. The partition failure below is not a budget
artefact.

"""
from haem_kinetics.models.model16 import Model16
from haem_kinetics.models.model17 import Model17
from haem_kinetics.models.model17b import Model17b

#: NF54 delivery, least squares of T(t) = A exp(B t) to its own cumulative DV
#: inventory at the seven measured ages. R^2 = 0.979 on log T.
NF54_UPTAKE_A_FG = 8.5753
NF54_UPTAKE_B_PER_MIN = 1.017497e-3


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

    # Least-squares fit of T(t) = A exp(B t) to the NF54 cumulative DV
    # inventory (Hb + Hm + Hz) at the seven measured ages, t in minutes from
    # invasion. R^2 = 0.979 on log T, against 0.933 for the Dd2 fit.
    UPTAKE_A_FG = 8.5753
    UPTAKE_B_PER_MIN = 1.017497e-3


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
