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

Known problem, left visible
---------------------------
NF54's measured total reaches 119.5 fg Fe/cell at 44 h, 12.8 % above the
106 fg mean-cell budget. The host therefore runs out before the last
timepoint and these models will show a late Hz shortfall. That is not patched
(see Constants.STRAIN_MCHC_G_PER_DL): raising MCHC to make the book balance
would be fitting a host to a discrepancy whose cause is unknown.
"""
from haem_kinetics.models.model16 import Model16
from haem_kinetics.models.model17 import Model17
from haem_kinetics.models.model17b import Model17b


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
