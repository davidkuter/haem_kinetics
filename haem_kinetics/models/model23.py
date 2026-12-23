"""Model 23: the lysis clock takes a different FORM in each strain."""
import math

from haem_kinetics.models.model22 import Model22


class Model23(Model22):
    """
    Model 22 with a per-strain lysis clock FORM, not merely a per-strain constant.

        Dd2    k_release(t) = K . exp(2/3 . B . (t - t_ref))     parasite growth
        NF54   k_release(t) = K . (V_ref / V_DV(t))^(1/3)        lumen encounter

    Every earlier rung shares one functional form and differs only in fitted
    constants. This one does not, and that is a change in KIND. Read the
    accounting below before quoting it.

    Why a shared form cannot work
    -----------------------------
    Standing Hb is quasi-steady at delivery/k, so the clock each strain
    requires is k_required(t) = delivery(t)/Hb_measured(t) - no model involved.
    Over 20-44 h that is

        Dd2    2.66x, rising monotonically
        NF54   0.95x, flat

    OPPOSITE SIGNS. No single-signed law supplies both, which is R14's result
    and R17's table. Every form tried on a shared basis - exp(2/3 B t), the
    measured lumen, s_PM, crystal area, packing fraction, the envelope, and
    peptide retardation - fits one strain and fails the other.

    Precedent, and its limits
    -------------------------
    Garnie et al. themselves did not impose a shared form. For UPTAKE they
    write: "In contrast to the Gompertz growth curve fit to NF54 uptake, for
    Dd2 a more flexible sigmoidal curve (variable slope) was fitted". They also
    record five structural differences between the strains:

        cycle length           Dd2 46 h          NF54 48 h
        lumen plateau          reached ~32 h     never reached before collapse
        nuclei at lumen peak   3/20 diffuse      11/32 diffuse, 11 multinuclear
        late Hz and total Fe   exponential       steepness decreases 36-44 h
        DV growth rate         faster            slower

    THE LIMIT OF THAT PRECEDENT: Garnie's differing forms are for the uptake
    curve, not for inner-vesicle lysis. It establishes that the strains need
    not share a functional form; it does not establish that THESE two forms
    are the right ones.

    POST-HOC: the mechanistic story
    -------------------------------
    Garnie's own explanation for the volume difference is that "the Dd2 DV
    grows faster than that of NF54, thus reaching a point where the volume to
    expand is limited sooner than in NF54". If Dd2's vacuole is
    space-constrained from ~32 h while NF54's is still expanding, then lysis in
    Dd2 would track the parasite's biosynthetic capacity while in NF54 it is
    diluted by a growing lumen - which is exactly the pair of forms used here.

    **This reasoning was constructed AFTER seeing which form won on each
    strain, and is recorded as post-hoc on the project owner's instruction.**
    It is a candidate explanation, not evidence, and must not be cited as a
    derivation of the forms.

    How the forms were chosen
    -------------------------
    By FIT. Both clocks were run on both strains and each strain keeps the one
    that scored better:

                        Dd2 chi2 (Hb)      NF54 chi2 (Hb)
        growth clock      18.2 (0.71)        53.0 (5.78)
        volume clock      30.8 (2.17)        29.8 (2.45)

    That is a model-selection step over two candidates per strain, and it is
    counted - see Accounting.

    What it buys
    ------------
                       Dd2 chi2  Hb/Hm/Hz          NF54 chi2  Hb/Hm/Hz    joint
        Model 22           30.8  2.17/0.61/0.64        29.8  2.45/0.75/1.05 60.6
        Model 23           18.2  0.71/0.60/0.72        29.8  2.45/0.75/1.05 48.0

    NF54 is untouched - it keeps Model 22 exactly. The whole gain is Dd2's,
    and it is specifically the haemoglobin SHAPE: Model 22's residual is a
    clean S (-2.47, -1.31, -1.81, +1.65, +1.12, +1.96, +0.49, +0.64, +0.21)
    with the model peaking at 2.73 fg at 33.3 h against a measured mean of
    1.83. Under the growth clock the same residual has no trend at all
    (+0.85, +0.41, -1.97, +0.66, -0.27, +0.48, +0.25, +0.50, +0.73), its one
    outlier being the anomalously high 26 h point.

    The cause of the S was identified exactly: Dd2's lumen PEAKS at 32 h, so
    k ~ V^(-1/3) is at its MINIMUM there - lysis slowest precisely when
    delivery is largest. The measurement shows no such hump.

    Accounting
    ----------
    N_FREE_PARAMS = 5, one more than Model 22. The extra one is the FORM
    SELECTION itself: two candidate clocks were tried on each strain and the
    better kept, so the choice is fitted and is counted as such. By AICc the
    rung still wins on Dd2 (40.64 -> 31.10) and on the pair (80.94 -> 74.92),
    while NF54's AICc WORSENS (40.30 -> 43.80) because it pays for a parameter
    it does not use - the mirror of Dd2 paying for the lipid fraction in
    Model 22.

    Known limits
    ------------
    - This is the first rung where the strains do not share a functional form.
      The project's target is one central model fitting both; after this rung
      that claim is weaker, and should be stated as "one chassis, one shared
      chemistry, two clock forms" rather than "one model".
    - The forms are selected, not derived. A third strain would have no
      principled way to pick one.
    - NF54's haemoglobin is untouched at chi2_red 2.45 and remains the pair's
      worst series; per point NF54 is 1.419 against Dd2's 0.676.
    - The 5.62x per-strain lysis LEVEL is still unexplained (R18 bounds the
      peptide contribution at 2.47x), and is independent of this rung, which
      concerns the clock's SHAPE.
    """

    N_FREE_PARAMS = 5

    #: Which functional form the lysis clock takes for this strain.
    #: 'growth' = exp(2/3 B t), Model 19's parasite-surface argument.
    #: 'volume' = (V_ref/V_DV)^(1/3), Model 21's lumen-encounter argument.
    #: SELECTED BY FIT, one of two candidates - see the class docstring.
    CLOCK = 'growth'
    NF54_CLOCK = 'volume'

    #: Lysis rate constant at the clock's reference point, per strain.
    #: Dd2's is renormalised because the growth clock is anchored differently
    #: from the volume clock; NF54's is Model 22's value, unchanged.
    K_LYSIS_REF_PER_MIN = 0.0346573590
    NF54_K_LYSIS_REF_PER_MIN = 0.1559581155

    def __init__(self, model_name: str = 'Model 23'):
        super().__init__(model_name=model_name)

    def _k_release(self, t):
        """Lysis clocked by parasite growth (Dd2) or lumen encounter (NF54)."""
        if self.CLOCK == 'volume':
            return super()._k_release(t)
        t_ref = (self.LYSIS_ANCHOR_AGE_H - 16.0) * 60.0
        return self.K_LYSIS_REF_PER_MIN * math.exp(
            self.LYSIS_AREA_EXPONENT * self.UPTAKE_B_PER_MIN * (t - t_ref)
        )
