"""Model 22: the DV lipid fraction measured per strain, not shared."""
from haem_kinetics.models.helpers import lipid_over_aq_ratio
from haem_kinetics.models.model21 import Model21


class Model22(Model21):
    """
    Model 21 with each strain's own DV lipid volume fraction.

    The single change is one constant, `vol_fract_lip`, which stops being
    shared between the strains.

    Why the shared value was wrong
    ------------------------------
    `vol_fract_lip = 0.016` is not a measurement. Myburgh's thesis S4.4.3.2
    (data/Myburgh_Heme models chapter.pdf) builds it as:

        Pisciotta's lipid:heme = 0.15:1, measured on sucrose-purified
        haemozoin from **3D7**, applied to **77 fg** of Fe - the thesis's
        **NF54** consumption figure, chosen because 3D7 is closer to CQS NF54
        than to CQR Dd2 - giving 0.0898 fL of lipid, divided by **5.6 fL**,
        Gligorijevic's **Dd2** DV volume at 32 h.

    So it divides NF54's lipid AMOUNT by Dd2's DV VOLUME, with the lipid:heme
    ratio itself from a third strain. That mixing was unavoidable at the time:
    no per-strain DV volume series existed, so a single borrowed value had to
    stand in for both. The thesis is explicit that constancy is an assumption -
    "it will be assumed that this lip:aq ratio remains the same throughout the
    life-cycle" - and the project owner confirms the number as an initial
    estimate by Egan, Myburgh and himself.

    What our own data says
    ----------------------
    The fraction is recoverable per timepoint without fitting. Free haem is a
    pure flux pool in both strains (no reservoir; see the F1 entry in
    docs/rejected_hypotheses.md), so its residence time is

        tau(t) = Hm_measured(t) / delivery(t),   tau = (1 + k_eff)/k_hz

    and `k_eff = lipid_over_aq_ratio(vol_fract_lip, K_partition)` inverts to
    give `vol_fract_lip` at each age, with errors propagated from the Hm SEM.

    **Constancy is confirmed, and it is not trivial.** The measured lumen
    swings 5.3x across the Dd2 window and 11.1x across NF54's, yet the recovered
    fraction shows no trend at all: adding a linear term buys dchi2 = 0.08 (Dd2)
    and 1.48 (NF54). A constant fits at chi2_red 0.46 and 0.75. The lipid volume
    therefore tracks the DV volume, which is what a *fractional* volume means -
    so Myburgh's assumption holds, now tested against a measured schedule
    rather than asserted from a single borrowed point.

    **The strains differ.**

        Dd2    0.01414 +/- 0.00090
        NF54   0.01895 +/- 0.00061
        ratio  1.340 +/- 0.096        -> 3.6 sigma from equal

    Cross-checked against a full-model chi2 scan, which makes no quasi-steady
    approximation: it returns the SAME ratio, 1.34, and a uniform 10% higher
    level in both strains - the expected signature of the approximation, since
    production lags delivery through the Hb and Fe(II) steps. Correcting for
    that uniform factor gives Dd2 0.0156 and NF54 0.0208, so Dd2 keeps 0.0160
    (unchanged, inside its error) and only NF54 moves.

    Shipped values
    --------------
        Dd2   0.0160   unchanged from Model 21
        NF54  0.0208   1.30x Dd2

    What it buys
    ------------
                      Dd2 chi2   Hb/Hm/Hz        NF54 chi2  Hb/Hm/Hz      joint
        Model 21          30.8   2.17/0.61/0.64       77.0  2.45/7.55/1.00 107.8
        Model 22          30.8   2.17/0.61/0.64       29.8  2.45/0.75/1.05  60.6

    **NF54's free haem goes 7.55 -> 0.75.** That series was ~77% of NF54's
    error and had survived every rung since Model 7. Dd2 is untouched, because
    its lipid fraction does not change. For the first time the two strains
    score alike - 30.8 against 29.8 - on a shared chassis.

    Accounting
    ----------
    N_FREE_PARAMS = 4, one more than Model 21. The fraction is DERIVED rather
    than tuned, but it is derived from the same Hm series that is scored, so it
    is not independent and is counted. AICc still prefers this rung on NF54 by
    a wide margin (dchi2 = -47 for +1 parameter).

    Known limits
    ------------
    - A mild early deficit survives in NF54 (z = -1.7, -1.8 at 20 and 24 h),
      consistent with the recovered fraction being slightly higher at 20 h
      (0.0245) than its constant value. A declining lipid fraction is NOT
      supported (dchi2 = 1.48), so this is left standing rather than fitted.
    - The absolute level still rests on Pisciotta's 3D7 lipid:heme ratio and on
      treating lipid density as water's. Only the RATIO between strains is
      established here. A per-strain lipid measurement would replace both.
    - Deriving the fraction from each strain's own Fe and own lumen *directly*
      (rather than from the residence time) gives Dd2 0.035 and NF54 0.088, a
      ratio of 2.56x: the same direction, but absolute values the fit rejects.
      The gap is the envelope-versus-lumen one - Garnie's pHrodo AQUEOUS lumen
      is not Gligorijevic's TOTAL DV - and is recorded in
      docs/unifying_both_strains.md.
    """

    N_FREE_PARAMS = 4

    #: DV lipid volume fraction for this strain. See the class docstring: a
    #: constant in time (confirmed against a 5-11x lumen swing), differing
    #: between strains at 3.6 sigma. Dd2 is Model 21's value, unchanged.
    VOL_FRACT_LIP = 0.0160
    NF54_VOL_FRACT_LIP = 0.0208

    def __init__(self, model_name: str = 'Model 22'):
        super().__init__(model_name=model_name)
        self.const.vol_fract_lip = self.VOL_FRACT_LIP
        self._k_eff = lipid_over_aq_ratio(
            self.VOL_FRACT_LIP, self.const.K_partition
        )
