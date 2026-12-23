"""Model 24: Dd2's lysis clock reads measured protease, not a transport proxy."""
from haem_kinetics.models.helpers import garnie_pm_amount_scale
from haem_kinetics.models.model23 import Model23

#: s_PM at the first scored age, so the clock is 1 there and K keeps its units.
S_PM_REF = garnie_pm_amount_scale((20.0 - 16.0) * 60.0)


class Model24(Model23):
    """
    Model 23 with Dd2's rising clock replaced by a MEASURED, INDEPENDENT series.

        Model 23   Dd2   k = K . exp(2/3 . B . (t - t_ref))     transport proxy
        Model 24   Dd2   k = K . s_PM(t) / s_PM(20 h)           measured protease

    NF54 is untouched: it keeps the lumen-encounter clock from Models 21-23.

    Why Model 23's Dd2 clock had to go
    ----------------------------------
    It used the SAME exponent B as the delivery law, so it was not an
    independent process at all. With delivery = A B exp(B t),

        Hb_qss = delivery / k = (AB/K) exp((1 - a) B t)

    i.e. the clock only rescaled the transport exponential from B to (1-a)B,
    and the whole content was the power law Hb ~ delivery^(1-a). Solving that
    against the measurement gives a = 0.668 for Dd2 - so Model 19's
    "geometric 2/3, not a fitted parameter" is precisely the number that makes
    Hb ~ delivery^(1/3). It was read off the data and given a surface-area
    story afterwards. (NF54's implied a is -0.03, i.e. no damping at all.)

    The same objection disposes of the obvious alternatives: cumulative Fe and
    haemozoin are the SAME inventory - n_Hz rises 4.24x against the total's
    4.10x in Dd2 and 3.90 against 3.88 in NF54, so n_Hz^(2/3) ~ exp(2/3 B t)
    and the crystal term is the transport proxy wearing a different hat.

    That leaves a clean criterion: the rising term must be measured AND
    independent of the iron inventory. Exactly two series qualify - V_DV(t), a
    volume, and s_PM(t), a protein.

    PHYSICAL RATIONALE for s_PM
    ---------------------------
    Milani, Schneider & Taraschi 2015 (Eukaryot Cell 14:415) state the fate of
    the vesicle in as many words: "Once inside the DV, the single-membrane HCv
    is digested in the acidic environment of the DV by resident **lipases and
    proteases**." So the agents that destroy the inner vesicle are DV
    hydrolases, and the rate of a first-order enzymatic process goes as the
    enzyme's abundance:

        k_release(t)  ~  [DV hydrolase](t)

    Garnie's Fig. 3 immunoblot densitometry of PM I and PM IV is the only
    measured time course of DV hydrolase abundance available, and it is used
    here as the proxy for that pool. The exponent is 1 - first order in
    enzyme - and it is NOT fitted to a convenient fraction: scanning it gives a
    sharp interior optimum exactly there.

        p        0.0    0.5    1.0    1.5    2.0
        Dd2 chi2 61.8   24.9   16.7   28.1   44.4

    So the exponent the data picks is the one first-order kinetics predicts,
    which Model 23's 2/3 never was.

    What it buys
    ------------
                   Dd2 chi2  Hb       NF54 chi2  Hb      joint
        Model 22       30.8  2.17         29.8  2.45     60.6
        Model 23       18.2  0.71         29.8  2.45     48.0
        Model 24       16.6  0.41         29.8  2.45     46.4

    Dd2's haemoglobin reaches chi2_red 0.42, the best of any rung, on a clock
    with no fitted exponent and no dependence on the transport fit.

    THREE OBJECTIONS, none of them resolved
    ---------------------------------------
    1. THE BLOT IS NF54 MATERIAL. Garnie's lanes are NF 1-4, so applying the
       schedule to Dd2 assumes plasmepsin timing transfers between strains.
       There is no Dd2 protease blot.

    2. IT CONTRADICTS NF54. If lysis tracked protease abundance it should do so
       in both strains, and it does not: adding the term to NF54 takes its
       chi2 from 29.8 to 65.8 (Hb 2.45 -> 7.56), because NF54's required clock
       is FLAT while s_PM rises 2.48x. The mechanism is cited, fits Dd2 well,
       and is contradicted by the other strain. That is recorded, not resolved.

    3. THE FIT CANNOT DISCRIMINATE. Dd2's requirement is only "something
       rising ~2.66x", and exp(2/3 B t) gives 2.65, s_PM 2.48, n_Hz^(2/3) 2.62.
       All three satisfy it. s_PM is chosen on DEFENSIBILITY - measured,
       independent of transport, cited mechanism, integer exponent - not
       because the data distinguishes it.

    Accounting
    ----------
    N_FREE_PARAMS = 5, unchanged from Model 23: A, B, the lysis constant, the
    lipid fraction, and the per-strain clock form. The exponent on s_PM is 1 by
    first-order kinetics and is not counted; Model 23's 2/3 was effectively
    fitted, so Model 24 is better justified at the SAME parameter count.
    """

    #: 'protease' = k ~ s_PM(t), first order in measured DV hydrolase.
    #: 'volume'   = k ~ (V_ref/V_DV)^(1/3), lumen encounter (NF54, unchanged).
    CLOCK = 'protease'
    NF54_CLOCK = 'volume'

    #: Dd2's lysis rate at 20 h, where the protease clock is 1 by
    #: construction. Refitted for this clock - the protease schedule has a
    #: different normalisation from Model 23's exponential, so carrying the
    #: old constant across is wrong (it scores 63.7 instead of 16.6).
    #: t_half at 20 h = 36.5 min.
    K_LYSIS_REF_PER_MIN = 0.0190
    NF54_K_LYSIS_REF_PER_MIN = 0.1559581155

    def __init__(self, model_name: str = 'Model 24'):
        super().__init__(model_name=model_name)

    def _k_release(self, t):
        """Lysis by measured protease (Dd2) or lumen encounter (NF54)."""
        if self.CLOCK != 'protease':
            return super()._k_release(t)
        return self.K_LYSIS_REF_PER_MIN * (
            garnie_pm_amount_scale(t) / S_PM_REF
        )
