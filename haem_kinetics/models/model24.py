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

    WHAT s_PM IS, AND WHAT IT IS NOT (read this before quoting the rung)
    --------------------------------------------------------------------
    s_PM IS NOT A MEASUREMENT OF THE ENZYME THAT DOES THIS JOB. Klonis et al.
    2007 (Biochem J 407:343) separate the two steps explicitly, and they are
    the two steps this model already has:

        "The surrounding membrane is then assumed to be degraded by
         PHOSPHOLIPASES so that the Hb can be digested by the DV PROTEASES."

    So the vesicle MEMBRANE is ruptured by a phospholipase - that is
    `k_release`, this clock - while the released haemoglobin is digested by
    the plasmepsins, which the model already handles separately in
    `_hb_removal`. Plasmepsins are aspartic PROTEASES (Banerjee 2002, "Four
    plasmepsins are active in the P. falciparum food vacuole"); they act on
    the cargo, not on the membrane. Milani 2015's "digested ... by resident
    lipases and proteases" lumps both steps; Klonis is the more specific
    source and assigns the membrane to the lipase.

    THE CANDIDATE PHOSPHOLIPASE WAS CHECKED AND IT IS NOT IN THE DV. Klonis
    names PfLPL1 (Pf14_0017 = PF3D7_1476700), a lysophospholipase, in "one or
    two bright punctate structures" near the DV, from then-unpublished work.
    That work is Asad et al. 2021 (BMC Biol 19:159,
    data/12915_2021_Article_1042.pdf), and it rules the candidate out here:

      - NOT in the lumen. "a large vesicular lipid rich body next to the
        food-vacuole"; no signal inside the vacuole, no DV-membrane claim.
      - It does NOT claim to lyse the Hb transport vesicle membrane. The paper
        cites that idea and does not attribute it to PfLPL1; the proposed role
        is phospholipid catabolism -> fatty acids -> TAG -> haemozoin.
      - Kinetics exist but on the wrong substrate: Km = 61.2 +- 5.9 uM,
        Vmax = 2116.67 uM/mg/min, recombinant enzyme on soluble lysoPC.
      - NO TIME COURSE. Imaging at 16-18 / 30 / 42 hpi only, and the authors
        concede "a mismatch in the timing of PfLPL1 localization in the
        neutral lipid body with that of hemozoin formation".
      - Essentiality disputed: Davison et al. 2022 (iScience 25:104996) lists
        PF3D7_1476700 as dispensable in asexual stages.

    No lipase appears in the food-vacuole proteome either (Lamarque 2008, 116
    proteins). NO DV PHOSPHOLIPASE HAS BEEN IDENTIFIED BY ANYONE.

    So the honest statement of what this rung assumes:

        k_release(t)  ~  [phospholipase](t)   NOT MEASURED, AND NOT LOCALISED
                                              TO THE DV BY ANY STUDY
                      ~  s_PM(t)              ASSUMING the DV hydrolases are
                                              co-regulated

    BOTH steps are unsupported. s_PM is therefore NOT an approximation of a DV
    phospholipase; it is an empirical DV-maturation curve obtained by blotting
    plasmepsins, as helpers.garnie_pm_amount_scale already says under "OPEN
    QUESTION". What it does supply, and why it is still preferred to Model 23's
    exponential, is that it is MEASURED and INDEPENDENT of the iron inventory -
    the two structural criteria the old clock failed. The enzyme identity is
    not one of its virtues.

    The exponent is 1 - first order in enzyme - and it is NOT fitted to a
    convenient fraction: scanning it gives a sharp interior optimum there.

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

    FOUR OBJECTIONS, none of them resolved
    --------------------------------------
    0. THE ENZYME CLASS IS WRONG, AND THE RIGHT ONE HAS NEVER BEEN FOUND. The
       membrane is ruptured by a phospholipase; s_PM measures aspartic
       proteases, which act on the cargo in a step the model already has. No DV
       phospholipase has been identified, quantified or time-coursed, and the
       only named candidate is extravacuolar (see above). This is the most
       serious of the four.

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
