"""Model 22: the Fe(III) lipid-partitioning capacity, calibrated per strain."""
from haem_kinetics.models.helpers import lipid_over_aq_ratio
from haem_kinetics.models.model21 import Model21


class Model22(Model21):
    """
    Model 21 with each strain's own Fe(III) lipid-partitioning capacity.

    The single change is one constant, `vol_fract_lip`, which stops being
    shared between the strains.

    WHAT IS ACTUALLY CALIBRATED - read this before quoting the rung
    ---------------------------------------------------------------
    `vol_fract_lip` and `K_partition` enter the integrated equations ONLY
    through the aqueous fraction

        phi = (1 - f) / (1 + f + f*K_partition)

    so only phi is identifiable; docs/model_interpretation.md records their
    correlation as -0.960 and its recommendation 4 is "Report phi, not
    K_partition and vol_fract_lip separately". This rung changes

        Dd2    f = 0.0160  ->  phi = 0.1333
        NF54   f = 0.0208  ->  phi = 0.1053      phi falls 1.27x

    and the IDENTICAL fit is obtained by holding f = 0.016 and raising
    K_partition from 398 to 520.5. So the result is a per-strain
    PARTITIONING CAPACITY (volume x affinity). It is NOT a measurement of a
    lipid volume, and must not be quoted as one - see the competing
    pH-driven account under "What this does not establish" below.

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

    **No time trend.** Adding a linear term to the recovered fraction buys
    dchi2 = 0.08 (Dd2) and 1.48 (NF54); a constant fits at chi2_red 0.46 and
    0.75. Structured alternatives are crushed - f ~ 1/V_DV (constant lipid
    AMOUNT) costs +126/+503, f ~ Hz/V_DV (lipid tracking the crystal)
    +165/+235, f ~ cumulative Fe +44/+141. So a constant partitioning ratio is
    robust against the obvious alternatives.

    Two honest qualifications. The absence of a trend is NOT proof of
    constancy: the 2-sigma slope band still permits a +/-37% (Dd2) and +/-23%
    (NF54) drift across the window, i.e. a within-strain drift as large as the
    between-strain difference claimed here is not excluded. And tau =
    Hm/delivery is volume-free, so "the fraction does not track the lumen" is
    not something this derivation could have discovered - the lumen enters only
    through the alternatives above.

    **The strains differ, but by much less than first claimed.**

        Hm SEM only            ratio 1.340 +/- 0.096   -> 3.6 sigma
        + delivery covariance  ratio 1.294 +/- 0.213   -> 1.4 sigma

    The first line propagates the Hm error bars alone. But the recovered
    fraction depends on `delivery = A*B*exp(B*t)`, which is itself a per-strain
    chi^2 fit whose (A, B) are correlated at r = -0.98 and whose value carries
    3-16% uncertainty across the window. Propagating that too - 3000 draws over
    the joint covariance AND the Hm SEM - gives 1.4 sigma, with 7.4% of draws
    at ratio <= 1. **1.4 sigma is the defensible figure.** The full-model chi^2
    scan holds A and B fixed as well, so it does not repair this.

    k_hz does cancel: the ratio moves only 1.376 -> 1.314 across k_hz
    0.08 -> 0.20, so k_hz sets the level, not the ratio.

    **These values ARE the chi^2 optima** (NF54 0.0208 is the minimum; Dd2's is
    0.0156). The "uniform 10% lag correction" is the factor mapping derived to
    fitted; that it is uniform across both strains is a genuine and non-trivial
    check on the quasi-steady approximation, but it is read off the scan rather
    than computed from the Hb and Fe(II) lags. This is a calibration, not a
    measurement.

    Dd2 ships 0.0160, which is Myburgh's shared value, not its own derived
    0.0156. The two are within Dd2's error and the chi^2 difference is 0.06, so
    nothing turns on it - but it means Dd2 is still carrying the mixed-strain
    constant this rung criticises, and the lag factors are then 1.132 (Dd2) and
    1.098 (NF54) rather than strictly uniform.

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
    error and had survived every rung since Model 7. Dd2's chi^2 is unchanged
    because its constant is unchanged.

    The strains do NOT score alike, despite the raw totals looking similar:
    Dd2 is scored on 27 points and NF54 on 21, so per point it is 1.141 against
    1.419 - NF54 is still 24% worse. And by AICc Dd2 is strictly WORSE than
    Model 21, 37.87 -> 40.64, because it pays for a parameter it does not use.
    Joint AICc still falls hard, 122.28 -> 80.94.

    Accounting
    ----------
    N_FREE_PARAMS = 4, one more than Model 21. The fraction is DERIVED rather
    than tuned, but it is derived from the same Hm series that is scored, so it
    is not independent and is counted. AICc still prefers this rung on NF54 by
    a wide margin (dchi2 = -47 for +1 parameter).

    What this does not establish
    ----------------------------
    A COMPETING ACCOUNT WITH AN ACTUAL MEASUREMENT BEHIND IT. Because only phi
    is identifiable, the strain difference may sit in affinity rather than
    volume - and the affinity branch has a measurement while the volume branch
    does not. Klonis et al. 2007 (Biochem J 407:343, data/bj20070934.pdf)
    report DV pH per strain: 3D7 5.48 +/- 0.05, HB3 5.35, 7G8 5.55, **Dd2 5.62
    +/- 0.12**, with Dd2 (more alkaline) on the low-phi side as required.

    THAT ACCOUNT DOES NOT SURVIVE, on two counts:

      1. The pH difference is NOT significant. 0.14 +/- 0.13, t = 1.08,
         p ~ 0.37 for 3D7 vs Dd2; p = 0.078 grouped CQS vs CQR.
      2. The measured pKa is in the wrong place. Asher, de Villiers & Egan
         2007 (J Biol Inorg Chem 12:101, data/s00775-006-0170-1.pdf) give
         pKa,M = 7.3 +/- 0.2 for the Fe(III)PPIX monomer (dimer 6.2 and 8.5).
         The DV sits ~1.8 units BELOW 7.3, where the species is already 98%
         protonated, so 0.14 pH units moves the neutral fraction by 0.6% - not
         the ~30% needed. (Caveat: if the partitioning species instead needs
         both PROPIONATES protonated, pKa ~4.5-4.8, the same shift would give
         1.6-1.9x. That paper assumes ionised carboxylates and does not report
         their pKas, so which pKa governs is unresolved - but point 1 blocks
         the account either way.)

    So NEITHER branch is supported: the volume reading has no measurement and
    the pH reading has a non-significant one. The strain difference in phi is
    recorded as unattributed.

    A search of data/ (19 PDFs) and the web found NOTHING either supporting or
    contradicting a Dd2-vs-NF54 difference in DV neutral-lipid content.
    Pisciotta 2007 is 3D7 only; the 2015 Dd2 lipidomics is whole-parasite with
    no 3D7 arm; Jackson 2004 has no strain comparison. So the volume reading is
    UNSUPPORTED rather than refuted, and the pH reading is the better-grounded
    of the two.

    Do not describe this rung as showing NF54's vacuole holds more lipid.
    Multiplying the shipped f by the measured lumen would imply Dd2 shedding
    96% of its nanosphere lipid between 32 and 44 h while crystallisation
    continues, which contradicts Pisciotta's picture and AGENTS.md's reading of
    the late collapse as aqueous displacement. The model computes no lipid
    volume and does not need one.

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

    #: Lipid-partitioning parameter for this strain. Enters the equations ONLY
    #: through phi, jointly with K_partition, so it is NOT a measured lipid
    #: volume - see the class docstring. Calibrated, not derived; the strain
    #: difference is 1.4 sigma once the delivery calibration is propagated.
    #: Dd2 keeps Model 21's value.
    VOL_FRACT_LIP = 0.0160
    NF54_VOL_FRACT_LIP = 0.0208

    def __init__(self, model_name: str = 'Model 22'):
        super().__init__(model_name=model_name)
        # _k_eff is the ONLY route into the integrated equations (via
        # Model7._exchange_rate). const.vol_fract_lip is kept in step so that
        # anything reading the constant sees the strain's value, but nothing
        # on the integrated path does - assert on _k_eff, not on the constant.
        self.const.vol_fract_lip = self.VOL_FRACT_LIP
        self._k_eff = lipid_over_aq_ratio(
            self.VOL_FRACT_LIP, self.const.K_partition
        )
