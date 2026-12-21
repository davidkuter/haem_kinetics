"""Model 17: Model 16 with inner-vesicle lysis decoupled from the plasmepsin blot.

One change from Model 16: k_release no longer follows s_PM(t).
"""
from haem_kinetics.models.model16 import Model16


class Model17(Model16):
    """
    Model 16 + constant inner-vesicle lysis rate (Klemba), not s_PM-clocked.

    The single change from Model 16 is the release clock. Everything else
    (Garnie-calibrated absolute delivery, aqueous-hematin crystallisation with
    the lipid buffer, s_PM(t) on *digestion*, host conservation) is Model 16.

    The defect this removes
    -----------------------
    Model 6 set k_release(t) = k_Klemba * s_PM(t), and Models 7-16 inherited it.
    s_PM is the Garnie Fig. 3 plasmepsin immunoblot, which dips 23% between
    20 h and 24 h. Through that coupling the dip slows inner-vesicle lysis
    (t_1/2 49 -> 64 min), cargo backs up, and assay Hb shows a spurious 0.65 fg
    bump peaking at 25.2 h.

    Because Fe is conserved, haem held up in the vesicle pool is haem *not* in
    the free pool: the same event collapses haem production from 0.158 to
    0.058 fg/h (-63%) across 19-22 h, then overshoots to 0.242 fg/h at 25 h as
    the backlog clears. The Hb bump and the Hm stall are one artifact seen in
    two pools. Removing the coupling removes both together.

    Why the coupling was wrong in kind, not just in detail
    ------------------------------------------------------
    1. Inner-vesicle membrane rupture is a fusion/lysis event. The plasmepsins
       act on haemoglobin only *after* it reaches the lumen, so protease
       abundance has no causal route to the rupture rate (the argument already
       made in Model 14a).
    2. s_PM is an *amount*. It belongs where it already is - digestion, where
       Vmax is proportional to [E] - and carries no information about the
       kinetics of a membrane event.
    3. The blot's magnitude is quantitatively incompatible with the only cited
       bound on this step. s_PM(20 h) = 0.41 implies a release t_1/2 of 49 min,
       2.5x slower than Klemba's t_1/2 < 20 min. Even with the 24 h dip removed
       (tested: isotonic and cumulative-max versions of the blot) the bump only
       falls to 0.28-0.45 fg, because the early *level* is the remaining cause.
    4. The 24 h dip is the one age where the Figshare spreadsheet dropped an
       outlier (PM I: NF2; PM IV: NF1), so n = 3 against n = 4 elsewhere.
       A 0.65 fg model feature rests on the least-replicated point in the blot.

    Release is therefore the constant Klemba rate, exactly as Model 14a argued,
    now on Model 16's uptake law. No free parameter is added: k_htv_release is
    ln(2)/20 min from Klemba 2004.

    Honest residual
    ---------------
    A single constant rate cannot serve both ends of the window - Models
    14a/14b bracketed that (20 min fits late and runs low early, 30 min the
    reverse). Here Hm improves markedly (chi2_red 4.92 -> 1.83) while Hb
    worsens (1.63 -> 3.41), because standing cargo n_HTV ~ v_up / k_release is
    now too small early. That shortfall is left standing as an informative
    failure: it says inner-vesicle lysis *accelerates* with development, and
    points at the missing measurement (a developmental clock for vesicle lysis,
    bounded by Klemba, with no free amplitude) rather than at a tuned constant.

    Model 17b damps the blot instead of discarding it and scores better, at the
    cost of one fitted parameter - see model17b.py.

    Caveat on the data
    ------------------
    Garnie's Hb has its own local maximum at 26 h (2.11 fg vs 1.44 at 23 h and
    1.65 at 29 h, SEM 0.335). Some of the feature may be real and merely
    over-amplified by the blot coupling, so "no bump at all" is not obviously
    the right target either.
    """

    # A, B only (inherited from Model 16). k_htv_release is Klemba, not fitted.
    N_FREE_PARAMS = 2

    def __init__(self, model_name: str = 'Model 17'):
        super().__init__(model_name=model_name)

    def _k_release(self, t):
        """Constant inner-vesicle lysis rate: ln(2)/20 min (Klemba 2004)."""
        return self.const.k_htv_release
