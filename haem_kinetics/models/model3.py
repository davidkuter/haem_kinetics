from haem_kinetics.models.model2b import Model2b


class Model3(Model2b):
    """
    Model 2b + Garnie Fig. 3 plasmepsin amount schedule s_PM(t). INERT.

    The schedule `[E]_i,eff = s_PM(t) . n_E,i / V_DV(t)` was this rung's single
    mechanistic change, and it does nothing. Switching it off moves chi2 by
    0.0001 out of 38.94, and this model is a numerical relabel of Model 2b:
    every species agrees to better than 1e-3 relative and Hb/Hm/Hz chi2_red
    are identical to four decimals.

    The cause is protease excess. The plasmepsins run at ~1300x the supply
    rate, so lumen Hb never accumulates (~3e-6 fg) and digestion is
    delivery-limited, not enzyme-limited. Scaling the enzyme concentration by
    anything, including the measured blot, cannot reach the output.

    The factor is therefore REMOVED rather than carried silently through every
    rung above this one: the integrated equations must match what the model
    claims (rule 6). Model 3 is kept as a ladder entry because it is history,
    and labelled as the relabel it is.

    s_PM itself is not discredited - it was load-bearing in its OTHER role, as
    the inner-vesicle lysis clock from Model 6 to Model 17, where switching it
    off cost ~15 chi2. Model 18 replaced that role with parasite growth and
    Model 19 with membrane area. See helpers.garnie_pm_amount_scale, and the
    tests test_spm_in_the_enzyme_term_is_inert_but_in_the_release_term_is_not
    and test_model3_is_a_numerical_relabel_of_model2b.
    """

    def __init__(self, model_name: str = 'Model 3'):
        super().__init__(model_name=model_name)
