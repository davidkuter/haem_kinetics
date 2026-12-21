from haem_kinetics.models.model1 import Model1
from haem_kinetics.models.helpers import fraction_exp_growth


class Model2a(Model1):
    """
    Model 1 + accelerating host→DV uptake via f_exp(t).

    Protease amount stays at PaxDB n_E; molarity is n_E / V_DV(t) (shared
    bookkeeping). Single Fe(III) pool; no lipid φ. f_exp is not V_DV(t).
    """

    # f_exp a, b fitted to cumulative Garnie DV Fe
    N_FREE_PARAMS = 2

    def __init__(self, model_name: str = 'Model 2a'):
        super().__init__(model_name=model_name)

    def _uptake_dv(self, t):
        host = self._nonneg(self.initial_values[self.HOST_KEY])
        if host <= 0.0:
            return 0.0
        tot_hb_conc = host * self.const.vol_rbc / self._vol_dv(t)
        return fraction_exp_growth(t) * tot_hb_conc


Model2 = Model2a
