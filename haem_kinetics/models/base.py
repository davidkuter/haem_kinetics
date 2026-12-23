import matplotlib.pyplot as plt
import pandas as pd

from scipy.integrate import solve_ivp
from typing import List, Optional, Tuple

from haem_kinetics.components.constants import Constants
from haem_kinetics.components.experimental_data import ExperimentalData
from haem_kinetics.components.fit_metrics import (
    SKIP_TOTAL,
    format_fit_metrics,
    format_model_selection,
    model_selection,
    residual_table,
    score_fractionation,
)
from haem_kinetics.models.helpers import variable_dv_volume_L


class KineticsModel:
    """Base class for haem speciation ODEs.

    Host RBC haemoglobin (`conc_hb_rbc`) is part of the ODE state in all models so
    uptake depletes the finite Fe budget (~106 fg/cell). Callers may still pass
    DV-only initial conditions; `run()` appends the remaining host concentration.

    Active models use variable_dv_volume for molar bookkeeping (dilution,
    [E] = n_E/V(t), fg = C·V(t)). `constants.vol_dv` (1 fL) is the reference
    volume for the init API and PaxDB amount. Legacy models set
    variable_dv_volume = False and keep a fixed 1 fL lumen.
    """

    HOST_KEY = 'conc_hb_rbc'
    variable_dv_volume = True
    # Parameters calibrated against the Garnie Dd2 scoring target, for AICc/BIC.
    # Constants taken from an independent paper (PaxDB ppm, Banerjee kcat,
    # Egan k_hz, Myburgh A/B) cost nothing: they were not tuned on this data.
    # A rate or budget chosen by looking at these series costs one each.
    # Override per model and say which parameters in the class docstring.
    N_FREE_PARAMS = 0
    #: Which parasite strain this instance is configured for. Selects the
    #: measured DV volume schedule, the host Fe budget and the scoring target.
    #: Dd2 is the default: the numbered ladder is developed against Dd2, and
    #: NF54 is a separate target, not a validation set for it (the two strains
    #: differ in DV volume trajectory, Fe budget and pool partition).
    STRAIN = 'Dd2'
    DV_SPECIES: List[str] = []
    # Species stored as moles/cell encoded as M at V_ref (1 fL). Not diluted by
    # dV_lumen/dt and converted to fg with V_ref, not Garnie lumen volume.
    AMOUNT_SPECIES: List[str] = []

    def __init__(self, model_name, strain: Optional[str] = None):

        # General
        self.model_name = model_name
        if strain is not None:
            self.STRAIN = strain

        # Grab the constants required to integrate equations
        self.const = Constants(strain=self.STRAIN)

        # To be solved
        self.initial_values = {}    # Stores initial concentrations of haem species using in integration
        self.differential_eqs = []  # Stores the differential eqs to be integrated

        # Solved results
        self.concentrations = pd.DataFrame()    # Stores the solved time-course concentrations of haem species
        self.time = []              # Stores the time-series for the solution
        self.solution = None        # Stores the entire integrated solution (gives access to additional info if needed)
        self.fit_metrics = None     # fractionation scores after score_vs_experiment()

    def _set_initial_conc(self, init):
        """
        Function to set the initial concentration of haem species. Since each model could have different haem species
        or ordering of haem species, this class function must be overwritten for each model
        :param init: Initial values for haem concentrations (Order matters!)
        :return:
        """
        raise NotImplementedError('_set_initial_conc must be overwritten by the model class')

    def _nonneg(self, x: float) -> float:
        """Physical domain helper: rate laws are undefined for negative concentrations."""
        x = float(x)
        return x if x > 0.0 else 0.0

    def _solve_ivp(self, fun, t_span, y0, **kwargs):
        """Integrate the stated ODEs (BDF). Tight tol = accurate solve, not a model change.

        rtol 1e-10 / atol 1e-14 (was 1e-8 / 1e-12, tightened 2026-12-23).
        Delivery switches off hard when host Hb reaches zero, which is the
        domain of the physical rate law rather than a cap. NF54 very nearly
        exhausts its budget by 44 h, so its trajectory sits right on that
        switch; at 1e-8 the solver stepped past it and left host Hb at
        -4.8e-3 fg, against -4.8e-7 here. Total Fe is conserved either way
        (124.67721 fg), so this changes the accuracy of the solve, not the
        model (AGENTS.md "Allowed numerics").

        Do NOT tighten further. At rtol <= 1e-11 BDF fails on NF54 with
        "Required step size is less than spacing between numbers", and
        scipy returns a SHORT trajectory that stops at ~43.7 h. That solve
        scores a plausible-looking but meaningless chi2 (69.9 against the
        true 88.6), which is why success is now asserted below.
        """
        opts = {'method': 'BDF', 'rtol': 1e-10, 'atol': 1e-14, **kwargs}
        sol = solve_ivp(fun, t_span, y0, **opts)
        if not sol.success:
            raise RuntimeError(
                f'{self.model_name}: integration failed (status {sol.status}): '
                f'{sol.message}. The returned trajectory stops at t={sol.t[-1]:.1f} '
                f'of {t_span[1]}, so any score computed from it is meaningless. '
                'Fix the tolerances or the stiffness - do not score a partial solve.'
            )
        return sol

    def _full_hb_rbc_m(self) -> float:
        """Uninfected-RBC haem-equivalent concentration (M), before any uptake.

        Reads the strain's own MCHC via self.const. Calling
        Constants.compute_conc_hb_rcb() with no argument here was a bug: it
        returned the population-mean 34 g/dL whatever strain the model was
        configured for, so an NF54 run was seeded with a 34 g/dL host in a
        100 fL cell - 117.8 fg against its declared 124.7 fg budget - and iron
        was not conserved against that budget.
        """
        return self.const.conc_hb_rbc

    def _vol_dv(self, t: float) -> float:
        """Current DV lumen volume (L). Variable V_DV(t) unless a subclass opts out."""
        if not self.variable_dv_volume:
            return self.const.vol_dv
        vol, _dvol = variable_dv_volume_L(t, strain=self.STRAIN)
        if vol <= 0.0:
            raise ValueError(
                f'DV lumen volume is {vol} L at t={t} min; '
                'concentration ODEs are undefined at V≤0 (collapse reaches 0 at 46 h)'
            )
        return vol

    def _dvol_dv(self, t: float) -> float:
        """dV_DV/dt (L/min)."""
        if not self.variable_dv_volume:
            return 0.0
        _vol, dvol = variable_dv_volume_L(t, strain=self.STRAIN)
        return dvol

    def _dilution(self, t: float, conc: float) -> float:
        """Chain rule for C = n/V: dC/dt includes −C·(dV/dt)/V."""
        vol = self._vol_dv(t)
        return -conc * self._dvol_dv(t) / vol

    def _enzyme_conc(self, enzyme: str, t: float) -> float:
        """PaxDB amount in the current lumen: [E] = n_E / V_DV(t)."""
        ppm = self.const.ppm_enzymes[enzyme]
        return self.const._dv_ppm_to_molar(ppm, vol_dv=self._vol_dv(t))

    def _initial_host_rbc_m(self, dv_init: List[float]) -> float:
        """
        Remaining host [Hb]_RBC (M) after accounting for Fe already in DV species.

        `dv_init` is in 1 fL-reference molarities so the fg seed is
        tot_dv · vol_dv_ref; convert that amount to an RBC-basis concentration.
        """
        tot_dv = float(sum(dv_init))
        host = self._full_hb_rbc_m() - tot_dv * self.const.vol_dv / self.const.vol_rbc
        return max(host, 0.0)

    def _pad_init_with_host(self, dv_init: List[float]) -> List[float]:
        """Append remaining host [Hb]_RBC to a DV-only initial state vector."""
        return list(dv_init) + [self._initial_host_rbc_m(dv_init)]

    def _reference_init_to_true_m(self, dv_init: List[float], t0: float = 0.0) -> List[float]:
        """Map 1 fL-reference molarities to M at V_DV(t0), preserving fg inventory.

        Amount-encoded species stay at V_ref molarity (they are not in the lumen).
        """
        v0 = self._vol_dv(t0)
        scale = self.const.vol_dv / v0
        amount = set(self.AMOUNT_SPECIES)
        out = []
        for name, c in zip(self.DV_SPECIES, dv_init):
            out.append(c if name in amount else c * scale)
        return out

    def _prepare_y0(self, init: List[float], t0: float = 0.0) -> List[float]:
        """Build the integrator y0: true-M DV species plus host (RBC basis)."""
        n_dv = len(self.DV_SPECIES)
        if len(init) == n_dv:
            host = self._initial_host_rbc_m(init)
            return self._reference_init_to_true_m(init, t0) + [host]
        dv = list(init[:n_dv])
        host = float(init[n_dv])
        return self._reference_init_to_true_m(dv, t0) + [host]

    def _d_host_from_dv_uptake(self, uptake_dv_m_per_min: float, t: Optional[float] = None) -> float:
        """d[Hb]_RBC/dt given Hb appearance rate in the DV (M/min on current V_DV).

        Legacy callers omit `t` and use the 1 fL reference volume.
        """
        vol = self.const.vol_dv if t is None else self._vol_dv(t)
        return -uptake_dv_m_per_min * vol / self.const.vol_rbc

    def _concentrations_to_fgcell(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Convert ODE outputs to fg Fe/cell.

        Lumen DV species use V_DV(t) from the age index (16 + t/60 h); host RBC
        Hb uses vol_rbc; amount-encoded species (AMOUNT_SPECIES) use V_ref.
        No clipping: the fg time course must reflect the ODE solution.
        """
        t_min = (df.index.to_numpy(dtype=float) - 16.0) * 60.0
        vols = [self._vol_dv(float(t)) for t in t_min]
        vol_series = pd.Series(vols, index=df.index)
        factor = (10 ** 15) * self.const.mw_fe
        amount = set(self.AMOUNT_SPECIES)
        out = pd.DataFrame(index=df.index)
        for col in df.columns:
            if col == self.HOST_KEY:
                out[col] = df[col] * self.const.vol_rbc * factor
            elif col in amount:
                out[col] = df[col] * self.const.vol_dv * factor
            else:
                out[col] = df[col] * vol_series * factor
        return out

    def _plot_frame(self, columns: Optional[List[str]] = None,
                    free_haem_cols: Optional[List[str]] = None,
                    plot_total_fe: bool = False):
        """Build the fg/cell frame this model plots. No clipping.

        Negatives mean the integrator failed the stated ODEs - they must stay
        visible in the figure rather than be hidden.
        """
        df_plot = self.concentrations.copy()
        if free_haem_cols:
            df_plot['conc_fe3pp_free'] = df_plot[free_haem_cols].sum(axis=1)
        if plot_total_fe:
            skip = {self.HOST_KEY, *SKIP_TOTAL}
            species = [c for c in df_plot.columns
                       if c.startswith('conc_') and c not in skip]
            if self.HOST_KEY in df_plot.columns:
                df_plot['conc_fe_total'] = (df_plot[species].sum(axis=1)
                                            + df_plot[self.HOST_KEY])
            else:
                df_plot['conc_fe_total'] = df_plot[species].sum(axis=1)
        plot_df = df_plot if columns is None else df_plot[columns]
        return df_plot, plot_df

    def _draw_row(self, axes, columns=None, exp_data=None, free_haem_cols=None,
                  plot_total_fe=False, row_label=None, font_size=16):
        """Draw this model's three panels onto one row of axes."""
        df_plot, plot_df = self._plot_frame(columns, free_haem_cols,
                                            plot_total_fe)
        for ax in axes:
            ax.xaxis.label.set_fontsize(font_size)
            ax.yaxis.label.set_fontsize(font_size)
            ax.tick_params(axis='x', labelsize=font_size)
            ax.tick_params(axis='y', labelsize=font_size)
        x_range = range(int(self.time[-1]), int(self.time[0]), -5)
        plt.setp(axes, xticks=x_range, xlabel='Time (hrs)',
                 ylabel='Fe (fg/cell)')

        # Haemozoin
        axes[1].plot(plot_df.index, plot_df['conc_hz'], 'r', label='conc_hz')
        if exp_data is not None and not exp_data.data.empty:
            axes[1].errorbar(exp_data.data.index, exp_data.data['Hz'],
                             yerr=exp_data.data['Hz:SEM'].values,
                             label='Exp Hz', fmt="o", mfc='white',
                             ecolor='r', color='r')
        axes[1].legend(loc='upper left')

        # Remaining haem species
        cols = [c for c in plot_df.columns
                if c not in ('conc_hz', 'conc_fe_total')]
        axes[0].plot(plot_df.index, plot_df[cols], label=cols)
        if exp_data is not None and not exp_data.data.empty:
            axes[0].errorbar(exp_data.data.index, exp_data.data['Hm'],
                             yerr=exp_data.data['Hm:SEM'].values,
                             label='Exp Haem', fmt="o", mfc='white',
                             ecolor='orange', color='orange')
            axes[0].errorbar(exp_data.data.index, exp_data.data['Hb'],
                             yerr=exp_data.data['Hb:SEM'].values,
                             label='Exp Hb', fmt="o", mfc='white',
                             ecolor='b', color='b')
        axes[0].legend(loc='upper left')

        if plot_total_fe and 'conc_fe_total' in df_plot.columns:
            budget = self.const.total_fe_fg_cell
            axes[2].plot(df_plot.index, df_plot['conc_fe_total'], 'k',
                         label='Total Fe (model)')
            axes[2].axhline(budget, color='gray', linestyle='--',
                            label=f'Budget ({budget:.0f} fg)')
            # Avoid matplotlib offset notation (e.g. +1.06e2 with +/-0.015
            # ticks), which makes a conserved ~106 fg look like near zero.
            axes[2].ticklabel_format(axis='y', style='plain', useOffset=False)
            ymin = min(0.0, float(df_plot['conc_fe_total'].min()) * 0.95)
            ymax = max(budget * 1.15,
                       float(df_plot['conc_fe_total'].max()) * 1.05)
            axes[2].set_ylim(ymin, ymax)
            axes[2].legend(loc='upper left')

        if row_label:
            axes[0].set_ylabel(f'{row_label}\nFe (fg/cell)',
                               fontsize=font_size)

    def _plot(self, save_file: str, title: str, columns: Optional[List[str]] = None,
              exp_data: Optional[ExperimentalData] = None,
              free_haem_cols: Optional[List[str]] = None,
              plot_total_fe: bool = False,
              companion: Optional[Tuple['KineticsModel', str]] = None,
              row_label: Optional[str] = None):
        """Save the figure. With `companion`, stack two strains as two rows.

        `companion` is (model, label) for the lower row - normally the same
        chemistry run on the other strain, each against its own measured
        target, volume schedule and Fe budget. The rows are NOT on shared axes:
        the strains differ in magnitude (NF54 reaches 119.5 fg total against
        Dd2's 105.5) and forcing a common scale would hide that.
        """
        # Models override run() with their own column lists and forward
        # **kwargs to the solver, so a second strain cannot be threaded
        # through run(). It is attached to the instance instead.
        if companion is None:
            companion = getattr(self, 'plot_companion', None)
        if row_label is None:
            row_label = getattr(self, 'plot_row_label', None)

        n_axes = 3 if plot_total_fe else 2
        n_rows = 2 if companion is not None else 1
        fig, axes = plt.subplots(n_rows, n_axes,
                                 figsize=(10 * n_axes, 10 * n_rows),
                                 squeeze=False)
        font_size = 16
        # Font sizes are set per-axes; do not mutate the global plt.rcParams,
        # which leaks styling into every later figure.
        fig.suptitle(title, fontsize=font_size + 8)

        self._draw_row(axes[0], columns=columns, exp_data=exp_data,
                       free_haem_cols=free_haem_cols,
                       plot_total_fe=plot_total_fe,
                       row_label=row_label, font_size=font_size)
        if companion is not None:
            other, other_label = companion
            other._draw_row(axes[1], columns=columns,
                            exp_data=getattr(other, 'exp_data', None),
                            free_haem_cols=free_haem_cols,
                            plot_total_fe=plot_total_fe,
                            row_label=other_label, font_size=font_size)

        fig.savefig(save_file)
        # Release the figure. Without this a batch run (examples/run.py plots
        # 24 models) retains every 10x10 in figure for the life of the process
        # and trips matplotlib's "More than 20 figures have been opened" warning.
        plt.close(fig)

    def score_vs_experiment(
        self,
        exp_data: Optional[ExperimentalData] = None,
        free_haem_cols: Optional[List[str]] = None,
    ):
        """Score fg trajectories against heme fractionation ages (see fit_metrics.py)."""
        data = exp_data if exp_data is not None else getattr(self, 'exp_data', None)
        self.fit_metrics = score_fractionation(
            self.concentrations, data, free_haem_cols=free_haem_cols
        )
        return self.fit_metrics

    def format_fit_metrics(self) -> str:
        if not self.fit_metrics:
            return ''
        return format_fit_metrics(self.fit_metrics)

    def _scoring_species_map(self) -> dict:
        """Which model columns the assay's Hb / Hm / Hz correspond to.

        Mirrors what each model's score_vs_experiment() passes. Overridden
        where the assay series is a sum (e.g. Hb = HTV + lumen).
        """
        cols = self.concentrations.columns
        hb = 'conc_hb_assay' if 'conc_hb_assay' in cols else 'conc_hb_dv'
        hm = 'conc_fe3pp' if 'conc_fe3pp' in cols else 'conc_fe3pp_free'
        return {'Hb': hb, 'Hm': hm, 'Hz': 'conc_hz'}

    def _scoring_free_haem_cols(self) -> Optional[List[str]]:
        cols = self.concentrations.columns
        present = [c for c in ('conc_fe3pp_aq', 'conc_fe3pp_lip',
                               'conc_fe3pp_xtal') if c in cols]
        return present or None

    def residuals(self, exp_data: Optional[ExperimentalData] = None) -> pd.DataFrame:
        """Per-point residual table for the three independent series."""
        data = exp_data if exp_data is not None else getattr(self, 'exp_data', None)
        df = self.concentrations.copy()
        if 'conc_hb_htv' in df.columns and 'conc_hb_assay' not in df.columns:
            df['conc_hb_assay'] = df['conc_hb_htv'] + df['conc_hb_dv']
        return residual_table(
            df, data,
            species_map=self._scoring_species_map(),
            free_haem_cols=self._scoring_free_haem_cols(),
        )

    def select(self, exp_data: Optional[ExperimentalData] = None) -> dict:
        """Model-selection report: AICc/BIC, runs and sign tests, early/late.

        Uses only Hb, Hm and Hz: DV Fe is their sum and would double-count.
        See fit_metrics.model_selection.
        """
        self.selection = model_selection(self.residuals(exp_data), self.N_FREE_PARAMS)
        return self.selection

    def format_selection(self) -> str:
        report = getattr(self, 'selection', None)
        if not report:
            return ''
        return format_model_selection(report)

    def _molar_to_fgcell(self, df: pd.DataFrame) -> pd.DataFrame:
        """DV M → fg/cell using V_DV(t) from the age index (host column excluded)."""
        return self._concentrations_to_fgcell(df)

    def run(self, t, init, kwargs):
        """
        API that solves differential equations and saves output.

        :param t:
        :param init:
        :param kwargs:
        :return:
        """

        raise NotImplementedError('"run" must be overwritten by the model class')
