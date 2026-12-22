"""Pin the shipped fractionation tables to the published Figshare workbooks.

Both tables in `experimental_data.py` were once hand-entered and both were
wrong — NF54 in both axes, Dd2 at 13 of 27 entries. These tests make that class
of error loud: if the literals and the source ever disagree again, the suite
fails rather than the ladder quietly fitting the wrong target.

Skipped (not failed) when the workbooks are absent, so a checkout without the
data directory still runs.
"""
import os

import pytest

from haem_kinetics.components import garnie_source
from haem_kinetics.components.experimental_data import ExperimentalData

pytestmark = pytest.mark.skipif(
    not os.path.exists(os.path.join(garnie_source.DATA_DIR,
                                    garnie_source.DD2_FILE)),
    reason='Garnie raw workbooks not present in data/garnie/',
)


def test_dd2_table_matches_the_published_workbook():
    bad, total, messages = garnie_source.compare(
        garnie_source.extract_dd2(), 'no_drug_dd2'
    )
    assert total == 27, total
    assert bad == 0, '\n'.join(messages)


def test_nf54_table_matches_the_published_workbook():
    bad, total, messages = garnie_source.compare(
        garnie_source.extract_nf54(), 'no_drug_nf54'
    )
    assert total == 21, total
    assert bad == 0, '\n'.join(messages)


def test_sems_match_the_source_too():
    """Means alone are not enough: the SEMs are the scoring weights."""
    for frame, loader in ((garnie_source.extract_dd2(), 'no_drug_dd2'),
                          (garnie_source.extract_nf54(), 'no_drug_nf54')):
        exp = ExperimentalData()
        getattr(exp, loader)()
        for age in exp.data.index:
            for series in ('Hb', 'Hm', 'Hz'):
                have = float(exp.data.loc[age, f'{series}:SEM'])
                want = float(frame.loc[float(age), f'{series}:SEM'])
                assert abs(have - want) < 1e-5, (loader, age, series, have, want)


def test_nf54_pooled_replicates_reproduce_the_workbooks_own_averages():
    """Cross-check on the pooling rule.

    The NF54 workbook ships its own Average and Std Error rows. Pooling the
    replicates ourselves must reproduce them, which is what licenses using the
    same rule on Dd2, where no collated sheet exists.
    """
    import pandas as pd

    frame = garnie_source.extract_nf54()
    path = os.path.join(garnie_source.DATA_DIR, garnie_source.NF54_FILE)
    sheet = pd.read_excel(path, sheet_name='Collated Results', header=None)

    for heading, series in garnie_source.NF54_BLOCKS.items():
        row = sheet.index[sheet[0] == heading][0]
        ages = pd.to_numeric(sheet.iloc[row + 1, 2:9],
                             errors='coerce').to_numpy(dtype=float)
        assert str(sheet.iloc[row + 8, 1]).strip() == 'Average'
        assert str(sheet.iloc[row + 10, 1]).strip() == 'Std Error'
        avg = pd.to_numeric(sheet.iloc[row + 8, 2:9],
                            errors='coerce').to_numpy(dtype=float)
        sem = pd.to_numeric(sheet.iloc[row + 10, 2:9],
                            errors='coerce').to_numpy(dtype=float)
        for age, a, s in zip(ages, avg, sem):
            assert abs(frame.loc[age, series] - a) < 1e-6, (series, age)
            assert abs(frame.loc[age, f'{series}:SEM'] - s) < 1e-6, (series, age)


def test_47h_is_extracted_but_not_scored():
    """The 47 h Dd2 point is real; it is excluded for a stated modelling reason.

    V_DV(t) reaches zero at 46 h on the Garnie pHrodo schedule, so the
    concentration ODEs are undefined at 47 h. The point must stay visible in
    the extraction and absent from the scored table.
    """
    frame = garnie_source.extract_dd2()
    assert 47.0 in set(float(a) for a in frame.index)
    assert 47.0 not in set(float(a) for a in
                           garnie_source.scored_table(frame).index)

    exp = ExperimentalData()
    exp.no_drug_dd2()
    assert 47 not in exp.data.index

    from haem_kinetics.models.model16 import Model16
    model = Model16()
    with pytest.raises(ValueError):
        model._vol_dv((47.0 - 16.0) * 60.0)


def test_extractor_does_not_invent_ages_from_helper_columns():
    """Regression: the NF54 sheet carries a transposed copy of each block.

    Reading whole rows swept those in and produced ages like 2.88 h out of SEM
    values. Every extracted age must be a plausible trophozoite age on the
    workbook's own 4 h grid.
    """
    for frame in (garnie_source.extract_dd2(), garnie_source.extract_nf54()):
        ages = [float(a) for a in frame.index]
        assert all(16.0 <= a <= 50.0 for a in ages), ages
        assert all(abs(a - round(a)) < 1e-9 for a in ages), ages
        assert len(ages) == len(set(ages)), ages
        assert all(frame.loc[a, 'Hz:n'] >= 6 for a in ages)
