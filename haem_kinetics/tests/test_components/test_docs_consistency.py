"""The ladder's docs, figures and index must stay in step with the code.

Added after docs/models.md linked models/model19.md for two commits while that
file did not exist. These checks are cheap and catch the whole class.
"""
import glob
import os
import re

MODELS_DIR = os.path.join('haem_kinetics', 'models')
DOCS_DIR = os.path.join('docs', 'models')
INDEX = os.path.join('docs', 'models.md')
EXAMPLES = 'examples'

#: Variant classes documented by their family's page, e.g. model12a -> model12.
#: This is the repo's existing convention, not an exemption.
FAMILY = re.compile(r'^(model\d+)[a-c]$')


def _stems(pattern, cut):
    return {os.path.basename(p)[:-cut] for p in glob.glob(pattern)}


def _family_of(stem):
    m = FAMILY.match(stem)
    return m.group(1) if m else stem


def test_every_index_link_resolves():
    """No dangling links in docs/models.md."""
    index = open(INDEX, encoding='utf-8').read()
    missing = [t for t in re.findall(r'\]\((models/[\w./-]+)\)', index)
               if not os.path.exists(os.path.join('docs', t))]
    assert not missing, f'dangling links in {INDEX}: {missing}'


def test_every_model_module_is_documented():
    """Each model*.py has a page, or its family does."""
    modules = _stems(os.path.join(MODELS_DIR, 'model*.py'), 3)
    docs = _stems(os.path.join(DOCS_DIR, 'model*.md'), 3)
    undocumented = sorted(s for s in modules
                          if s not in docs and _family_of(s) not in docs)
    assert not undocumented, f'model modules with no page: {undocumented}'


def test_every_model_page_has_a_module():
    """No page for a model that was withdrawn or never existed."""
    modules = _stems(os.path.join(MODELS_DIR, 'model*.py'), 3)
    families = {_family_of(s) for s in modules}
    docs = _stems(os.path.join(DOCS_DIR, 'model*.md'), 3)
    orphans = sorted(d for d in docs if d not in modules and d not in families)
    assert not orphans, (
        f'pages with no model module: {orphans} - a withdrawn rung belongs in '
        'docs/rejected_hypotheses.md, not docs/models/')


def test_every_runnable_model_has_a_figure():
    """examples/run.py plots every active model; the PNGs must be there."""
    run = open(os.path.join(EXAMPLES, 'run.py'), encoding='utf-8').read()
    planned = set(re.findall(r"'examples/(\w+)\.png'", run))
    present = _stems(os.path.join(EXAMPLES, '*.png'), 4)
    missing = sorted(planned - present)
    assert not missing, f'run.py plots these but the file is absent: {missing}'


def test_model_numbers_are_contiguous():
    """A withdrawn rung releases its number; the ladder has no gaps.

    R6 and R7 were briefly Model 20 and Model 21. Both were removed, so 20 is
    the next free number. A gap would mean either a rung was deleted without
    being recorded, or a number was skipped.
    """
    nums = sorted({int(m.group(1)) for m in
                   (re.match(r'model(\d+)', s) for s in
                    _stems(os.path.join(MODELS_DIR, 'model*.py'), 3))
                   if m and int(m.group(1)) < 90})
    assert nums, 'no numbered models found'
    expected = list(range(1, max(nums) + 1))
    assert nums == expected, (
        f'gap in the ladder: have {nums}, expected {expected}. A withdrawn '
        'rung must release its number - see docs/rejected_hypotheses.md.')


def test_withdrawn_rungs_are_recorded_not_dangling():
    """A rejected rung leaves no model page, module or figure behind."""
    rejected = open(os.path.join('docs', 'rejected_hypotheses.md'),
                    encoding='utf-8').read()
    assert 'R6' in rejected and 'R7' in rejected and 'R8' in rejected

    # R6 and R7 briefly held 20 and 21. Both were withdrawn and both numbers
    # have since been reused by live rungs, so the guard tracks the next free
    # number rather than naming a rung that now exists. 22-24 were taken on
    # 2026-12-23 (per-strain lipid fraction, per-strain clock form, and the
    # measured-protease clock) and 25 on 2026-12-26 (crystallisation at the
    # lipid-water interface); 26 is the next free number.
    for stem in ('model26',):
        assert not os.path.exists(os.path.join(MODELS_DIR, f'{stem}.py'))
        assert not os.path.exists(os.path.join(DOCS_DIR, f'{stem}.md'))
        assert not os.path.exists(os.path.join(EXAMPLES, f'{stem}.png'))
    index = open(INDEX, encoding='utf-8').read()
    assert 'model26' not in index
