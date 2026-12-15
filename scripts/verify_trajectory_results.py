"""Recompute summary statistics from exported cells and verify preserved inputs."""
from pathlib import Path
from itertools import combinations
from math import comb
import hashlib
import json
import numpy as np
import pandas as pd

root = Path('results/trajectory_20261110')
def read(name):
    return pd.read_csv(root / name, sep='\t')
def bh(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    out = np.empty(len(p))
    out[order] = np.minimum(1, np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p)+1))[::-1])[::-1])
    return out
def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

assert np.allclose(bh([.01, .04, .03]), [.03, .04, .04])
condition = read('tables/condition_association_tests.tsv')
primary = condition[condition.model == 'primary']
assert len(primary) == 36 and len(condition) == 72
assert set(condition.n_animals) == {12}
assert condition.p_permutation.between(.0001, 1).all()
for _, d in condition.groupby('model'):
    assert np.allclose(bh(d.p_permutation), d.q_BH)

checks = {'regions': {}}
identities = {}
for region, expected in [('BLA', 4311), ('PC', 9241)]:
    md = read(f'qc/{region}_trajectory_metadata.tsv')
    cells = read(f'tables/{region}_cell_pseudotimes.tsv')
    samples = read(f'tables/{region}_animal_trajectory_summaries.tsv')
    assert len(md) == expected and md.cell.nunique() == expected
    assert len(cells) == 3*expected and not cells.duplicated(['cell', 'lineage']).any()
    assert set(cells.cell) == set(md.cell)
    ids = md[['library_id', 'animal_id', 'behavior_group']].drop_duplicates()
    assert len(ids) == ids.animal_id.nunique() == 12
    assert (ids.groupby('behavior_group').size() == 3).all()
    assert set(ids.behavior_group) == {'U_A', 'P_A', 'U_R', 'P_R'}
    identities[region] = ids.set_index('animal_id').behavior_group.to_dict()
    features = read(f'inputs/{region}_PCA_features.tsv')
    assert not set(features.loc[~features.excluded, 'gene']) & {'Fos', 'Fosb', 'Jun', 'Junb', 'Egr1', 'Egr2', 'Arc', 'Nr4a1', 'Npas4', 'Dusp1'}
    assert cells.pseudotime_scaled.dropna().between(-1e-12, 1+1e-12).all()
    assert cells.curve_weight.between(0, 1+1e-12).all()
    totals = cells.groupby('cell').membership.sum()
    assert np.all(np.isclose(totals, 1) | np.isclose(totals, 0))
    indexed = samples.set_index(['lineage', 'library_id'])
    for key, d in cells.groupby(['lineage', 'library_id']):
        s = indexed.loc[key]
        use = d.curve_weight >= .5
        assert s.n_cells == len(d) and s.n_curve_cells == use.sum()
        assert np.isclose(s.membership_fraction, d.membership.mean())
        assert np.isclose(s.mean_pseudotime, np.average(d.loc[use, 'pseudotime_scaled'], weights=d.loc[use, 'curve_weight']))
    for _, row in primary[primary.region == region].iterrows():
        d = samples[samples.lineage == row.lineage].sort_values('library_id')
        phase = np.where(d.behavior_group.str.endswith('_R'), .5, -.5)
        pairing = np.where(d.behavior_group.str.startswith('P'), .5, -.5)
        X = np.column_stack([np.ones(12), phase, pairing, phase*pairing])
        beta = np.linalg.lstsq(X, d[row.endpoint], rcond=None)[0]
        assert np.isclose(beta[{'phase': 1, 'pairing': 2, 'interaction': 3}[row.term]], row.estimate)
    exact = read('tables/within_phase_exact_tests.tsv')
    for _, row in exact[exact.region == region].iterrows():
        d = samples[(samples.lineage == row.lineage) & samples.behavior_group.str.endswith('_'+row.phase)]
        y = d[row.endpoint].to_numpy()
        paired = d.behavior_group.str.startswith('P').to_numpy()
        effect = y[paired].mean()-y[~paired].mean()
        effects = []
        for subset in combinations(range(6), 3):
            mask = np.zeros(6, dtype=bool); mask[list(subset)] = True
            effects.append(y[mask].mean()-y[~mask].mean())
        assert np.isclose(effect, row.estimate)
        assert np.isclose(np.mean(np.abs(effects) >= abs(effect)-1e-12), row.p_exact)
    checks['regions'][region] = {'cells': expected, 'animals': 12, 'clusters': md.cluster.nunique(),
        'lineages': samples.lineage.nunique(), 'cells_without_curve_membership': int(np.isclose(totals, 0).sum()),
        'minimum_cells_per_animal': int(md.groupby('library_id').size().min()),
        'maximum_cells_per_animal': int(md.groupby('library_id').size().max())}

assert identities['BLA'] == identities['PC']
activity = read('tables/heldout_activity_association_tests.tsv')
per_animal = read('tables/heldout_activity_correlations_by_animal.tsv')
for _, row in activity.iterrows():
    d = per_animal[(per_animal.region == row.region) & (per_animal.lineage == row.lineage) & (per_animal.gene == row.gene)]
    r = d.partial_rank_rho.dropna()
    r = r[r.abs() > 1e-12]
    n = len(r); k = int((r > 0).sum())
    assert n == row.n_informative_animals and k == row.n_positive
    assert np.isclose(r.median(), row.median_partial_rho, equal_nan=True)
    if n >= 8:
        p = min(1, 2*sum(comb(n, i) for i in range(min(k, n-k)+1))/2**n)
        assert np.isclose(p, row.p_sign)
    else:
        assert pd.isna(row.p_sign)
valid = activity.p_sign.notna()
assert np.allclose(bh(activity.loc[valid, 'p_sign']), activity.loc[valid, 'q_BH'])
stability = pd.concat([read(f'qc/{r}_trajectory_stability.tsv') for r in ['BLA', 'PC']])
summary = read('qc/trajectory_stability_summary.tsv').set_index(['region', 'lineage'])
for key, d in stability.groupby(['region', 'lineage']):
    passed = d.matched & (d.n_shared >= 100) & (d.rho.abs() >= .7)
    assert len(d) == 3 and summary.loc[key, 'n_pass'] == passed.sum()
    assert summary.loc[key, 'stable'] == passed.all()

preserved = json.loads((root/'preserved_input_hashes.json').read_text())
for name, expected in preserved.items():
    path = Path(name)
    assert path.stat().st_size == expected['bytes'] and sha(path) == expected['sha256'], name
checks.update({'status': 'PASS', 'preserved_files_verified': len(preserved),
    'primary_condition_tests': len(primary), 'primary_FDR_significant': int((primary.q_BH < .05).sum()),
    'activity_tests_eligible': int(valid.sum()), 'activity_FDR_significant': int((activity.q_BH < .05).sum()),
    'checks': ['cell and animal identities', 'exported weights and animal summaries', 'regression estimates',
               'BH corrections', 'exact within-phase tests', 'activity sign tests', 'trajectory stability', 'source hashes']})
(root/'qc/verification.json').write_text(json.dumps(checks, indent=2)+'\n')
print(json.dumps(checks, indent=2))
