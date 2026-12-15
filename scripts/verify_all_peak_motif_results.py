"""Independently check tables, frequencies, retained sequences, PDF text and preservation."""
from pathlib import Path
import csv, hashlib, json, re, subprocess

root=Path('results/all_peaks_motifs_20261108')
pdf=Path('output/pdf/SOC_all_peaks_motif_enrichment_20261108.pdf')
def digest(path):
    with path.open('rb') as handle:return hashlib.file_digest(handle,'sha256').hexdigest()
def read(path):
    with path.open() as handle:return list(csv.DictReader(handle,delimiter='\t'))
summary={x['region']:x for x in read(root/'tables/region_summary.tsv')}
all_rows=read(root/'tables/all_known_motif_results.tsv')
ap=read(root/'tables/AP1_motif_results.tsv')
weights=read(root/'tables/sequence_weight_QC.tsv')
assert len(all_rows)==2098 and len(ap)==16
for region,n in [('BLA',106444),('PC',109395)]:
    dest=root/'homer'/region
    run=json.loads((dest/'run_manifest.json').read_text())
    assert run['finished_utc']>run['started_utc']
    check=json.loads((dest/'validation.json').read_text())
    assert check['n_targets_retained']==n and check['n_controls_retained']==97925
    raw=read(dest/'knownResults.txt');exported=[x for x in all_rows if x['region']==region]
    assert len(raw)==len(exported)==1049
    assert sum(float(x['q-value (Benjamini)'])<.05 for x in raw)==int(summary[region]['n_significant_HOMER'])
    assert sum(float(x['q_HOMER_reported'])<.05 for x in ap if x['region']==region)==int(summary[region]['n_AP1_significant_HOMER'])
    bg_weight=float(next(x['sum_weights'] for x in weights if x['region']==region and x['group']=='0'))
    for source,target in zip(raw,exported):
        assert source['Motif Name']==target['motif'] and source['Consensus']==target['consensus']
        assert abs(float(source['q-value (Benjamini)'])-float(target['q_HOMER_reported']))<1e-12
        assert abs(float(source['Log P-value'])-float(target['log_p']))<1e-9
        assert abs(100*float(target['target_hits'])/n-float(target['target_percent']))<.006
        assert abs(100*float(target['background_hits_weighted'])/bg_weight-float(target['background_percent']))<.006
    assert digest(dest/'knownResults.txt')==check['known_results_sha256']
old=json.loads((root/'preserved_source_hashes.json').read_text())
assert all(digest(Path(path))==sha for path,sha in old.items()),'A preserved source changed'
text=subprocess.check_output(['pdftotext',str(pdf),'-'],text=True)
assert all(term in text for term in ['106,444','109,395','97,925','Jun-AP1','Methods, checks and reproducibility'])
info=subprocess.check_output(['pdfinfo',str(pdf)],text=True)
assert re.search(r'Pages:\s+4\b',info),'Inspect an unexpected PDF page count'
files={str(p):digest(p) for p in sorted(root.rglob('*')) if p.is_file() and p.name!='artifact_manifest.json'}
files[str(pdf)]=digest(pdf)
for path in Path('scripts').glob('*all_peak*'):
    if path.is_file():files[str(path)]=digest(path)
(root/'artifact_manifest.json').write_text(json.dumps({'checks_passed':True,'original_RDS_and_prior_results_unchanged':True,'n_regional_motif_tests':2098,'n_AP1_rows':16,'sha256':files},indent=2))
print('PASS: 2098 motif tests; 16 AP-1 rows; all target identities and frequencies; four-page PDF; originals unchanged')
