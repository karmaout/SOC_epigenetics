"""Check full-set motif outputs, actual target retention, and input/output hashes."""
from pathlib import Path
from collections import Counter
import csv,hashlib,json,math,sys

root=Path(sys.argv[1]);region=sys.argv[2];dest=root/'homer'/region
manifest=json.loads((root/'input_manifest.json').read_text())
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
assert digest(root/'inputs'/f'{region}_all_peaks.fa')==manifest[region]['fasta_sha256']
assert digest(root/'inputs/shared_genomic_background.fa')==manifest['background']['fasta_sha256']
with (dest/'knownResults.txt').open() as h:rows=list(csv.DictReader(h,delimiter='\t'))
assert len(rows)==1049 and all(0<=float(x['q-value (Benjamini)'])<=1 for x in rows)
assert all(math.isfinite(float(x['Log P-value'])) and float(x['Log P-value'])<=0 for x in rows)
groups=[line.split('\t') for line in (dest/'group.adj').read_text().splitlines()]
counts=Counter(x[1] for x in groups)
assert counts['1']==manifest[region]['n_target_sequences'],'HOMER did not retain every target'
assert counts['0']==manifest['background']['n_after_excluding_either_region']
assert all(float(x[2])>0 for x in groups)
def fasta_ids(path):return {line[1:] for line in path.read_text().splitlines() if line.startswith('>')}
assert {x[0] for x in groups if x[1]=='1'}==fasta_ids(root/'inputs'/f'{region}_all_peaks.fa')
assert {x[0][2:] for x in groups if x[1]=='0'}==fasta_ids(root/'inputs/shared_genomic_background.fa')
assert all(x[0].startswith('BG') for x in groups if x[1]=='0')
report={'region':region,'n_peaks_input':manifest[region]['n_input_peaks'],'n_targets_retained':counts['1'],'n_controls_retained':counts['0'],'n_motif_entries':len(rows),'n_distinct_motif_names':len({x['Motif Name'] for x in rows}),'input_hashes_match':True,'known_results_sha256':digest(dest/'knownResults.txt')}
(dest/'validation.json').write_text(json.dumps(report,indent=2))
(dest/'SUCCESS').write_text('All target and control sequences retained; 1049 motif entries validated.\n')
print(json.dumps(report),flush=True)
