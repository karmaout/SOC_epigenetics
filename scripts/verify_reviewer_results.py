"""Cross-check finished analysis tables, motif provenance, and retained sequence counts."""
from pathlib import Path
import collections,csv,hashlib,json,re

root=Path('results/reviewer_revision_20261108')
def rows(path):
    with path.open() as h:return list(csv.DictReader(h,delimiter='\t'))
def write(name,data):
    with (root/'qc'/name).open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def digest(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()

for record in rows(root/'inputs/RDS_md5.tsv'):
    assert digest(Path(record['file']),'md5')==record['md5']
summary=rows(root/'analysis_summary.tsv')
assert len(summary)==24
for record in summary:
    path=root/'tables'/('_'.join(record[k] for k in ['region','contrast','analysis','assay'])+'.tsv')
    table=rows(path);counts=collections.Counter(r['category'] for r in table)
    assert len(table)==int(record['n_tested'])
    assert counts['Upregulated']==int(record['n_up']) and counts['Downregulated']==int(record['n_down'])
    for row in table:
        assert (row['category']=='Upregulated')==(float(row['FDR'])<.05 and float(row['logFC'])>=.5)
        assert (row['category']=='Downregulated')==(float(row['FDR'])<.05 and float(row['logFC'])<=-.5)

manifest=json.loads((root/'motifs/local_run_manifest.json').read_text())
assert len(manifest)==20
for source in json.loads((root/'motifs/sequences/manifest.json').read_text())['targets']:
    assert digest(root/'motifs'/(source['set']+'.bed'))==source['input_sha256']
counts=[]
for record in manifest:
    tag='_'.join(record[k] for k in ['region','gene_set','background'])
    result=root/'motifs/homer_10k'/tag/'knownResults.txt'
    assert digest(result)==record['result_sha256']
    assert digest(root/'motifs/prepared'/f'{tag}_target.fa')==record['target_sha256']
    assert digest(root/'motifs/prepared'/f'{tag}_background.fa')==record['background_sha256']
    new=rows(result);old=rows(root/'motifs'/f'{record["region"]}_historical_knownResults.txt')
    assert len(new)==1049
    assert collections.Counter((x['Motif Name'],x['Consensus']) for x in new)==collections.Counter((x['Motif Name'],x['Consensus']) for x in old)
    log=(root/'logs'/f'homer_10k_{tag}.log').read_text()
    assert log.rstrip().endswith('Job finished')
    gc=log.split('Bin\t# Targets\t# Background\tBackground Weight\n')[1].split('\n\n')[0]
    bins=[line.strip().split('\t') for line in gc.splitlines() if line.strip()]
    targets=sum(int(b[1]) for b in bins);controls=sum(int(b[2]) for b in bins)
    actual=[int(x) for x in re.findall(r'(\d+) total sequences read',log)]
    assert actual and all(x==targets+controls for x in actual)
    assert 0<targets<=record['n_target'] and 0<controls<=record['n_background']
    counts.append(dict(region=record['region'],gene_set=record['gene_set'],background=record['background'],n_target_input=record['n_target'],n_target_after_GC=targets,n_target_excluded_GC=record['n_target']-targets,n_background_input=record['n_background'],n_background_after_GC=controls))
write('motif_background_counts.tsv',counts)
(root/'qc/final_verification.json').write_text(json.dumps({'RDS_md5_unchanged':True,'differential_tables_verified':24,'complete_motif_runs_verified':20,'historical_motif_name_and_consensus_multiset_matches':True,'sequence_input_and_result_hashes_verified':True,'GC_count_logs_verified':True},indent=2))
print('PASS: original RDS hashes, 24 differential tables, 20 complete motif runs, sequence hashes, historical motif identities, and GC retention counts.')
