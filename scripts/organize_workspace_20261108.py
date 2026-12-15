"""One-time, reversible workspace organization; retain all completed result bundles."""
from pathlib import Path
from datetime import datetime, timezone
import csv, hashlib, json, os

root=Path.cwd()
record=Path('archive/organization_20261108')
assert root.name=='SOC_epigenetics' and not record.exists()
assert not Path('reports').exists() and not Path('data').exists() and not Path('manuscript').exists()
def digest(path):
    with path.open('rb') as handle:return hashlib.file_digest(handle,'sha256').hexdigest()

before=[]
for parent,dirs,files in os.walk('.'):
    dirs[:]=[d for d in dirs if d!='.git']
    for name in files:
        p=Path(parent)/name
        if p.name=='.DS_Store' or p==Path('scripts/organize_workspace_20261108.py'):continue
        assert not p.is_symlink(),f'Inspect existing link before relocation: {p}'
        before.append({'original_path':str(p),'bytes':p.stat().st_size,'sha256':digest(p)})
record.mkdir(parents=True)
(record/'inventory_before.json').write_text(json.dumps(before,indent=2))

moves=[
    ('README.md',str(record/'README.before.md')),
    ('.gitignore',str(record/'.gitignore.before')),
    ('BLA_VGLUT1.rds','data/rds/BLA_VGLUT1.rds'),
    ('PC_VGLUT1.rds','data/rds/PC_VGLUT1.rds'),
    ('library_read_counts.tsv','data/metadata/library_read_counts.tsv'),
    ('BMC 09172026 with figures.docx','manuscript/source/BMC 09172026 with figures.docx'),
    ('Comments Sepahvand et al._2.pdf','manuscript/reviews/Comments Sepahvand et al._2.pdf'),
    *[(name,'scripts/legacy/'+name) for name in ['Footprinting Volcano Plot.R','SOC_BLA_PC_VGLUT1_Correlation.R','SOC_Motif_hits.R','SOC_Peak_Annotation.R','SOC_VGLUT1_ATAC.R']],
    ('Footprinting Analysis','scripts/footprinting'),
    ('output','reports'),
    ('outputs/vglut1_dar_excel','reports/spreadsheets'),
    ('outputs',str(record/'old_outputs_metadata')),
    ('tmp/pdfs/build_revision_plan.py','scripts/build_revision_plan.py'),
    ('tmp',str(record/'temporary_files')),
    ('scripts/__pycache__',str(record/'python_cache')),
    ('Rplots.pdf',str(record/'unassigned_figures/Rplots.pdf')),
]
for source,dest in moves:
    assert Path(source).exists() and not Path(dest).exists(),(source,dest)
    Path(dest).parent.mkdir(parents=True,exist_ok=True)
    Path(source).rename(dest)
    (record/'moves.json').write_text(json.dumps(moves[:moves.index((source,dest))+1],indent=2))

links={
    'BLA_VGLUT1.rds':'data/rds/BLA_VGLUT1.rds',
    'PC_VGLUT1.rds':'data/rds/PC_VGLUT1.rds',
    'output':'reports','outputs':'reports',
    'reports/vglut1_dar_excel':'reports/spreadsheets',
    'reports/spreadsheets/BLA_PC_consensus_DAR_report.xlsx':'results/BLA_PC_consensus_DAR/BLA_PC_consensus_DAR_report.xlsx',
    'reports/figures/all_peaks_motifs':'results/all_peaks_motifs_20261108/plots',
    'reports/figures/reviewer_revision':'results/reviewer_revision_20261108/plots',
    'reports/figures/all_VGLUT1_DAR':'results/VGLUT1_DAR/plots',
    'reports/figures/Fos_positive_DAR':'results/VGLUT1_Fos_positive_DAR/plots',
    'reports/figures/BLA_pPC_consensus_DAR':'results/BLA_PC_consensus_DAR/plots',
}
for name,target in {
    'all_peaks_all_motifs':'all_peaks_motifs_20261108/tables/all_known_motif_results',
    'all_peaks_AP1':'all_peaks_motifs_20261108/tables/AP1_motif_results',
    'all_peaks_summary':'all_peaks_motifs_20261108/tables/region_summary',
    'reviewer_DEG_DAR_summary':'reviewer_revision_20261108/analysis_summary',
    'reviewer_AP1_comparison':'reviewer_revision_20261108/motifs/AP1_summary',
    'reviewer_accessibility_relative_changes':'reviewer_revision_20261108/tables/accessibility_relative_change_summary',
    'reviewer_gene_RNA_ATAC_coordination':'reviewer_revision_20261108/tables/gene_level_RNA_ATAC_coordination',
    'reviewer_DAR_by_DEG_class':'reviewer_revision_20261108/tables/DAR_rates_by_DEG_class',
    'reviewer_DAR_DEG_Fisher_tests':'reviewer_revision_20261108/tables/DAR_gene_set_Fisher_tests',
    'footprinting_AP1_direction_audit':'reviewer_revision_20261108/footprinting/AP1_direction_audit',
    'all_VGLUT1_DAR_summary':'VGLUT1_DAR/DAR_summary',
    'Fos_positive_DAR_summary':'VGLUT1_Fos_positive_DAR/DAR_summary',
    'BLA_pPC_consensus_DAR_summary':'BLA_PC_consensus_DAR/DAR_summary',
}.items():links['reports/tables/'+name+'.tsv']='results/'+target+'.tsv'
for name,target in links.items():
    link=Path(name);dest=Path(target)
    assert dest.exists() and not link.exists() and not link.is_symlink(),(name,target)
    link.parent.mkdir(parents=True,exist_ok=True)
    link.symlink_to(os.path.relpath(dest,link.parent),target_is_directory=dest.is_dir())
    assert link.resolve()==dest.resolve()
Path('tmp').mkdir()
(record/'links.json').write_text(json.dumps(links,indent=2))

ordered=sorted(moves,key=lambda x:len(x[0]),reverse=True)
for row in before:
    old=row['original_path']
    match=next(((a,b) for a,b in ordered if old==a or old.startswith(a+'/')),None)
    new=match[1]+old[len(match[0]):] if match else old
    assert Path(new).is_file() and digest(Path(new))==row['sha256'],(old,new)
    row['current_path']=new
with (record/'file_locations.tsv').open('w') as handle:
    writer=csv.DictWriter(handle,fieldnames=['original_path','current_path','bytes','sha256'],delimiter='\t')
    writer.writeheader();writer.writerows(before)
report={'verified_utc':datetime.now(timezone.utc).isoformat(),'original_files_verified':len(before),
        'original_bytes_preserved':sum(x['bytes'] for x in before),
        'result_bundle_files_verified':sum(x['original_path'].startswith('results/') for x in before),
        'all_original_content_preserved':True,'moves':len(moves),'links':len(links),
        'exclusions':['.git internals','.DS_Store operating-system metadata'],
        'analysis_recomputed':False}
(record/'verification.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
