"""Verify documented PR/UR provenance without modifying any footprinting input."""
import csv,hashlib,io,json,math,re
from pathlib import Path
out=Path('results/reviewer_revision_20261108'); e=json.loads((out/'footprinting/remote_evidence.json').read_text())
def rows(text):return list(csv.DictReader(io.StringIO(text),delimiter='\t'))
def write(name,rs):
 with (out/'footprinting'/name).open('w') as h:
  w=csv.DictWriter(h,fieldnames=list(rs[0]),delimiter='\t');w.writeheader();w.writerows(rs)
meta=rows(Path('results/BLA_PC_consensus_DAR/inputs/BLA_PC_VGLUT1_cell_metadata.tsv').read_text())
checks=[]
for fn,bcs in e['barcodes'].items():
 region,cond,lib=fn.removesuffix('.txt').split('__');region=region.split('_')[0]; animal=re.match(r'\d+',lib).group()
 expected={re.sub(r'-\d+$','-1',r['barcode']) for r in meta if r['region']==region and r['animal_id']==animal and r['behavior_group']==cond}
 actual=set(bcs)
 assert len(actual)==len(bcs)
 assert actual==expected,(fn,len(actual-expected),len(expected-actual))
 checks.append(dict(region=region,condition=cond,library=lib,n_expected=len(expected),n_observed=len(actual),barcode_set_identical=True))
write('barcode_assignment_audit.tsv',checks)
checks=[];motifs=[]
for r in ['BLA','PC']:
 for c in ['U_R','P_R']:
  key=f'{r}_VGLUT1__{c}'
  expected={re.match(r'\d+',m['animal_id']).group()+r for m in meta if m['region']==r and m['behavior_group']==c}
  headers=e['bam_headers'][key]; observed={re.search(r'\tSM:([^\t]+)',h).group(1) for h in headers if h.startswith('@RG')}
  assert observed==expected,(key,observed,expected)
  at=[l for lines in e['logs'].values() for l in lines if l.startswith('# Command line call: TOBIAS ATACorrect') and f'/{key}.bam ' in l]
  fp=[l for lines in e['logs'].values() for l in lines if l.startswith('# Command line call: TOBIAS FootprintScores') and f'/{key}/{key}_corrected.bw ' in l and f'/{key}/footprints.bw ' in l]
  assert len(at)==len(fp)==1,(key,at,fp)
  checks.append(dict(region=r,condition=c,libraries=','.join(sorted(observed)),bam_read_groups_match=True,atacorrect_input_match=True,footprint_input_match=True))
 spec=[s for s in rows(e['comparisons']) if s['name']==f'{r}_VGLUT1_UR_vs_PR'][0]
 assert spec['cond1']=='U_R' and spec['cond2']=='P_R'
 commands=[l for lines in e['logs'].values() for l in lines if l.startswith('# Command line call: TOBIAS BINDetect') and f'/{r}_VGLUT1_UR_vs_PR ' in l]
 assert len(commands)==1
 assert f'--signals /gpfs/home/tqin/tobias/footprints/{r}_VGLUT1__U_R/footprints.bw /gpfs/home/tqin/tobias/footprints/{r}_VGLUT1__P_R/footprints.bw' in commands[0]
 assert '--cond_names U_R P_R' in commands[0]
 f=f'/gpfs/home/tqin/tobias/bindetect/{r}_VGLUT1_UR_vs_PR/bindetect_results.txt';source=e['files'][f]
 assert hashlib.sha256(source['text'].encode()).hexdigest()==source['sha256']
 (out/'footprinting'/f'{r}_bindetect_original.tsv').write_text(source['text'])
 t=rows(source['text']);assert len(t)==841
 order=sorted(range(len(t)),key=lambda i:float(t[i]['U_R_P_R_pvalue']));qs=[1.]*len(t);previous_q=1.
 for rank in range(len(t),0,-1):
  i=order[rank-1];previous_q=min(previous_q,float(t[i]['U_R_P_R_pvalue'])*len(t)/rank);qs[i]=previous_q
 desktop=Path('/Users/tianq/Desktop/TOBIAS_BINDetect_BH_corrected_20260829/tables')/f'{"pPC" if r=="PC" else r}_UR_vs_PR_BH_corrected.tsv'
 corrected={x['motif_id']:x for x in rows(desktop.read_text())}
 for i,m in enumerate(t):
  previous=corrected[m['motif_id']]
  assert float(previous['U_R_P_R_change'])==float(m['U_R_P_R_change'])
  assert math.isclose(float(previous['BH_qvalue']),qs[i],rel_tol=1e-10,abs_tol=1e-300)
  assert (previous['corrected_significant']=='TRUE')==(qs[i]<=.05 and m['U_R_P_R_highlighted'].lower()=='true')
  if m['cluster']=='C_FOSL1::JUN':
   change=-float(m['U_R_P_R_change'])
   motifs.append(dict(region=r,motif=m['name'],motif_id=m['motif_id'],UR_score=m['U_R_mean_score'],PR_score=m['P_R_mean_score'],original_UR_minus_PR=m['U_R_P_R_change'],plotted_PR_minus_UR=change,direction='PR higher' if change>0 else 'UR higher',BH_qvalue=previous['BH_qvalue'],corrected_significant=previous['corrected_significant']))
 for basename in ['knownResults.txt','motifFindingParameters.txt']:
  key=f'/gpfs/home/tqin/organized/projects/{r}_Peak_Analysis/{basename}'
  (out/'motifs'/f'{r}_historical_{basename}').write_text(e['files'][key]['text'])
 remote_bed=e['files'][f'/gpfs/home/tqin/{r}_VGLUT1_DEG_peaks.bed']['text']
 (out/'motifs'/f'{r}_historical_GO.bed').write_text(remote_bed)
 local=(out/'inputs'/f'{r}_VGLUT1_DEG_peaks.bed').read_text()
 assert set(remote_bed.splitlines())==set(local.splitlines())
write('pipeline_label_audit.tsv',checks);write('AP1_direction_audit.tsv',motifs)
print('PASS: 12 barcode lists, 4 BAM read-group sets, 4 ATACorrect and 4 FootprintScores commands, 2 BINDetect commands, and 1682 original change scores match the corrected tables.')
print('AP-1 directions:',{r:sorted({m['direction'] for m in motifs if m['region']==r}) for r in ['BLA','PC']})
