"""Read-only collection of archived footprinting provenance and HOMER inputs."""
import glob,hashlib,json,os,subprocess
from pathlib import Path
root=Path('/gpfs/home/tqin');t=root/'tobias'
e={'comparisons':(t/'bindetect_comparisons.tsv').read_text(),'bam_list':(t/'bam_list_atacorrect.txt').read_text(),'files':{},'logs':{},'barcodes':{},'bam_headers':{}}
for r in ['BLA','PC']:
 for f in [t/'bindetect'/f'{r}_VGLUT1_UR_vs_PR'/'bindetect_results.txt',root/f'{r}_VGLUT1_DEG_peaks.bed',root/'organized/projects'/f'{r}_Peak_Analysis'/'knownResults.txt',root/'organized/projects'/f'{r}_Peak_Analysis'/'motifFindingParameters.txt']:
  b=f.read_bytes();e['files'][str(f)]={'sha256':hashlib.sha256(b).hexdigest(),'text':b.decode()}
 for cond in ['U_R','P_R']:
  name=f'{r}_VGLUT1__{cond}'
  bam=root/'pseudobulk_bams'/f'{name}.bam'
  p=subprocess.run(['/home/tqin/local/bin/samtools','view','-H',str(bam)],text=True,capture_output=True,check=True)
  e['bam_headers'][name]=[x for x in p.stdout.splitlines() if x.startswith(('@RG','@PG'))]
  for f in (root/'barcode_lists_fixed').glob(f'{name}__*.txt'):
   e['barcodes'][f.name]=f.read_text().splitlines()
for f in (t/'logs').glob('*.out'):
 s=f.read_text(errors='replace')
 if 'Successfully completed.' not in s:continue
 if not any(x in s for x in ['__U_R','__P_R','UR_vs_PR']):continue
 lines=[l for l in s.splitlines() if l.startswith(('# Command line call:','# signals:','# cond_names:','Cond1','Cond2','Sample','BAM ','BW ','Name ','Job <','Successfully completed.'))]
 if lines:e['logs'][f.name]=lines
print(json.dumps(e))
