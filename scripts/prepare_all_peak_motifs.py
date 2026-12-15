"""Prepare the complete regional ATAC peak universes and a shared genomic control."""
from pathlib import Path
from bisect import bisect_left,bisect_right
from collections import defaultdict,Counter
import csv,hashlib,json,sys

source=Path(sys.argv[1]);out=Path(sys.argv[2])
seqdir=source/'motifs/sequences' if (source/'motifs/sequences').is_dir() else source/'sequences'
beddir=source/'motifs' if (source/'motifs').is_dir() else source/'inputs'
out.mkdir(parents=True,exist_ok=True)
inputs=out/'inputs';inputs.mkdir(exist_ok=True)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def fasta(path):
    lines=path.read_text().splitlines();assert len(lines)%2==0
    records={}
    for h,s in zip(lines[::2],lines[1::2]):
        assert h.startswith('>') and h[1:] not in records
        assert len(s)==201 and not set(s)-set('ACGTN')
        assert s.count('N')/len(s)<=.7,'A target fails sequence QC; do not silently omit it'
        records[h[1:]]=s
    return records
def coords(key):
    chrom,interval=key.split(':');start,end=map(int,interval.split('-'))
    assert end-start==200
    return chrom,start,end
def write_fasta(path,records):
    assert not path.exists(),'Refusing to overwrite prepared inputs'
    with path.open('w') as h:
        for key,s in records.items():h.write(f'>{key}\n{s}\n')
def gc_bins(records):
    return Counter(next(i for i,t in enumerate([.2,.25,.3,.35,.4,.45,.5,.6,.7,.8,10]) if (s.count('G')+s.count('C'))/len(s)<t) for s in records.values())

extraction=json.loads((seqdir/'manifest.json').read_text())
targets={};starts=defaultdict(list);manifest={}
for region,total in [('BLA',106444),('PC',109395)]:
    bed=beddir/f'{region}_accessible_background.bed'
    saved=next(x for x in extraction['targets'] if x['set']==region+'_accessible_background')
    assert digest(bed)==saved['input_sha256']
    records=fasta(seqdir/f'{region}_accessible_background.fa')
    expected=set()
    for line in bed.read_text().splitlines():
        chrom,start,end,*_=line.split('\t');center=(int(start)+1+int(end))//2
        expected.add(f'{chrom}:{center-100}-{center+100}')
    assert len(records)==total and expected==set(records)
    targets[region]=records
    for key in records:
        chrom,start,end=coords(key);starts[chrom].append(start)
    write_fasta(inputs/f'{region}_all_peaks.fa',records)
    (inputs/f'{region}_all_peaks.bed').write_bytes(bed.read_bytes())
    manifest[region]={'n_input_peaks':total,'n_target_sequences':len(records),'n_removed_sequence_QC':0,'bed_sha256':digest(bed),'fasta_sha256':digest(inputs/f'{region}_all_peaks.fa'),'GC_bins':dict(gc_bins(records))}
starts={c:sorted(set(x)) for c,x in starts.items()}
pool=fasta(seqdir/'genomic_background.fa');control={}
for key,s in pool.items():
    chrom,start,end=coords(key);pos=starts.get(chrom,[])
    if bisect_right(pos,end)==bisect_left(pos,start-200):control[key]=s
assert len(pool)==100000 and len(control)>90000
assert not(set(control)&set(targets['BLA'])) and not(set(control)&set(targets['PC']))
bg_bins=gc_bins(control)
for records in targets.values():assert set(gc_bins(records))<=set(bg_bins),'Missing GC-matched control bin'
write_fasta(inputs/'shared_genomic_background.fa',control)
manifest['background']={'n_genomic_pool':len(pool),'n_after_excluding_either_region':len(control),'sampling_seed':20261108,'GC_bins':dict(bg_bins),'pool_sha256':digest(seqdir/'genomic_background.fa'),'fasta_sha256':digest(inputs/'shared_genomic_background.fa')}
manifest['method']={'foreground':'All peaks in each regional VGLUT1 ATAC assay; no DEG, DAR, GO, Fos or condition filtering','reference':extraction['reference'],'homer_size':200,'sequence_length':201,'background':'Identical genomic control for both regions, excluding overlap with either peak set','mset':'all (1049 motif entries, matching prior comparisons)','test':'HOMER binomial, GC and 3-mer normalization','de_novo':False}
(out/'input_manifest.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps({r:manifest[r]['n_target_sequences'] for r in targets}), 'shared genomic controls:',len(control))
