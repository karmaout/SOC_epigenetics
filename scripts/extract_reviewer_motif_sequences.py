"""Extract HOMER -size 200 reference windows; no enrichment is run here."""
from pathlib import Path
import mmap,random,hashlib,subprocess,json
root=Path('/gpfs/home/tqin/organized/projects/SOC_reviewer_revision_20261108')
ref=Path('/gpfs/home/tqin/mRatBN7/fasta/genome.fa')
idx={}
for line in Path(str(ref)+'.fai').read_text().splitlines():
 s=line.split('\t');idx[s[0]]=tuple(map(int,s[1:5]))
f=ref.open('rb');mm=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
def seq(chrom,start,end):
 length,offset,bases,width=idx[chrom];assert 0<=start<end<=length
 a=offset+start//bases*width+start%bases;b=offset+(end-1)//bases*width+(end-1)%bases+1
 s=mm[a:b].replace(b'\n',b'').replace(b'\r',b'').decode().upper();assert len(s)==end-start
 return s
out=root/'sequences';out.mkdir(exist_ok=True)
manifest=[]
for bed in sorted((root/'inputs').glob('*.bed')):
 seen=set();total=0
 with (out/(bed.stem+'.fa')).open('w') as h:
  for line in bed.read_text().splitlines():
   s=line.split('\t');c=s[0];start=int(s[1]);end=int(s[2])
   # Match bed2pos.pl + resizePosFile.pl exactly: inclusive coordinates yield 201 bases.
   center=(start+1+end)//2;lo=center-101;hi=center+100
   key=f'{c}:{lo+1}-{hi}'
   if key in seen:continue
   seen.add(key)
   if c not in idx or lo<0 or hi>idx[c][0]:continue
   sequence=seq(c,lo,hi)
   if total==0:
    check=subprocess.check_output(['/home/tqin/local/bin/samtools','faidx',str(ref),key],text=True)
    assert ''.join(check.splitlines()[1:]).upper()==sequence
   h.write(f'>{key}\n{sequence}\n');total+=1
 manifest.append({'set':bed.stem,'sequences':total,'input_sha256':hashlib.sha256(bed.read_bytes()).hexdigest()})
# A frozen genomic control pool is shared by every rerun; HOMER performs composition weighting.
rng=random.Random(20261108);chroms=[c for c in idx if c in [str(i) for i in range(1,21)]+['X','Y']]
weights=[idx[c][0]-201 for c in chroms];seen=set()
with (out/'genomic_background.fa').open('w') as h:
 while len(seen)<100000:
  c=rng.choices(chroms,weights=weights,k=1)[0];lo=rng.randrange(idx[c][0]-201+1);key=f'{c}:{lo+1}-{lo+201}'
  if key in seen:continue
  s=seq(c,lo,lo+201)
  if set(s)-set('ACGT'):continue
  seen.add(key);h.write(f'>{key}\n{s}\n')
(out/'manifest.json').write_text(json.dumps({'reference':str(ref),'genomic_seed':20261108,'genomic_sequences':100000,'homer_size':200,'sequence_length':201,'coordinate_rule':'bed2pos start+1; floor center; inclusive center-100 to center+100','targets':manifest},indent=2))
print('Extracted',len(manifest),'sets and shared genomic control')
