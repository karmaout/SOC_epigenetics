"""Run matched known-motif tests with the recovered HOMER installation and rat sequences."""
from pathlib import Path
import bisect, concurrent.futures, csv, hashlib, json, os, random, subprocess

root=Path('results/reviewer_revision_20261108').resolve()
seqdir=root/'motifs/sequences'
homer=Path('/private/tmp/soc_homer_20261108')
env=dict(os.environ,PATH=str(homer/'bin')+os.pathsep+os.environ['PATH'])
jobs=[line.split('\t') for line in (root/'motifs/jobs.tsv').read_text().splitlines()]
assert len(jobs)==20 and len({tuple(j) for j in jobs})==20
for source in json.loads((seqdir/'manifest.json').read_text())['targets']:
    bed=root/'motifs'/(source['set']+'.bed')
    assert hashlib.sha256(bed.read_bytes()).hexdigest()==source['input_sha256'],f'Regenerate reference sequences for changed input: {bed}'

def fasta(path):
    lines=path.read_text().splitlines()
    assert len(lines)%2==0
    records={}
    for name,s in zip(lines[::2],lines[1::2]):
        assert name.startswith('>') and name[1:] not in records and len(s)==201
        assert not set(s)-set('ACGTN')
        if s.count('N')/len(s)<=.7:
            records[name[1:]]=s
    return records

def coords(name):
    chrom,interval=name.split(':');start,end=map(int,interval.split('-'))
    assert end-start==200
    return chrom,start,end

def write_fasta(path,records):
    with path.open('w') as h:
        for name,s in records.items():h.write(f'>{name}\n{s}\n')

backgrounds={}
for name in ['genomic_background','BLA_accessible_background','PC_accessible_background']:
    pool=fasta(seqdir/(name+'.fa'))
    # shortcut: use 10,000 frozen controls; increase for a full-background precision check when compute is available.
    chosen=random.Random(20261108).sample(sorted(pool),10000)
    backgrounds[name]={k:pool[k] for k in chosen}
prepared=root/'motifs/prepared';prepared.mkdir(exist_ok=True)

def run(job):
    region,gene_set,bg=job;tag='_'.join(job)
    target=fasta(seqdir/f'{region}_{gene_set}.fa')
    starts={}
    for name in target:
        chrom,start,end=coords(name);starts.setdefault(chrom,[]).append(start)
    starts={c:sorted(s) for c,s in starts.items()}
    pool=backgrounds['genomic_background' if bg=='genomic' else region+'_accessible_background']
    control={}
    for name,s in pool.items():
        chrom,start,end=coords(name);positions=starts.get(chrom,[])
        # Exclude every background window overlapping a target, including nearby distinct peaks.
        if bisect.bisect_right(positions,end)==bisect.bisect_left(positions,start-200):control[name]=s
    assert target and len(control)>len(target) and not (target.keys() & control.keys())
    target_file=prepared/(tag+'_target.fa');control_file=prepared/(tag+'_background.fa')
    write_fasta(target_file,target);write_fasta(control_file,control)
    dest=root/'motifs/homer_10k'/tag;dest.mkdir(parents=True,exist_ok=True)
    command=[str(homer/'bin/findMotifs.pl'),str(target_file),'fasta',str(dest),'-fastaBg',str(control_file),'-nomotif','-nogo','-b','-mset','all','-p','2','-nofacts']
    log_file=root/'logs'/f'homer_10k_{tag}.log'
    with log_file.open('w') as log:
        subprocess.run(command,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    result=dest/'knownResults.txt'
    with result.open() as h:rows=list(csv.DictReader(h,delimiter='\t'))
    legacy=list(csv.DictReader((root/'motifs'/f'{region}_historical_knownResults.txt').open(),delimiter='\t'))
    assert len(rows)==len(legacy) and {x['Motif Name'] for x in rows}=={x['Motif Name'] for x in legacy}
    assert all(float(x['P-value'])>=0 for x in rows)
    manifest=dict(region=region,gene_set=gene_set,background=bg,n_target=len(target),n_background=len(control),n_known_motifs=len(rows),background_pool=10000,background_seed=20261108,command=command,target_sha256=hashlib.sha256(target_file.read_bytes()).hexdigest(),background_sha256=hashlib.sha256(control_file.read_bytes()).hexdigest(),result_sha256=hashlib.sha256(result.read_bytes()).hexdigest())
    (dest/'run_manifest.json').write_text(json.dumps(manifest,indent=2))
    print(tag,len(target),len(control),'PASS',flush=True)
    return manifest

if __name__=='__main__':
    # Assert the custom extraction coordinates equal HOMER's own BED conversion and resizing.
    for region in ['BLA','PC']:
        bed=root/'motifs'/f'{region}_historical_GO.bed';pos=prepared/f'{region}_check.pos'
        with pos.open('w') as h:subprocess.run([str(homer/'bin/bed2pos.pl'),str(bed)],stdout=h,check=True)
        resized=subprocess.check_output([str(homer/'bin/resizePosFile.pl'),str(pos),'200'],text=True)
        expected={f'{s[1]}:{s[2]}-{s[3]}' for line in resized.splitlines() if (s:=line.split('\t'))}
        assert expected==set(fasta(seqdir/f'{region}_historical_GO.fa'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        manifests=list(executor.map(run,jobs))
    (root/'motifs/local_run_manifest.json').write_text(json.dumps(manifests,indent=2))
    print('All 20 motif analyses passed output validation.',flush=True)
