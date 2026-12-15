"""Run the identical full-peak tests locally while HPC hosts are unavailable."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import hashlib, json, os, platform, subprocess, sys

root = Path('results/all_peaks_motifs_20261108').resolve()
homer = Path('/private/tmp/soc_homer_20261108')
env = dict(os.environ, PATH=str(homer/'bin')+os.pathsep+os.environ['PATH'])
database = homer/'data/knownTFs/all/known.motifs'
assert hashlib.sha256(database.read_bytes()).hexdigest() == '301ddd59553fb5ea922f6d2f1dd76a6c543e0a96583783d98327aef8b8f93bbe'

def run(region):
    dest = root/'homer'/region
    assert not dest.exists(), 'Refusing to overwrite an existing run'
    dest.mkdir(parents=True)
    command = [str(homer/'bin/findMotifs.pl'), str(root/'inputs'/f'{region}_all_peaks.fa'),
               'fasta', str(dest), '-fastaBg', str(root/'inputs/shared_genomic_background.fa'),
               '-nomotif', '-nogo', '-b', '-mset', 'all', '-p', '4', '-nofacts', '-keepFiles']
    manifest = {'region': region, 'execution': 'local fallback: HPC array 286616 pending with no suitable hosts',
                'host': platform.node(), 'architecture': platform.machine(), 'command': command,
                'started_utc': datetime.now(timezone.utc).isoformat(),
                'database_sha256': hashlib.sha256(database.read_bytes()).hexdigest()}
    (dest/'run_manifest.json').write_text(json.dumps(manifest, indent=2))
    print(f'{region}: started', flush=True)
    with (root/'logs'/f'local_{region}.log').open('w') as log:
        subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    subprocess.run([sys.executable, 'scripts/validate_all_peak_motifs.py', str(root), region], check=True)
    manifest['finished_utc'] = datetime.now(timezone.utc).isoformat()
    (dest/'run_manifest.json').write_text(json.dumps(manifest, indent=2))
    print(f'{region}: validated', flush=True)

if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=2) as executor:
        list(executor.map(run, ['BLA', 'PC']))
