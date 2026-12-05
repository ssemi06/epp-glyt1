"""Run the five frozen F-2 jobs with the bundled AutoDock Vina Windows CLI.

    python run_vina.py
    python run_vina.py --verify
    python run_vina.py --output-dir C:/temp/f2-repeat

Inputs and protocol are always read from the directory containing this script.
The output directory contains poses/, logs/ and engine_manifest.json.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time


ROOT = Path(__file__).resolve().parent
BINARY = ROOT / 'bin' / 'vina_1.2.7_win.exe'
BINARY_HASH = 'e0c4b2715e0c1a74f6e92d0f3be0328ac97542eafbc111e6b1efad897a73cce5'
RELEASE = 'https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_win.exe'
VERSION = 'AutoDock Vina v1.2.7'
PROTOCOL_HASH = '6e40ff76a920c065d831a2804ae958d62eef63ee3a897628302e2d0b549f734f'
LIGANDS = {
    'ALX-5407': 'ALX5407',
    'CHEMBL2324158': 'CHEMBL2324158',
    'CHEMBL2324481': 'CHEMBL2324481',
    'CHEMBL2324167': 'CHEMBL2324167',
    'CHEMBL2324484': 'CHEMBL2324484',
}
PARAMETERS = {
    'scoring': 'vina', 'center_x': 95.907, 'center_y': 103.158, 'center_z': 103.078,
    'size_x': 24, 'size_y': 24, 'size_z': 24, 'exhaustiveness': 8, 'num_modes': 10,
    'energy_range': 10, 'seed': 20261122, 'cpu': 2, 'spacing': 0.375,
    'max_evals': 0, 'min_rmsd': 1, 'verbosity': 1,
}
LOG_ROW = re.compile(r'^\s*(\d+)\s+(-?\d+(?:\.\d+)?)\s+[\d.]+\s+[\d.]+\s*$', re.MULTILINE)


def artifact(base, relative):
    path = base / relative
    return {'path': relative, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}


def modes(pose, log):
    structure = pose.read_text(encoding='ascii')
    model_ids = [int(v) for v in re.findall(r'^MODEL\s+(\d+)\s*$', structure, re.MULTILINE)]
    scores = [float(v) for v in re.findall(r'^REMARK VINA RESULT:\s+(\S+)', structure, re.MULTILINE)]
    printed = [(int(i), float(v)) for i, v in LOG_ROW.findall(log.read_text(encoding='utf-8'))]
    count = len(scores)
    if not 1 <= count <= PARAMETERS['num_modes'] or model_ids != list(range(1, count + 1)):
        raise ValueError(f'Invalid mode count or IDs in {pose}')
    if structure.splitlines().count('ENDMDL') != count or len(printed) != count:
        raise ValueError(f'Missing pose or log rows in {pose}')
    for mode, score, (logged_mode, logged_score) in zip(model_ids, scores, printed):
        # The CLI prints rounded affinities in the terminal and 3 decimals in REMARK.
        if logged_mode != mode or not math.isfinite(score) or abs(score - logged_score) > 0.011:
            raise ValueError(f'Inconsistent score for {pose} mode {mode}')
    if scores != sorted(scores):
        raise ValueError(f'Unexpected rank order in {pose}')
    return scores


def job(ligand_id, stage):
    ligand = artifact(ROOT, f'inputs/{LIGANDS[ligand_id]}.pdbqt')
    receptor = artifact(ROOT, 'inputs/receptor.pdbqt')
    pose_path, log_path = f'poses/{ligand_id}.pdbqt', f'logs/{ligand_id}.log'
    command = ['--receptor', 'receptor.pdbqt', '--ligand', 'ligand.pdbqt', '--out', 'pose.pdbqt']
    for option, value in PARAMETERS.items():
        command.extend([f'--{option}', str(value)])
    # The release executable uses narrow file paths. Supply ASCII local input names.
    with tempfile.TemporaryDirectory(prefix='vina-f2-') as tmp:
        work = Path(tmp)
        shutil.copyfile(ROOT / receptor['path'], work / 'receptor.pdbqt')
        shutil.copyfile(ROOT / ligand['path'], work / 'ligand.pdbqt')
        started = datetime.now(timezone.utc).isoformat()
        timer = time.perf_counter()
        result = subprocess.run([str(BINARY), *command], cwd=work, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, check=False)
        elapsed = time.perf_counter() - timer
        if result.returncode:
            raise RuntimeError(f'{ligand_id} Vina exit {result.returncode}:\n'
                               + result.stdout.decode('utf-8', errors='replace'))
        (stage / log_path).write_bytes(result.stdout)
        shutil.copyfile(work / 'pose.pdbqt', stage / pose_path)
    scores = modes(stage / pose_path, stage / log_path)
    print(f'{ligand_id}: {len(scores)} modes, {scores[0]:.3f} kcal/mol, {elapsed:.1f} s', flush=True)
    return {'id': ligand_id, 'ligand': ligand, 'receptor': receptor, 'pose': artifact(stage, pose_path),
            'log': artifact(stage, log_path), 'command_arguments': command, 'started_utc': started,
            'exit_code': result.returncode, 'elapsed_seconds': round(elapsed, 3),
            'mode_count': len(scores), 'best_affinity_kcal_mol': scores[0]}


def verify(output):
    manifest = json.loads((output / 'engine_manifest.json').read_text(encoding='utf-8'))
    if manifest['parameters'] != PARAMETERS or [j['id'] for j in manifest['jobs']] != list(LIGANDS):
        raise ValueError('Parameters or five jobs differ from the F-2 runner')
    for entry, base in [(manifest['engine']['executable'], ROOT), (manifest['protocol'], ROOT),
                        (manifest['runner'], ROOT)]:
        if artifact(base, entry['path']) != entry:
            raise ValueError(f'Artifact digest differs: {entry["path"]}')
    if manifest['engine']['executable']['sha256'] != BINARY_HASH or manifest['protocol']['sha256'] != PROTOCOL_HASH:
        raise ValueError('Executable or protocol differs from the frozen run')
    for record in manifest['jobs']:
        for field, base in [('ligand', ROOT), ('receptor', ROOT), ('pose', output), ('log', output)]:
            entry = record[field]
            if artifact(base, entry['path']) != entry:
                raise ValueError(f'Artifact digest differs: {entry["path"]}')
        scores = modes(output / record['pose']['path'], output / record['log']['path'])
        if record['mode_count'] != len(scores) or record['best_affinity_kcal_mol'] != scores[0]:
            raise ValueError(f'Archived scores differ: {record["id"]}')
    print('Verified engine, protocol, runner and all five jobs against hashes, poses and logs.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT)
    parser.add_argument('--jobs', type=int, choices=range(1, 6), default=min(5, max(1, (os.cpu_count() or 2) // 2)))
    parser.add_argument('--verify', action='store_true', help='Verify archived hashes and scores only')
    args = parser.parse_args()
    output = args.output_dir.resolve()
    if args.verify:
        verify(output)
        return
    protocol = artifact(ROOT, 'protocol.json')
    engine = artifact(ROOT, 'bin/vina_1.2.7_win.exe')
    if engine['sha256'] != BINARY_HASH or protocol['sha256'] != PROTOCOL_HASH:
        raise ValueError('Executable or protocol differs from the frozen run')
    version = subprocess.check_output([str(BINARY), '--version'], text=True).strip()
    if version != VERSION:
        raise ValueError(f'Unexpected executable version: {version}')
    output.mkdir(exist_ok=True, parents=True)
    started = datetime.now(timezone.utc).isoformat()
    timer = time.perf_counter()
    with tempfile.TemporaryDirectory(dir=output, prefix='.vina-') as tmp:
        stage = Path(tmp)
        for directory in ['poses', 'logs']:
            (stage / directory).mkdir()
        with ThreadPoolExecutor(max_workers=args.jobs) as workers:
            jobs = list(workers.map(lambda ligand_id: job(ligand_id, stage), LIGANDS))
        manifest = {
            'engine': {'version': version, 'release_asset_url': RELEASE, 'executable': engine,
                       'license': 'bin/LICENSE-Vina.txt', 'platform': 'Windows x86-64'},
            'protocol': protocol, 'runner': artifact(ROOT, 'run_vina.py'), 'parameters': PARAMETERS,
            'started_utc': started, 'elapsed_seconds': round(time.perf_counter() - timer, 3),
            'concurrent_jobs': args.jobs, 'jobs': jobs,
        }
        (stage / 'engine_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
        for directory in ['poses', 'logs']:
            (output / directory).mkdir(exist_ok=True)
            for file in (stage / directory).iterdir():
                file.replace(output / directory / file.name)
        (stage / 'engine_manifest.json').replace(output / 'engine_manifest.json')
    verify(output)


if __name__ == '__main__':
    main()
