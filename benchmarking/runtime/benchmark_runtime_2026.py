"""
Compare the runtime of Scoary, Scoary2 as published (0.0.16) and the current Scoary2.

Both Scoary2 versions run in the same Python environment. Scoary runs in its official container (requires podman).

Usage: uv run python benchmark_runtime_2026.py [scoary2] [scoary]
"""
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from timeit import default_timer as timer

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OUT = HERE / 'data' / 'runtime_2026.tsv'
ORIGINAL_COMMIT = '2c69322'
SCOARY_IMAGE = 'docker.io/biocontainers/scoary:v1.6.16-1-deb_cv1'
N_TIMES = 3

SCOARY_ARGS = '-t 100_traits.csv -g N0_count.csv -s 2 -o s1_out --permute 1000 --correction I -p 0.1'.split()
SCOARY2_ARGS = [
    '--genes', 'N0_count.csv', '--gene-data-type', 'gene-count:,',
    '--traits', '100_traits.csv', '--trait-data-type', 'binary:,',
    '--multiple_testing', 'native:0.1', '--n-permut', '1000', '--random-state', '42', '--trait_wise_correction'
]


def save(version: str, n_cpus: int, seconds: float):
    print(f'{version}, {n_cpus} CPUs: {seconds:.2f} sec', flush=True)
    row = pd.DataFrame([dict(version=version, n_cpus=n_cpus, seconds=round(seconds, 2))])
    row.to_csv(OUT, sep='\t', index=False, mode='a', header=not OUT.exists())


def run(cmd: list, cwd: Path, env: dict = None) -> float:
    start = timer()
    res = subprocess.run(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    seconds = timer() - start
    if res.returncode != 0:
        raise RuntimeError(res.stdout[-3000:])
    return seconds


def benchmark_scoary2(tmp: Path):
    original = tmp / 'original'
    original.mkdir()
    archive = subprocess.run(['git', 'archive', ORIGINAL_COMMIT, 'scoary'], cwd=REPO, check=True, capture_output=True)
    subprocess.run(['tar', '-x', '-C', original], input=archive.stdout, check=True)

    for version, path in {'scoary2_original': original, 'scoary2_now': REPO}.items():
        env = {**os.environ, 'PYTHONPATH': str(path), 'NUMBA_CACHE_DIR': str(tmp / f'numba_{version}')}

        def scoary2(name: str, n_cpus: int) -> float:
            # the original version has a persistent cache: always start with an empty one
            env['CONFINT_DB'] = str(tmp / f'{name}.db')
            code = f'import scoary; assert scoary.__file__.startswith({str(path)!r}); from scoary.scoary import main; main()'
            seconds = run([sys.executable, '-c', code, *SCOARY2_ARGS, '--n-cpus', str(n_cpus), '--outdir', name], tmp, env)
            assert (tmp / name / 'summary.tsv').exists()
            return seconds

        scoary2(f'{version}_warmup', 8)  # compile
        for n_cpus in (1, 8):
            for i in range(N_TIMES):
                save(version, n_cpus, scoary2(f'{version}_{n_cpus}_{i}', n_cpus))


def benchmark_scoary(tmp: Path):
    # only one run: takes very long
    save('scoary', 1, run(
        ['podman', 'run', '--user', '0:0', '--rm', '-v', f'{tmp}:/data:Z', SCOARY_IMAGE, 'scoary', *SCOARY_ARGS], tmp
    ))
    assert list((tmp / 's1_out').glob('*.results.csv'))


if __name__ == '__main__':
    todo = sys.argv[1:] or ['scoary2', 'scoary']
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for file in ('100_traits.csv', 'N0_count.csv'):
            shutil.copy(HERE / 'data' / file, tmp)
        if 'scoary2' in todo:
            benchmark_scoary2(tmp)
        if 'scoary' in todo:
            benchmark_scoary(tmp)
