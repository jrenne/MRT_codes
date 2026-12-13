"""Recompute the supplementary diagnostics in an isolated output directory."""
import os
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[2]


def main():
    work = ROOT / 'output/diagnostics'
    if work.exists():
        raise SystemExit('Move output/diagnostics before repeating the diagnostics.')
    work.mkdir(parents=True)
    for folder in ('cache', 'inputs', 'output'):
        (work / folder).mkdir()
    for folder in ('code', 'data', 'estimates'):
        shutil.copytree(ROOT / folder, work / folder)
    for module in (ROOT / 'code/diagnostics').glob('*.R'):
        shutil.copyfile(module, work / module.name)
    shutil.copytree(ROOT / 'estimates/diagnostics', work / 'expected')

    def run(script, label=None, **settings):
        label = label or Path(script).stem
        log = work / (label + '.log')
        print('Recomputing', label, flush=True)
        with log.open('w') as stream:
            result = subprocess.run(['Rscript', '--vanilla', script], cwd=work,
                stdout=stream, stderr=subprocess.STDOUT, env={**os.environ, **settings})
        if result.returncode:
            raise SystemExit('See ' + str(log) + '\n' + '\n'.join(log.read_text().splitlines()[-12:]))

    for script in ('coverage.R', 'sensitivity.R', 'compare.R', 'synth.R', 'projections.R', 'covariance_gains.R'):
        run(script)
    for order in ('2', '3', '4'):
        run('heldout.R', 'heldout_' + order, MRT_SURVEY_MOMENTS=order)
        for group, source in [('out', 'output/heldout'), ('est', 'estimates/moment_variants')]:
            shutil.copyfile(work / source / ('tails' + order) / 'quantiles.csv',
                            work / 'inputs' / (group + order + '.csv'))
    run('four.R')
    run('paired.R')
    run('code/R/JEDC/retained_tail_comparison.R', MRT_SURVEY_MOMENTS='3')
    run('verify.R')
    print((work / 'verify.log').read_text(), flush=True)


if __name__ == '__main__':
    main()
