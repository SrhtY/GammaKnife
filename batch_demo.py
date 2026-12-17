# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
"""Rebuild the course simulation from the project directory."""
import os
from pathlib import Path
import subprocess
import sys
from authorship import BYLINE, AI_LINE

ROOT = Path(__file__).resolve().parent
STAGES = {
    'registration':[('registration','registration.txt')],
    'profiles':[('dose_tables','dose_tables.txt')],
    'geometry':[('geometry_demo','geometry.txt')],
    'safety':[('safety_demo',None)],
    'distances':[('distance_demo','distances.txt')],
    'points':[('point_demo','point_dose.txt')],
    'sampling':[('sampling','convergence.log')],
    'analysis':[('dose_analysis',None),('dose_figures',None)],
    'adjustment':[('adjustment',None),('diameter',None)],
    'diameter':[('diameter',None)],
    'report':[('build_report',None)]
}


def run(stage='all'):
    env = dict(os.environ,MPLBACKEND='Agg',PYTHONUTF8='1')
    (ROOT/'results').mkdir(exist_ok=True)
    keys = [k for k in STAGES if k!='diameter'] if stage=='all' else [stage]
    if stage=='adjustment' and not (ROOT/'results/baseline/metrics.json').exists():
        keys.insert(0,'analysis')
    for key in keys:
        print(f'Running {key} ...',flush=True)
        for script,log in STAGES[key]:
            result = subprocess.run([sys.executable,script+'.py'],cwd=ROOT,check=True,
                                    env=env,stdout=subprocess.PIPE,encoding='utf-8')
            if log:
                (ROOT/'results'/log).write_text(BYLINE+'\n'+AI_LINE+'\n\n'+result.stdout,encoding='utf-8')
            if result.stdout:
                print(result.stdout.strip())
    print('Completed:',stage)


if __name__=='__main__':
    run()
