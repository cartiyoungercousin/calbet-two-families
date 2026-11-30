"""Kaggle driver: run several gsat jobs in parallel; each job's JSON line goes to kag_<k>.log."""
import subprocess, sys
jobs = [l.split() for l in open('kag_jobs.txt') if l.strip()]
ps = [subprocess.Popen([sys.executable, 'gsat.py'] + j, stdout=open(f'kag_{k}.log', 'w'), stderr=subprocess.STDOUT) for k, j in enumerate(jobs)]
for p in ps: p.wait()
for k in range(len(jobs)): print(k, ' '.join(jobs[k]), open(f'kag_{k}.log').read().strip()[-400:])
