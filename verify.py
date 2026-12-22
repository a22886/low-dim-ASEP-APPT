"""Run the complete proof with Python 3.12. All checks start afresh."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import sys

CHECKS=Path(__file__).resolve().parent/'checks'
# Keep the verification plan independent of the certificate file.
TASKS=[
    ('single',''),('double',''),('tilts',''),
    ('bernstein','norm368'),('bernstein','norm402'),
    *[('prefixes',t) for t in ('adaptive','outer','ext1','ext3','ext2','six','eight','strip')],
    ('conditional',''),('variance',''),('constants',''),('first_six',''),('cases','')
]

# Independent totals detect accidental omissions. Every check still recomputes.
EXPECTED={
    'norm368':38640, 'norm402':21168, 'six':141488, 'eight':115776,
    'strip':111488, 'adaptive':703580, 'outer':624704,
    'ext1':661024, 'ext2':365320, 'ext3':479424,
}
ENDINGS={
    'single':'PASS 61 single tests 277125 boxes',
    'double':'PASS 63 profiles 131061 boxes',
    'conditional':'PASS 33 conditional bounds',
    'variance':'PASS variance 19 19 nonzero vertices',
    'constants':'PASS elementary constants',
    'first_six':'PASS 69 3393 64',
    'tilts':'PASS (210, 375, 1300, 190, 2080, 380) 10577 boxes, depth 21',
}

def execute(task):
    name,table=task
    cmd=[sys.executable,'-B','-u','-X','utf8',str(CHECKS/(name+'.py'))]
    if table:cmd.append(table)
    p=subprocess.run(cmd,cwd=CHECKS,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                     encoding='utf8')
    out=p.stdout.strip()
    if p.returncode or not out:
        raise ArithmeticError(f'{table or name} failed\n{out}')
    count=0
    if table:
        words=out.splitlines()[-1].split()
        if words[0]!=table or words[-1]!='matrices' or int(words[-2])<=0:
            raise ArithmeticError(out)
        count=int(words[-2])
        if count!=EXPECTED[table]:raise ArithmeticError('Unexpected matrix count '+table)
    elif name=='cases':
        if not out.startswith('PASS 185 labels '):raise ArithmeticError(out)
    elif not out.endswith(ENDINGS[name]):
        raise ArithmeticError(out)
    return out,count

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=1,help='number of concurrent checks')
    parser.add_argument('--only',nargs='+',help='task names from --list')
    parser.add_argument('--list',action='store_true')
    opt=parser.parse_args()
    if not __debug__:parser.error('Run without -O.')
    if opt.jobs<1:parser.error('Use positive --jobs.')
    plan={t or n:(n,t) for n,t in TASKS}
    if opt.list:
        for name,(mod,arg) in plan.items():print(name,mod+'.py',arg)
        return
    if opt.only:
        if set(opt.only)-plan.keys():parser.error('Unknown check. See --list.')
        plan={k:plan[k] for k in opt.only}
    total=0
    with ThreadPoolExecutor(max_workers=opt.jobs) as pool:
        futures={pool.submit(execute,t):name for name,t in plan.items()}
        for job in as_completed(futures):
            out,count=job.result()
            total+=count
            print('PASS task',futures[job],flush=True)
            print(out,flush=True)
    print('PASS',len(plan),'tasks',total,'matrices','selection' if opt.only else 'all sections')

if __name__=='__main__':
    main()
