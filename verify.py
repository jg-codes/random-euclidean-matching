"""Replay directed computations and combine the three terms using exact rationals."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
# Tuple order: half mean, main (lower), base (upper), repeat (lower).
FIXED = {
    2: ('0.25','0.157733146','0.06253597','0.007319449672898948'),
    3: ('0.27698013918254510235','0.08670607416','0.0274385655','0.002923575415540485')
}
CUT3 = '0.00058427090829792159'
REFERENCES = {2:'0.27641072045034558830', 3:'0.29505955770000000000'}

def need(ok, message):
    if not ok:
        raise ArithmeticError(message)

def execute(command):
    args=command.split()
    data=subprocess.run([sys.executable,'-B',*args],cwd=HERE,text=True,
                        stdout=subprocess.PIPE,check=True).stdout
    stem=Path(args[0]).stem
    if stem in ['best','partners','cut2']:
        suffix='.json' if stem=='cut2' else '.jsonl'
        expected=(HERE/(stem+suffix)).read_text().splitlines()
        need([json.loads(r) for r in data.splitlines()]==[json.loads(r) for r in expected],
             'Changed integer sum in '+stem)
    if stem=='endpoint':
        for d in (2,3):
            need(f'PASS d={d} I_main>{FIXED[d][1]} I_base<{FIXED[d][2]}' in data,'endpoint')
    if stem in ('planar','sphere'):
        d=2 if stem=='planar' else 3
        need('PASS I_repeat>'+FIXED[d][3] in data,'repeat')
    if stem=='cut3':
        need('PASS cut>'+CUT3+' half>'+FIXED[3][0] in data,'3D cut or mean')
    print('PASS',command,flush=True)
    return data

def decimal(x,n=20):
    need(0<=x<1,'decimal outside unit interval')
    return '0.'+str(int(x*10**n)).zfill(n)

def sums():
    c=json.loads((HERE/'cut2.json').read_text())
    cuts={2:Q(c['numerator'],c['denominator']),3:Q(CUT3)}
    tables={}
    for name in ['best','partners']:
        tables[name]=[json.loads(x) for x in (HERE/(name+'.jsonl')).read_text().splitlines()]
    out=[]
    for d in (2,3):
        m,main,base,repeat=map(Q,FIXED[d])
        v=m*(1+main-base+cuts[d]+repeat)
        t=tables['best'][d-2]
        p=tables['partners'][d-2]
        need(t['dimension']==p['d']==d,'dimension mismatch')
        z=Q(t['lower_numerator'],t['denominator'])
        extra=Q(p['gain'])
        ref=Q(REFERENCES[d])
        objective=v+z+extra
        displayed=decimal(objective,12)
        need(ref<Q(displayed)<=objective<Q(displayed)+Q(1,10**12),'target')
        # The comparison is computed only after the standalone total is formed.
        out.append(dict(dimension=d, vertex_floor=decimal(v),original_triple=decimal(z),
                        partner_increment=decimal(extra),palm_participation_floor=p['participation'],
                        exact_directed_sum=str(objective),lower_bound=displayed,
                        reference=REFERENCES[d],gain=decimal(Q(displayed)-ref)))
    return out

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true',help='check arithmetic on archived inputs only')
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--diagnostics',action='store_true',help='include optional NumPy comparisons')
    args=parser.parse_args()
    tasks=[] if args.quick else [
        'best.py','partners.py','cut2.py','sphere.py','planar.py','cut3.py','endpoint.py',
        'test_triples.py','finite_audit.py']
    if args.diagnostics:
        tasks+=['endpoint_audit.py','check_pair.py','check.py','check_cut2.py','check_cut3.py','partner_audit.py partners.jsonl']
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for task,result in zip(tasks,pool.map(execute,tasks),strict=True):
            if args.diagnostics:
                print(task,result.strip(),sep='\n')
    results=sums()
    need(results==json.loads((HERE/'bounds.json').read_text()),'reported outputs have changed')
    print('Archived arithmetic only' if args.quick else 'Directed replay complete')
    print(json.dumps(results,indent=2))

