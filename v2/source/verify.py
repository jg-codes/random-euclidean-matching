"""Directed proof replay. No simulation or numerical bound from another author is a premise."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path
import subprocess
import sys
import re, tempfile
HERE=Path(__file__).resolve().parent
# Percent parameters (a,c), directed inputs m, main, base upper, cut, repeat.
PARAM={
    2:(85,75,'0.25','0.157733146','0.06253597','0.002004742019671076','0.00966438182968287'),
    3:(75,66,'0.27698013918254510235','0.09926038871729','0.03945733582574','0.00107575577122367','0.00738126068228431')
}
REFERENCE={2:'0.27641072045034558830',3:'0.29505955770000000000'}
PAIR={2:(112183028546571,58814508793578,21888396173675),3:(95872970973620,75548458373292,19989947035508)}
PAIR_GRID={2:(48,14,48,8,8,16,5,3,12),3:(112,36,96,12,11,24,8,4,16)}
STRIP={2:1713937564918,3:2613858699358}
BAND={2:(),3:(687569331794,227556675170)}
GAIN={2:11415591992571,3:11402912939705}
COVER={2:419805859837651,3:320580205232090}
DEN=10**17
REPEAT={2:(104,96,96,10,16,2),3:(100,88,96,10,16,2)}
CORE={2:(40,'0.15773312','0.06278878'),3:(20,'0.09926038','0.03948139')}
CORE_GRID=(16,18,2)

def check(ok,why):
    if not ok: raise ArithmeticError(why)
def floor(x,n=12):
    check(0<=x<1,'amount outside unit interval')
    return '0.'+str(int(x*10**n)).zfill(n)

def three(path,d,grid):
    t=json.loads((HERE/path).read_text())
    check((t['d'],t['a'],t['c'],t['n'],t['m'],t['q'])==(d,*PARAM[d][:2],*grid),'triple parameter mismatch')
    return Q(t['floor'],t['denominator'])

def short(d):
    n,main,base=CORE[d]
    trip=three(f'core/triple{d}.json',d,CORE_GRID)
    dec=floor(Q(PARAM[d][2])*(1+Q(main)-Q(base))+trip)
    check(Q(dec)>Q(REFERENCE[d]),'short comparison')
    return dec

def table():
    rows=[]
    for d,(a,c,*inputs) in PARAM.items():
        m,main,base,cut,repeat=map(Q,inputs)
        record=json.loads((HERE/f'cover/layer{d}.json').read_text())
        extra=json.loads((HERE/f'gain{d}.json').read_text())
        check([record[k] for k in ('dimension','n','m','q','b','floor','denominator')]==
              [d,48,36,3,8,COVER[d],DEN],'cover')
        check([extra[k] for k in ('d','n','m','j','simple','increment_floor','denominator')]==
              [d,72,44,24,False,GAIN[d],DEN],'long edge')
        trip=Q(COVER[d]+GAIN[d],DEN)
        v=m*(1+main-base+cut+repeat)
        pair=m*Q(sum(PAIR[d])+sum(BAND[d])+STRIP[d],DEN)
        total=v+trip+pair
        dec=floor(total)
        ref=Q(REFERENCE[d])
        core=m*(1+main-base)+trip
        check(ref<Q(floor(core))<Q(dec)<=total<Q(dec)+Q(1,10**12),'reference or rounding')
        rows.append(dict(dimension=d,parameters_percent=[a,c],vertex_floor=floor(v,20),
                     triple_floor=floor(trip,17),pair_layer_floor=floor(pair/m,17),pair_floor=floor(pair,20),
                     pair_numerators=list(PAIR[d]),band_numerators=list(BAND[d]),strip_numerator=STRIP[d],
                     sweep_numerator=COVER[d],long_edge_numerator=GAIN[d],denominator=DEN,
                     exact_directed_sum=str(total),lower_bound=dec,without_cut=floor(total-m*cut),
                     without_repeat=floor(total-m*repeat),without_pair=floor(total-pair),
                     short_bound=short(d),without_all=floor(core),reference=REFERENCE[d],gain=floor(Q(dec)-ref,20)))
    return rows

def piece(which):
    from flint import arb as A
    if which in ('main','small'):
        import endpoint
        import cut3
        check(cut3.half_nearest()>A(PARAM[3][2]),'nearest')
        for d in (2,3):
            n,lo,hi=CORE[d] if which=='small' else ((100 if d==2 else 120),*PARAM[d][3:5])
            main,base=endpoint.calculate(d,n,n)
            check(main>A(lo) and base<A(hi),'endpoint')
    elif which=='planar':
        import cut_moments
        v,skip=cut_moments.compute(85,50,240,240,160,8)
        print(v,'skipped',skip)
        check(v>A(PARAM[2][5]),'planar cut')
    elif which=='space':
        import angular
        v,tangent=angular.bound(400,320,180)
        print(v,'tangent',tangent)
        check(v>A(PARAM[3][5]),'spatial cut')
    elif which.startswith('repeat'):
        d=int(which[-1])
        a,c=PARAM[d][:2]
        import tilted2,tilted3
        f=tilted2.pair2 if d==2 else tilted3.pair3
        v=f(*REPEAT[d],a,2*c-100)[-1]
        print(d,REPEAT[d],v,PARAM[d][6])
        check(v>A(PARAM[d][6]),'repeat')
    elif which in ('pairs2','pairs3'):
        d=int(which[-1])
        name='planar' if d==2 else 'spatial'
        with tempfile.TemporaryDirectory() as dest:
            exe=str(Path(dest)/name)
            subprocess.run(['g++','-std=c++20','-O3',name+'.cpp','-o',exe],check=True,cwd=HERE)
            p=subprocess.run([exe,*map(str,PAIR_GRID[d])],check=True,capture_output=True,text=True,cwd=HERE)
            print(p.stdout)
            values=re.findall(r'^kind (\d+) lower (\d+) / 100000000000000000 cpu ',p.stdout,re.M)
            check([(int(i),int(v)) for i,v in values]==list(enumerate(PAIR[d])),name+' pair')
    else:
        raise ValueError(which)
    print('PASS',which)

def execute(key):
    cmd,expected=key
    r=subprocess.run([sys.executable,'-B',*cmd.split()],cwd=HERE,text=True,
                     stdout=subprocess.PIPE,check=True)
    s=r.stdout.strip()
    if cmd=='strip.py .':
        data=[json.loads(line) for line in s.splitlines()]
        check([(r['d'],r['layer_numerator'],r['denominator']) for r in data]==[(d,STRIP[d],DEN) for d in (2,3)],cmd)
    elif cmd=='band.py .':
        check([int(n) for n in re.findall(r'lower (\d+) / 100000000000000000 ',s)]==list(BAND[3]),cmd)
    elif cmd=='finite_audit.py':
        data=json.loads(s)['results']
        check([r['dimension'] for r in data]==[2,3] and all(r['passed'] is True and
              all(r['negative_controls_detected'].values()) for r in data),cmd)
    elif cmd=='geometry.py':
        check(s.count('REJECT ')==5 and s.count('PASS ')==18,cmd)
    elif expected.endswith('.json'):
        check(json.loads(s)==json.loads((HERE/expected).read_text()),cmd)
    else:
        check(expected in s,cmd)
    print('PASS',cmd,'\n'+s,flush=True)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true',help='check reported arithmetic only')
    parser.add_argument('--core',action='store_true',help='replay the shorter inequality only')
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--piece',choices=('main','small','planar','space','repeat2','repeat3','pairs2','pairs3'))
    args=parser.parse_args()
    if args.piece:
        piece(args.piece)
        return
    jobs=[('verify.py --piece small','PASS small')]
    for d,(a,c,*_) in PARAM.items():
        spec=' '.join(map(str,(d,a,c,*CORE_GRID)))
        jobs.append(('triple.py '+spec,f'core/triple{d}.json'))
    if not args.core:
        jobs.extend([('cover/replay.py','PASS layer 3D'),('geometry.py',''),('strip.py .',''),('band.py .','')])
        for d in (2,3):
            jobs.append((f'gain.py {d} 72 44 24',f'gain{d}.json'))
        pieces=('repeat3','repeat2','pairs3','space','planar','pairs2','main')
        jobs[2:2]=[('verify.py --piece '+key,'PASS '+key) for key in pieces]
        jobs.extend([('test_triples.py','Arithmetic checks passed.'),('finite_audit.py','"passed": true'),
                     ('graph_check.py','PASS 5120'),('audit_triple.py','Bernoulli instances, strict (11664, 9091)')])
    if not args.quick:
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(execute,jobs))
    if args.core:
        answers=[short(d) for d in (2,3)]
        print('Archived core arithmetic only' if args.quick else 'Core replay complete')
        for d,ans in enumerate(answers,2):print(d,ans)
    else:
        rows=table()
        check(rows==json.loads((HERE/'bounds.json').read_text()),'reported rows')
        print('Archived arithmetic only' if args.quick else 'Directed replay complete')
        print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
