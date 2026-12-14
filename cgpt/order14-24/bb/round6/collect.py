"""Finish the two one-end exclusions using the existing exact verification output.

No FLINT or project imports required. Inputs are read-only. Can also use
STATE.header (first line of the identity) and combined verify_STATE*.txt.
"""
from pathlib import Path
import argparse, gzip, hashlib, math, re, sys
if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
degree={'Ib':2409,'IIa':2341}
sha={'Ib':'4720eaeb4872ec49c6d98f373bbe577cbea267324a96d9cc653ee65a50d15af9',
     'IIa':'258b52c5f2367f9daf761f016d9410d823af39d8f1cf54e7effa7d355399a5e0'}
headers={'Ib':'294a49f7f496397bdfaf82f544e728b2406720b1cc87fd454838dcf317d65412',
         'IIa':'60ca42e52a51ed70f668bb971e6d012bf6e0d5cf2793b1d6cd309fab6bd0043b'}
bound={'Ib':152424,'IIa':148752}

def need(flag,msg):
    if not flag:raise ValueError(msg)

def divide(h,f):
    r=h[:];q=[0]*(len(r)-len(f)+1)
    for j in reversed(range(len(q))):
        q[j],rem=divmod(r.pop(),f[-1])
        need(not rem,'nonintegral division')
        for k,v in enumerate(f[:-1]):r[k+j]-=q[j]*v
    need(not any(r),'nonzero remainder')
    return q

def header(st,line):
    H=list(map(int,line.split()))
    need(len(H)==degree[st]+1 and H[-1],'wrong H degree')
    # These are the rational irreducibles identified by modular.special.
    for row in Path(__file__).with_name(st+'.small').read_text().splitlines():
        m,n,*f=map(int,row.split())
        need(len(f)==n and m>0 and math.gcd(*f)==1,'factor data')
        for _ in range(m):H=divide(H,f)
        print(st,'exact H division, degree',n-1,'power',m)
    need(len(H)==(2336 if st=='Ib' else 2302),'unexpected quotient degree')
    print(st,'quotient degree',len(H)-1)
    return H

def check_identity(st,path,header_only=False):
    digest=hashlib.sha256()
    with (gzip.open if path.suffix=='.gz' else open)(path,'rb') as src:
        line=src.readline();quotient=header(st,line);digest.update(line)
        need(digest.hexdigest()==headers[st],"header differs from archived H")
        if header_only:return quotient
        for j in range(54):
            line=src.readline()
            need(len(line.split())==degree[st]+93,'wrong U width')
            digest.update(line)
        need(not src.read(1),'excess input')
    print(st,'uncompressed SHA-256',digest.hexdigest())
    need(digest.hexdigest()==sha[st],'identity differs from the one in the run notes')

def ranges(st,files):
    total=0;seen=set();parts=0
    for path in files:
        skipped=0;count=0
        for ln in path.read_text().splitlines():
            if ln.startswith('skipped '):skipped+=1;continue
            if ln.startswith(('#','seconds ')) or not ln.strip():continue
            match=re.fullmatch(r'exact fibre range (\d+) (\d+) good (\d+) geometric zeros (\d+)',ln)
            need(match,'unexpected output '+ln)
            lo,hi,n,g=map(int,match.groups())
            need(0<=lo<hi and n+skipped==hi-lo and 54*n==g,'counts')
            idx=set(range(lo,hi));need(not (idx&seen),'overlap')
            seen.update(idx);total+=n;skipped=0;parts+=1;count+=1
        need(count and skipped==0,'partial output '+path.name)
    print(st,parts,'disjoint ranges,',total,'accepted fibres,',54*total,'zeros, bound',bound[st],
          'PASS' if total*54>bound[st] else 'INCOMPLETE')
    return total*54>bound[st]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('root',type=Path,help='rk_o14_round5_runs directory or a local copy')
    ap.add_argument('--state',choices=list(degree))
    ap.add_argument('--headers',action='store_true',help='check only the first lines')
    ap.add_argument('--counts',action='store_true',help='check only completed verification ranges')
    args=ap.parse_args();root=args.root
    need(not(args.headers and args.counts),'choose one mode')
    if not args.headers:
        for folder in (root,root/'verify'):
            partial=next(folder.glob('*.part'),None)
            need(partial is None,'unfinished verification file '+str(partial))
        need(not (root/'verify'/'FAIL').exists(),'verification failure marker')
    ok=True
    for st in ([args.state] if args.state else degree):
        if not args.counts:
            paths=[root/(st+'.header'),root/(st+'.header.gz')] if args.headers else []
            paths.extend([root/'work'/(st+'.identity'),root/(st+'.identity'),root/'mine'/(st+'.identity.gz'),root/(st+'.identity.gz')])
            path=next((z for z in paths if z.is_file()),None)
            if not path:
                print(st,'missing identity');ok=False
            else:check_identity(st,path,args.headers)
        if not args.headers:
            files=sorted((root/'verify').glob(st+'-*-*.out')) or sorted(root.glob('verify_'+st+'*.txt'))
            ok=ranges(st,files) and ok
    if not ok:raise SystemExit(1)
    if not args.counts and not args.headers:print('Certificate files, small factors and zero counts pass. Assumes genuine round-5 exact logs for these inputs.')
if __name__=='__main__':main()
