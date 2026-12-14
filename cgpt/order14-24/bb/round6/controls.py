"""Test the header and log checks on synthetic positive and negative examples."""
from pathlib import Path
from tempfile import TemporaryDirectory
import collect

def negative(f,*args):
    try:f(*args)
    except ValueError:return
    raise AssertionError('bad certificate passed')

def test(st):
    h=[1]
    for row in Path(__file__).with_name(st+'.small').read_text().splitlines():
        m,n,*f=map(int,row.split())
        for _ in range(m):
            q=[0]*(len(h)+n-1)
            for j,t in enumerate(f):
                for i,v in enumerate(h):q[i+j]+=t*v
            h=q
    n=collect.degree[st]+1-len(h)
    h=h+[0]*(n-len(h))+h
    collect.header(st,' '.join(map(str,h)))
    h[0]+=1
    negative(collect.header,st,' '.join(map(str,h)))
    with TemporaryDirectory() as tmp:
        log=Path(tmp)/'test'
        n=collect.bound[st]//54
        text=f'exact fibre range 0 {n} good {n} geometric zeros {54*n}\n'
        log.write_text(text)
        assert not collect.ranges(st,[log])
        log.write_text(text+f'skipped 2/1\nexact fibre range {n} {n+2} good 1 geometric zeros 54\n')
        assert collect.ranges(st,[log])
        negative(collect.ranges,st,[log,log])
    print(st,'synthetic unit tests passed, no real logs used')

if __name__=='__main__':
    for st in collect.degree:test(st)
