"""Exercise all stages of the determinant proof on known homogeneous pencils."""
import subprocess,sys
from pathlib import Path
w=Path(sys.argv[1])
d=w/'control';d.mkdir(exist_ok=True)
script=Path(__file__).with_name('content.py')
def make(bad=False):
    # N=4, row degrees 2 3 3 3. A_ii = k^d except for a
    # degree loss in row one. B_ii = i+1 except B_00=k.
    out=['1000003 0 1 2','7']
    for i in range(4):
        f=[str(i)+' '+str(2 if i==0 else 3)]
        for j in range(3 if i==0 else 4):
            a=[0]*8
            a[i]=int(j==(3 if i>=2 else 2))
            a[4+i]=(i+1)*int(j==int(i==0 and not bad))
            f.append(' '.join(map(str,a)))
        (d/f'integer-{i}').write_text('\n'.join(f)+'\n')
        out.extend(f)
    (d/'rows').write_text('\n'.join(out)+'\n')
def run(*args):
    return subprocess.check_output([str(w/'det4'),*map(str,args)],stderr=subprocess.PIPE,text=True)
make()
assert 'nonzero' in run('rank',d,1000003,2)
files=[]
for p in [1000003,1000033,1000037]:
    make();(d/"rows").write_text((d/"rows").read_text().replace("1000003",str(p)))
    # Mod B is proportional to k. The gcd at Y=0 is k.
    file=d/f'discover-{p}';file.write_text(run('discover',d/'rows',p,0));files.append(file)
group=d/'factors'
group.write_text(subprocess.check_output([sys.executable,str(script),'discover4',*files],text=True))
log=d/'test'
log.write_text(''.join(run('proof',d,1000003,y,group) for y in range(5)))
subprocess.run([sys.executable,str(script),'verify4',log],check=True)
lines=log.read_text().splitlines()
assert len(lines)==5
# Omission and insufficient bit coverage are rejected without inducing a core dump.
for vv in [lines[:-1],[l.rsplit(' ',1)[0]+' 999' for l in lines]]:
    log.write_text('\n'.join(vv)+'\n')
    assert subprocess.run([sys.executable,str(script),'verify4',log],capture_output=True).returncode
print('rejected missing slice and insufficient modulus')


# Remove the finite factor while keeping B invertible at 2.
import resource
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
make(True)
bad = subprocess.run([str(w/'det4'),'proof',str(d),'1000003','1',str(group)],capture_output=True)
assert bad.returncode and b'r->length' in bad.stderr
print('degree-one finite factor removed and rejected')
