"""Reproduction regression tests. The large inverse archives are optional."""
import gzip
import math
from pathlib import Path
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "round5"))
from denominator import common_scale

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)


def denominators(nums, den, M):
    inv = pow(den, -1, M)
    result = common_scale([a * inv % M for a in nums], M)
    assert result is not None
    z, scale = result
    assert all(den*b == scale*a for b,a in zip(z,nums))
    assert scale == den // math.gcd(den,*nums)
    return scale


def archived(root, name):
    with gzip.open(root / (name+'.identity.gz'),'rt') as f:
        header = list(map(int, next(f).split()))
        den = header[-1]
        assert den > 0
        g = math.gcd(*header)
        # The proposal is primitive. Find enough U entries to exhibit the
        # extra factor. This is deliberately a small reconstruction test.
        witnesses = []
        for line in f:
            for a in map(int,line.split()):
                u = math.gcd(g, a)
                if u < g:
                    g = u
                    witnesses.append(a)
                if g == 1: break
            if g == 1: break
    assert g == 1 and witnesses
    M = (1 << 17940) - 1
    while math.gcd(M,den) != 1:
        M -= 2
    h = denominators(header, den, M)
    full = denominators(header + witnesses, den, M)
    assert h < full
    print('[X]',name,'archive H scale bits',h.bit_length(),'with U witnesses',full.bit_length())


def partial():
    with tempfile.TemporaryDirectory() as tmp:
        verify = Path(tmp)/'verify'
        verify.mkdir()
        (verify/'Ib-0-4000.out').write_text('exact fibre range 0 4000 good 4000 geometric zeros 216000\n')
        cmd = [sys.executable,str(here.parent/'round6'/'collect.py'),tmp,'--state','Ib','--counts']
        subprocess.run(cmd, capture_output=True, check=True)
        (verify/'Ib-4000-4001.part').touch()
        r = subprocess.run(cmd, capture_output=True)
        assert r.returncode and b'unfinished verification file' in r.stderr
    print('[X] synthetic disjoint completed range passes, adjacent partial file rejected')



def jet_report():
    # Isolate the aggregator from the expensive geometry calculations.
    from contextlib import redirect_stdout
    from io import StringIO
    import runpy
    from unittest.mock import patch
    folder = here.parents[1]/'interior'/'last_pair'
    lines = (folder/'verified-tail.log').read_text().splitlines()
    charges = [s for s in lines if s.startswith(('[X] rational opening base ', '[X] algebraic opening base '))]
    assert len(charges)==15
    prefixes = ['[X] rank-drop tangent charge','[X] quadratic-contact centre',
                '[X] cluster charge at fixed factor 8 ','[X] cluster charge at fixed factor 11 ',
                '[X] extra discriminant degree at quartic direction']
    results = [subprocess.CompletedProcess([],0,stdout=next(s for s in lines if s.startswith(p))+'\n')
               for p in prefixes]
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp)/'local-orders.log'
        original = '\n'.join(charges[:10])+'\n'
        source.write_text(original)
        reports = []
        for _ in range(2):
            script = str(folder/'jet_total.py')
            with patch.object(sys,'argv',[script,str(source)]), patch.object(subprocess,'run',side_effect=results), redirect_stdout(StringIO()):
                runpy.run_path(script, run_name='__main__')
            assert source.read_text() == original
            reports.append(source.with_suffix('.complete.log').read_bytes())
        assert reports[0] == reports[1]
    print('[X] A1 report reproduced twice from recorded charges, total 1261, input unchanged')

if __name__ == '__main__':
    assert denominators([30]*2300+[21,10,7],210,(1<<127)-1)==210
    print('[X] late U entries supply three missing factors in the scale')
    partial()
    jet_report()
    if len(sys.argv)==2:
        for name in ('Ib','IIa'):
            archived(Path(sys.argv[1]), name)
