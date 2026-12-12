"""Certify the archived correction and apply the original proof's full join."""
from common import *

work=Path(sys.argv[1]).resolve(); tag=sys.argv[2]; mode=sys.argv[3]
name,number=tag.split('_')
records={'b28w':(28,88),'j31P':(31,107),'Z32s':(32,115)}
if name in records:
    order,size=records[name]
    predictor=f'pred{order}'
    file=f'erk{order}_{size}_{tag}'
    if order==32:
        ref=root/f'search/solutions/s{size}_p{order}_exact{tag}.txt'
        second=work/f'{tag}.json'
    else:
        directory=root/'realization/moderate/explicit13'
        ref=root/f'search/solutions/s{size}_p{order}_exact{tag}.txt'
        second=directory/f'data/{tag}.json'
    proof_dir='certify-records-28-32'
else:
    order=34 if name=='B34a' else 33
    size=131 if order==34 else 122
    predictor={'A33t':'k16T1','A33u':'k16T2','B34a':'k17T1'}[name]
    file=f'erk{order}_{size}_{tag}'
    ref=root/f'search/solutions/s{size}_p{order}_exact{tag}.txt'
    second=root/f'realization/explicit{order}/data/{tag}.json'
    proof_dir='exact33-34'
old=root/'realization/certify30/cert2.py'
source=old.read_text()
# The same rational equations and certified assembly used for the 100-stage order-30 proof.
# Reuse both original blocks while replacing the dense numerical linear algebra between them.
sys.argv=list(map(str,[old,second,work/(file+'-open.json'),work/(predictor+'-predictor.json'),2400,work/file]))
scope={'__file__':str(old),'__name__':'__main__'}
exec(compile(source[:source.index('info = []; f0')],str(old),'exec'),scope)
chart=work/(tag+'-chart.json')
if chart.exists():
    stored=json.loads(chart.read_text())
    scope['ids'][:]=stored['ids']
    scope['DROP'].update({int(k):v for k,v in stored['drop'].items()})
    scope['KER'].update({tuple(k):v for k,v in stored['ker']})
F=scope['system']; initial=scope['V0']; first=F(initial)
if not chart.exists():
    chart.write_text(json.dumps(dict(ids=scope['ids'],drop=scope['DROP'],ker=list(scope['KER'].items()))))
if name in records:
    print('Largest residual at input:',small(biggest(first)),flush=True)
else:
    print('Residuals at archive: stages',small(biggest(first[:236])),'chain',small(biggest(first[236:])),flush=True)
print('Difference in stored vs certified scaled marks',small(biggest([R(x)-R(scope['D']['marks'][0])*r for x,r in zip(scope['D']['marks'][1:],scope['RATM'])])),flush=True)
def parameter_box():scope['ratios'][:]=scope['RATB']
path=work/(tag+'-box.json')
if mode in ('slice','refine','box'):
    isolate(F,initial,mode,path,noise=parameter_box,radius='1e-100' if name in records else '1e-190')
    sys.exit()
Z=isolate(F,initial,'read',path)
parameter_box()
scope['Z']=Z; scope['d'],scope['a'],scope['xs'],scope['st']=scope['unpack'](Z)

os.environ['CERT_COMPARE']=str(ref)
# The Lemma-D minors use the same row indices that defined the equations.
# Each remaining rectangular fit has a certified nonsingular minor.
tail=source[source.index('# Lemma D minors on the box'):source.index("print('   [N] all rooted trees by spans (midpoints):")]
start=tail.index('g = random.Random(11)')
tail=tail[:start]+tail[tail.index('marks = [R(0), a]',start):]
exec(compile(tail,str(old),'exec'),scope)
A,b=scope['AA'],scope['bb']
assert len(b)==size and not scope['eP'].has0()
from opening import compare
worst=compare(A,b,str(ref))
print('Largest scaled distance:',small(worst),flush=True)
assert worst<R('1e-10')

printed=Path(scope['fn']).read_text().splitlines()[1:]
assert len(printed)==size*(size+1)//2
errors=[]
for z,line in zip([z for row in A for z in row]+b,printed,strict=True):
    value=R(line.split()[-1])
    den=abs(value) if abs(value)>R(1) else R(1)
    errors.append(abs(z-value)/den)
error=biggest(errors)
print('Largest scaled distance to the new export:',small(error),flush=True)
assert error<R('1e-35')
# Attach uniform, outward-checked error bounds to the coefficient list.
def decimal_exponent(value):
    exponent=0
    while value < R(Fraction(1,10**(exponent+1))):
        exponent+=1
    return exponent
original_exp=decimal_exponent(worst); export_exp=decimal_exponent(error)
assert original_exp>=35 and export_exp>=35
dest=work/f's{size}_p{order}_exact{name}_{number}.txt'
dest.write_text(f'# Explicit RK, classical order {order}, {size} stages. Exact algebraic specification: cgpt/{proof_dir}/README.md, {tag}.\n'
                f'# Every coefficient differs from its archived decimal by less than 1e-{original_exp} times max(1,|archived decimal|).\n'
                f'# Every printed midpoint has error below 1e-{export_exp} times max(1,|printed midpoint|). Strict upper triangle and diagonal vanish.\n'
                +'\n'.join(printed)+'\n')
print('Uniform decimal exponents (archive, export):',original_exp,export_exp)
