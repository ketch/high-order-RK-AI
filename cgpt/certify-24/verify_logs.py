from pathlib import Path
here=Path(__file__).resolve().parent
for order,stages in [(24,65),(25,71)]:
    log=(here/f'opening{"" if order==24 else "25"}.log').read_text()
    assert 'strictly lower triangular: True ; A z = C z: True' in log
    assert 'words tested: 1023; all rows of order >= length exact: True' in log
    for s in ['sJb in G: True','J(U(8)) in G: True','irreducible over Q: True','norm of disc a square in Q: False']:
        assert s in log
    for j,dim in [(7,2),(8,5),(9,8)]:
        assert f'U({j}): kernel dimension {dim}; the listed polynomials are killed: True, their rank: {dim}' in log
    assert 'consistent in all coefficients: True ; s b - 2 J b = L0 u + L1 s u + L2 J u: True ; discriminant of g equals disc: True' in log
    lines=(here/f's{stages}-p{order}.txt').read_text().splitlines()
    assert len(lines)==stages*(stages+1)//2
    for test,n in [('forest',1),('series',3)]:
        rows=[l for l in (here/f'{test}{order}.log').read_text().splitlines() if 'relative defects at orders' in l]
        assert len(rows)==n
        for row in rows:
            defects=list(map(float,row.split(':')[-1].split()))
            assert max(defects[:order])<1e-45 and defects[order]>1e-14
        print(f'{stages} stages, {test} passed through {order} and failed at {order+1}')
