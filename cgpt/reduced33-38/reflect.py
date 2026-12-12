"""Certify b A = b (1-C) by checking the seed word columns span all 39 coordinates."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'order33'))
from method import seed,ball
from moments import pivot_columns

def run(folder):
    A,b,c=seed(folder,18)
    words=['', 'A', 'AA', 'CA', 'AAA', 'CAA', 'AAAA', 'CAAA', 'AAAAA', 'CAAAA', 'ACAAA', 'AAAAAA', 'CAAAAA', 'ACAAAA', 'AAAAAAA', 'CAAAAAA', 'ACAAAAA', 'AAAAAAAA', 'CAAAAAAA', 'ACAAAAAA', 'CCAAAAAA', 'AACAAAAA', 'AAAAAAAAA', 'CAAAAAAAA', 'ACAAAAAAA', 'AACAAAAAA', 'ACCAAAAAA', 'AAAAAAAAAA', 'CAAAAAAAAA', 'ACAAAAAAAA', 'AAAAAAAAAAA', 'CAAAAAAAAAA', 'AAAAAAAAAAAA', 'CAAAAAAAAAAA', 'AAAAAAAAAAAAA', 'CAAAAAAAAAAAA', 'AAAAAAAAAAAAAA', 'AAAAAAAAAAAAAAA', 'AAAAAAAAAAAAAAAA']
    assert len(words)==39 and max(map(len,words))<=16
    cols={'':[ball.Q(1)]*39}
    for w in words[1:]:
        v=cols[w[1:]]
        cols[w]=[sum((a*u for a,u in zip(row,v)),ball.Q(0)) for row in A] if w[0]=='A' else [a*u for a,u in zip(c,v)]
    pivot_columns(list(cols.values()))
    assert not b[-1].has0()
    print('Certified 39 independent word columns through degree',max(map(len,words)),'and nonzero final weight.')
    print('Words:',','.join(w or '1' for w in words))
if __name__=='__main__':run(Path(sys.argv[1]))
