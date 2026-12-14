"""Use unchanged rank routines on the four altered-K controls.
Only the coefficient omitted in the drop test is changed."""
from certificate import K, common, ialpha, rank_test
from implicit import substituted
import mixed_beta

def main():
    for state,p,d,change in [('Ia',41,5,10),('Ib',29,9,6),('IIa',31,9,22),('IIb',19,12,10)]:
        if state=='Ib':
            print('[M] unaltered I-beta control at the witness prime',p,flush=True)
            assert not rank_test(common(K)+substituted(state,4),d,p)
        k=K.copy(); k[7]+=change
        print('[M] planted',state,'p',p,'altered coefficient K_7 =',k[7],flush=True)
        if state=='IIb':
            mixed_beta.P=p
            full=mixed_beta.test(d,10,mixed_beta.mixed_equations(),k)
        else:
            eqs=ialpha() if state=='Ia' else substituted(state,4)
            full=rank_test(common(k)+eqs,d,p)
        assert not full
if __name__=='__main__':main()
