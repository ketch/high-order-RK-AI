import sympy as sp, pickle, sys
c,c6,c7,x,y=sp.symbols('c c6 c7 x y'); m=int(sys.argv[1])
for name,extra in [('t3',[]),('t2',[]),('pm',[x]),('L12',[y]),('L23',[y])]:
    E1,E2,E3,E5,minors=pickle.load(open('couple_%s_m%d.pkl'%(name,m),'rb'))
    eqs=[sp.numer(sp.together(e)) for e in (E1,E2,E3,E5)]
    G=sp.groebner(eqs,c6,c7,*extra,c,order='lex')
    print('==',name,'GB without h_c-in-E:',[sp.factor(g) for g in G.exprs][-3:])
    mins=[sp.numer(sp.together(e)) for e in minors]
    G2=sp.groebner(eqs+mins,c6,c7,*extra,c,order='lex')
    print('   with h_c in span{Jh1,(t-c6)h1}:',[sp.factor(g) for g in G2.exprs][-3:])
