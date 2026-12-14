K=[0,1,-27,225,-825,1485,-1287,429]
rows=[('Ia',41,(1,35,13,20,24),(20,9,11),10),('Ib',29,(1,4,11,16,5),(27,21,17),6),
('IIa',31,(1,10,5,0,13),(25,26,5),22),('IIb',19,(1,2,4,17,15),(9,2,9),10)]
for name,p,f,(u,v,w),res in rows:
    inv=lambda x: pow(x%p,p-2,p)
    fc=[0]+list(f)+[0,0]   # degrees 0..7
    out=[0]*8
    G=[1,u,v]
    for i in range(1,6):
        for d,g in enumerate(G):
            if i+d<=7: out[i+d]+=g*fc[i]
        out[i+2]+=w*fc[i]*inv((i+1)*(i+2))
    diff=[(out[j]-K[j])%p for j in range(8)]
    print(name, diff[1:], 'listed',res, 'neg listed', (-res)%p)
