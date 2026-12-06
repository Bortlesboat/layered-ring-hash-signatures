import sys, random, itertools
from math import log2
from ring import Ring
rng = random.Random(3)
def count_under(bound, c, E):
    arr=[1]+[0]*E
    for a in bound:
        new=[0]*(E+1)
        for s,v in enumerate(arr):
            if v:
                for e in range(min(a,E-s)+1): new[s+e]+=v
        arr=new
    return arr[E]
print(' g  c  E | bits/val  N bits | 2 sigs keep (bits)  net/step | 3 sigs | one sibling freed x')
for g,c,E in [(6,4,12),(6,4,9),(6,4,6),(6,4,4),(6,3,6),(6,2,6),(6,2,4),(6,2,3),(6,1,3),(6,1,2),(8,2,6),(8,2,4),(8,1,4),(8,1,3),(8,3,6),(12,1,4),(12,2,6),(12,1,6),(4,2,3),(4,4,4),(8,4,6),(12,4,6),(16,1,5),(16,2,6),(24,1,6),(48,1,10),(48,1,14)]:
    R = Ring(1019, 48*((g+47)//48 if False else 1)-1 if 48%g==0 else g-1, c, g, E)
    N = R.N
    m2=m3=f1=0; T=3000
    for _ in range(T):
        a=R._codeword(rng); b=R._codeword(rng); d=R._codeword(rng)
        m2+=count_under([max(x,y) for x,y in zip(a,b)],c,E)
        m3+=count_under([max(x,y,z) for x,y,z in zip(a,b,d)],c,E)
        i=rng.randrange(g); fr=list(a); fr[i]=c; f1+=count_under(fr,c,E)
    m2/=T; m3/=T; f1/=T
    print(f'{g:2d} {c:2d} {E:2d} | {log2(N)/g:6.2f}  {log2(N):6.2f} | {log2(m2):6.2f}  {(log2(m2)-g)/g:+.2f} | {log2(m3):6.2f} | {f1:6.1f}')
