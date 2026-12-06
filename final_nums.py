import sys, time
from math import log2, lgamma, log, exp
import numpy as np
from ring_exact import RingExact
import shrincs_search as S, shrincs_search2 as S2
import compare
M=S.M
base=M.spx_metrics(**S.BIP)
def ring_final(m,D,c,g,E,h,ht,margin=1.0,nmax=3):
    qg=[1,2,3,4,6,8,12,16,24,32,48,64,96,128,160,192,256,320,400]
    lam=2.0**(40-h); pm=np.array([exp(-lam+q*log(lam)-lgamma(q+1)) for q in range(1,401)])
    X=RingExact(m,c,g,E,nmax=nmax,shared=True); ng=(D+1)//g
    col=[X.coverage(q,{ng},m)[ng] for q in qg]
    b=-log2(float((pm*2.0**np.interp(np.arange(1,401),qg,np.log2(col))).sum()))
    z=128+margin-b; k=(m-1).bit_length()
    build=m*(c+2)+D*m*(c+1)+(m-1)
    hs,hg,hv=S2.ht_wc(*ht)
    sg=hg+build+2**z+7; sv=4+hv+2+ng*E+D*(c+1)+1+k
    print(f'RING m={m} D={D} c={c} g={g} E={E} h={h} ht={ht}: N/block {X.N} first-use {log2(m)+D+ng*log2(X.N):.1f}')
    print('   curve', {q: round(-log2(v),1) for q,v in zip(qg,col) if q in (1,2,4,8,16,32,64,128)})
    print(f'   bits before retry {b:.2f}  retry bits {z:.2f} ({2**z:,.0f} tries)  ring build {build:,}  tree sign {hg:,}  total sign {sg:,.0f} = {sg/base["sg"]:.3f}x')
    print(f'   verify {sv} = {sv/base["sv"]:.3f}x   size {1+hs+4+16*(k+D+1)}  tree part {hs}  bottom key {4+16*(k+D+1)}  values {k+D+1}')
ring_final(1019,44,6,5,12,37,(37,4,16,2,225),nmax=2)
print('same set with three signatures tracked:'); ring_final(1019,44,6,5,12,37,(37,4,16,2,225),nmax=3)
ring_final(16381,44,4,5,8,33,(33,3,64,0,985))
# BGS-CC at 1x
args=(1,5,10,1,5,[2,4,4,5,4,4],10,141312)
cur=compare.bgs_curve(args[0],args[1],args[2],args[3],args[4],args[5],args[6],qmax=70)
f=M.bgs_fts_metrics(37,*args); hs,hg,hv=S2.ht_wc(37,4,16,2,225)
print('BGS 1x: fts',f,'cover bits',round(M.bgs_cover_bits(37,*args,40),3),'retry bits',round(-log2(M.bgs_acceptance(1,10,args[5],10,141312)),2))
print('   per-bucket curve (signatures in the same bucket)', {q: round(cur[q],1) for q in (1,2,4,8,16,32)})
B=2**args[3]   # buckets per bottom key; a signature lands in the target's bucket with probability 1/B
def per_key(q): return -log2(sum(exp(lgamma(q+1)-lgamma(j+1)-lgamma(q-j+1))*B**-j*(1-1/B)**(q-j)*2.0**-cur[j] for j in range(1,q+1)))
print('   per-key curve (signatures under the same bottom key)', {q: round(per_key(q),1) for q in (1,2,4,8,16,32,64)})
print('   total size',1+hs+f['size'],'sign',hg+f['sg']+7, round((hg+f['sg']+7)/base['sg'],3),'verify',4+hv+f['sv'], round((4+hv+f['sv'])/base['sv'],3),'tree part',hs)
print('hypertree 1x: heights',S2.heights(37,4),'values/layer',M.wots_len1(16)-2,'attempts/layer', -(-2**128//S.wotsc_count(16,2,225)))
print('hypertree 8x: heights',S2.heights(33,3),'values/layer',M.wots_len1(64),'attempts/layer', -(-2**128//S.wotsc_count(64,0,985)), 'centre', M.SWN[64])
print('BIP', base)
