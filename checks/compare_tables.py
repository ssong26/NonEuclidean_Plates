"""Compare the outputs with the numbers printed in Section 11 of the paper.
Values below 1e-9 are at rounding level and are only checked to stay below 1e-8. Exit code 1 on failure."""
import re,sys,os
o=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs')
rd=lambda n:open(os.path.join(o,n)).read()
num=lambda s:[float(v) for v in re.findall(r'\d\.\d+e[-+]\d+',s)]
F={8:(1.5e-3,9.4e-5,1.7e-5,1.1e-6),16:(5.2e-4,6.7e-6,1.3e-6,2.0e-8),32:(1.4e-4,4.5e-7,8.7e-8,3.2e-10)}
P={8:(3.6e-2,9.9e-4,9.4e-5,2.5e-6),16:(1.8e-2,1.3e-4,1.2e-5,8.0e-8),32:(9.1e-3,1.6e-5,1.5e-6,2.5e-9)}
Z={8:(4.0e-4,4.7e-6,1.2e-7,2e-9),16:(2.4e-5,8.2e-8,4.4e-10,3.3e-10),24:(4.6e-6,7.3e-9,4.4e-10,3.5e-10)}
bad=n=0
def cmp(name,got,want,tol):
    global bad,n
    n+=1;ok=got<1e-8 if want<1e-9 else abs(got/want-1)<=tol
    if not ok: bad+=1;print('MISMATCH',name,got,want)
for l in rd('coil_check.txt').splitlines():
    k,_,K=l.split()[:3];t={'F':F,'P':P}[k][int(K)]
    for i,(g,w) in enumerate(zip(num(l.split('max')[0]),t)): cmp((k,K,i+1),g,w,.3 if w<1e-7 else .06)
for l in rd('zigzag_check.txt').splitlines():
    if l.startswith('K '):
        K=int(l.split()[1]);v=num(l)
        for i in range(4): cmp(('fold',K,i+1),max(v[3*i:3*i+3]),Z[K][i],.3 if Z[K][i]<1e-8 else .06)
for l in rd('zigzag_energy.txt').splitlines():
    e=float(re.search(r'E/h\^1.5=\s*([\d.]+)',l).group(1))
    if 'it4' not in l: continue
    if l.startswith('L1 K 4'): cmp(l[:22],e,48.64,1e-3)
    if l.startswith('L1 K 8'): cmp(l[:22],e,289.6,1e-3)
    if l.startswith('L2 K 8'): cmp(l[:22],e,424.8,.013)
c=rd('coil_energy.txt')
for K in (16,24):                                   # (F): E/(h^2 K^2) constant after 7 steps
    v=[float(x) for x in re.search(r'K %d it7 metric err \S+\s+(.*)'%K,c).group(1).split()]
    cmp(('F energy',K),max(v)/min(v),1.,.01)
s=[float(x) for x in re.search(r'gen K 16 it4.*slopes \[\s*(.*?)\s*\]',c).group(1).split()]
cmp('P energy slope',max(s)/min(s),1.,.01)          # (P): linear growth in log(1/h)
print('%d comparisons, %d mismatches'%(n,bad));sys.exit(bad>0 or n!=51)
