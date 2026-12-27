# Own check for #1138, written from the definition.
# (1) Full recomputation for x = 10^3..10^6: sieve, d = largest gap with first prime < x,
#     then min/max over integer y in (x/2, x) of R = (pi(y+Cd)-pi(y)) / (Cd/ln y).
# (2) For x = 10^7..10^11: at every listed argmin/argmax y, count primes in (y, y+Cd] with a
#     deterministic Miller-Rabin test and recompute R and the count.
import sys, math, re
def mr(n):
    if n<2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0: return n==p
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
rows={}; cur=None
for l in open(sys.argv[1]):
    m=re.match(r'x=(\d+) d=(\d+)',l)
    if m: cur=(int(m.group(1)),int(m.group(2))); continue
    m=re.match(r'\s*C=([\d.]+) min ([\d.]+) at y=(\d+) count=(\d+)\s+max ([\d.]+) at y=(\d+) count=(\d+)',l)
    if m: rows[(cur[0],float(m.group(1)))]=(cur[1],)+tuple(float(g) if '.' in g else int(g) for g in m.groups()[1:])
bad=0
N=2*10**6
sv=bytearray([1])*(N+1); sv[0]=sv[1]=0
for i in range(2,int(N**.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(sv[i*i::i]))
pi=[0]*(N+1); c=0
for i in range(N+1): c+=sv[i]; pi[i]=c
primes=[i for i in range(N+1) if sv[i]]
for k in range(3,7):
    x=10**k
    d=max(primes[i+1]-primes[i] for i in range(len(primes)-1) if primes[i]<x)
    for C in (1.5,2.0,3.0,4.0):
        L=int(C*d) if C*d==int(C*d) else C*d
        Lf=math.floor(C*d)
        best_min=(9,0,0); best_max=(-1,0,0)
        for y in range(x//2+1,x):
            cnt=pi[y+Lf]-pi[y]; R=cnt/(C*d/math.log(y))
            if R<best_min[0]: best_min=(R,y,cnt)
            if R>=best_max[0]: best_max=(R,y,cnt)
        e=rows[(x,C)]
        ok = e[0]==d and abs(e[1]-best_min[0])<1e-8 and e[2]==best_min[1] and e[3]==best_min[2] and abs(e[4]-best_max[0])<1e-8 and e[5]==best_max[1] and e[6]==best_max[2]
        bad+=not ok
        print('full x=10^%d C=%s d=%d min %.9f y=%d c=%d max %.9f y=%d c=%d %s'%(k,C,d,*best_min,*best_max,'OK' if ok else 'MISMATCH'))
for (x,C),e in sorted(rows.items()):
    if x<10**7: continue
    d=e[0]; Lf=math.floor(C*d)
    for (R0,y,c0) in ((e[1],e[2],e[3]),(e[4],e[5],e[6])):
        cnt=sum(1 for n in range(y+1,y+Lf+1) if mr(n)); R=cnt/(C*d/math.log(y))
        ok= cnt==c0 and abs(R-R0)<1e-8; bad+=not ok
        print('point x=%d C=%s y=%d count %d R %.9f %s'%(x,C,y,cnt,R,'OK' if ok else 'MISMATCH'))
print('mismatches',bad)
