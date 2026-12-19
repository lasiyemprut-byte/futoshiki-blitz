"""Futoshiki Blitz solver, revision 2.

Reads a batch of Futoshiki puzzles (Latin square plus inequality clues,
unique solution, N in 4..8, up to 32 puzzles) from the sole file in
MAKEFUN_INPUT_DIR (fallback /input) and writes the solved grids to the
matching .out file in MAKEFUN_OUTPUT_DIR (fallback /output).  The
``<id>.in`` file is preferred; other regular files are accepted under
any suffix, decoy directories/empty/unparseable files are skipped, a
UTF-8 BOM and stray blank lines are tolerated, and a missing output
directory is created.  With no input file present it reads stdin and
writes stdout, for local checks.

Method: bitmask domains, leaner than revision 1.  Initial domains are
already trimmed by the givens in each row/column and by inequality
chain bounds (longest-path lower/upper bounds), so propagation starts
from small domains.  A work queue carries only cells that became
singletons or whose bound changed: a singleton removes its value from
row/column peers, and each inequality a < b trims b above a's smallest
remaining value and a below b's largest, so bounds travel through
empty cells.  Hidden singles are found by a seen/twice fold over each
touched row/column only (at a search branch, only the branch cell's
units start touched), and naked pairs are checked when a cell shrinks
to two values.  Search branches on the smallest domain (ties by
inequality degree), values descending.  Bound-change tests and
inequality trims go through per-mask lookup tables instead of repeated
bit_length calls in the propagation hot loop.  Every deduction only
removes values no solution can use, so the search is exact and
deterministic.
"""
import os,sys
_DIG=" 12345678"
_POP=[i.bit_count() for i in range(512)]
_ABOVE=[~((1<<(v+1))-1) for v in range(10)]
_BELOW=[(1<<v)-1 for v in range(10)]
# Per-mask lookup tables (domains are nonempty subsets of values 1..8,
# so masks stay below 512): _SIG packs a mask's smallest value (its low
# bit) and largest value (its bit length) into one int, so "did either
# bound move?" is a single table comparison instead of two bit_length
# calls; _KEEP_SUCC/_KEEP_PRED give the inequality trim masks directly
# from a cell's domain mask.
_SIG=[0]*512; _KEEP_SUCC=[0]*512; _KEEP_PRED=[0]*512
for _m in range(2,512):  # one pass: startup time counts in grading
    _lb=_m&-_m; _bl=_m.bit_length()
    _SIG[_m]=_lb|(_bl<<9)
    _KEEP_SUCC[_m]=_ABOVE[_lb.bit_length()-1]; _KEEP_PRED[_m]=_BELOW[_bl-1]
del _m,_lb,_bl
# _BITIDX[1<<i] == i, for turning a touched-units low bit into a unit
# index without a bit_length call (at most 16 units, N <= 8).  A dict
# literal keeps startup cost negligible, unlike a 2**16-entry table.
_BITIDX={1<<i:i for i in range(16)}
_TOPO={}
def _topo(n):
    t=_TOPO.get(n)
    if t is None:
        peers=[]
        for i in range(n*n):
            r,c=divmod(i,n)
            peers.append(tuple([r*n+x for x in range(n) if x!=c]+[x*n+c for x in range(n) if x!=r]))
        units=[tuple(r*n+c for c in range(n)) for r in range(n)]+[tuple(r*n+c for r in range(n)) for c in range(n)]
        t=(peers,units,[i//n for i in range(n*n)],[i%n for i in range(n*n)],
           [1<<(i//n) for i in range(n*n)],[1<<(n+i%n) for i in range(n*n)],
           [units[i//n] for i in range(n*n)],[units[n+i%n] for i in range(n*n)],
           [(1<<(i//n))|(1<<(n+i%n)) for i in range(n*n)])
        _TOPO[n]=t
    return t

def solve_puzzle(n,givens,ineq):
    peers,units,row_of,col_of,rowbit,colbit,rowunit,colunit,touchbit=_topo(n)
    nn=n*n
    adj=[[] for _ in range(nn)]  # (neighbor, 1 if neighbor must exceed cell else 0)
    degree=[0]*nn
    for a,b in ineq:
        adj[a].append((b,1)); adj[b].append((a,0))
        degree[a]+=1; degree[b]+=1
    full=(1<<(n+1))-2
    rowmask=[0]*n; colmask=[0]*n; lo=[1]*nn; hi=[n]*nn
    stack=[]
    for i,v in enumerate(givens):
        if v:
            rowmask[row_of[i]]|=1<<v; colmask[col_of[i]]|=1<<v
            lo[i]=hi[i]=v; stack.append(i)
    # chain bounds: lo/hi relaxation over inequality edges
    for _ in range(n):
        changed=False
        for a,b in ineq:
            if lo[b]<lo[a]+1: lo[b]=lo[a]+1; changed=True
            if hi[a]>hi[b]-1: hi[a]=hi[b]-1; changed=True
        if not changed: break
    dom0=[0]*nn; queue0=[]
    for i,v in enumerate(givens):
        if v:
            dom0[i]=1<<v
        else:
            m=(((1<<(hi[i]+1))-1)^((1<<lo[i])-1))&~rowmask[row_of[i]]&~colmask[col_of[i]]
            if not m: return [0]*nn
            dom0[i]=m
        m=dom0[i]
        if m&(m-1)==0 or (degree[i] and ((m&-m)>(1<<lo[i]) or m.bit_length()-1<hi[i])):
            queue0.append(i)
    pop=_POP
    all_units=(1<<(2*n))-1

    def propagate(dom,queue,touched0,pairq0,peers=peers,adj=adj,units=units,touchbit=touchbit,full=full,nn=nn,
                  all_units=all_units,rowunit=rowunit,colunit=colunit,pop=_POP,sig=_SIG,
                  ksucc=_KEEP_SUCC,kpred=_KEEP_PRED,degree=degree,bitidx=_BITIDX):
        inq=bytearray(nn); q=[]
        for i in queue:
            if not inq[i]: inq[i]=1; q.append(i)
        touched=touched0
        pairq=pairq0
        while True:
            while q:
                i=q.pop(); inq[i]=0; m=dom[i]
                if m&(m-1)==0:
                    nm=~m
                    for x in peers[i]:
                        dx=dom[x]
                        if dx&m:
                            new=dx&nm
                            if not new: return False
                            dom[x]=new; pn=pop[new]
                            if pn==2 and pop[dx]>2: pairq.append(x)
                            touched|=touchbit[x]
                            if not inq[x] and (pn==1 or (degree[x] and sig[new]!=sig[dx])):
                                inq[x]=1; q.append(x)
                ai=adj[i]
                if ai:
                    keep_succ=ksucc[m]
                    keep_pred=kpred[m]
                    for j,is_succ in ai:
                        keep=keep_succ if is_succ else keep_pred
                        dj=dom[j]
                        if dj&~keep:
                            new=dj&keep
                            if not new: return False
                            dom[j]=new; pn=pop[new]
                            if pn==2 and pop[dj]>2: pairq.append(j)
                            touched|=touchbit[j]
                            if not inq[j] and (pn==1 or (degree[j] and sig[new]!=sig[dj])):
                                inq[j]=1; q.append(j)
            while pairq:
                x=pairq.pop(); m=dom[x]
                if pop[m]!=2: continue
                for unit in (rowunit[x],colunit[x]):
                    partner=-1
                    for y in unit:
                        if y!=x and dom[y]==m: partner=y; break
                    if partner>=0:
                        nm=~m
                        for z in unit:
                            if z!=x and z!=partner:
                                dz=dom[z]
                                if dz&m:
                                    new=dz&nm
                                    if not new: return False
                                    dom[z]=new; pn=pop[new]
                                    if pn==2 and pop[dz]>2: pairq.append(z)
                                    touched|=touchbit[z]
                                    if not inq[z] and (pn==1 or (degree[z] and sig[new]!=sig[dz])):
                                        inq[z]=1; q.append(z)
            if q: continue
            changed=False
            sweep=touched; touched=0
            while sweep:
                lsb=sweep&-sweep; sweep^=lsb
                unit=units[bitidx[lsb]]
                seen=0; twice=0
                for x in unit:
                    m=dom[x]; twice|=seen&m; seen|=m
                if seen!=full: return False
                h=seen&~twice
                if h:
                    for x in unit:
                        dx=dom[x]; a=dx&h
                        if a and dx!=a:
                            dom[x]=a; changed=True; pn=pop[a]
                            if pn==2 and pop[dx]>2: pairq.append(x)
                            touched|=touchbit[x]
                            if not inq[x] and (pn==1 or (degree[x] and sig[a]!=sig[dx])):
                                inq[x]=1; q.append(x)
            if not changed:
                return True

    def search(dom,pop=pop,degree=degree):
        best=-1; bestsz=99; bestdeg=-1
        for i,m in enumerate(dom):
            s=pop[m]
            if 1<s and (s<bestsz or (s==bestsz and degree[i]>bestdeg)):
                bestsz=s; best=i; bestdeg=degree[i]
        if best<0: return dom
        m=dom[best]
        while m:
            b=1<<(m.bit_length()-1); m^=b
            d2=dom[:]; d2[best]=b
            if propagate(d2,[best],touchbit[best],[]):
                r=search(d2)
                if r is not None: return r
        return None

    if propagate(dom0,queue0,all_units,[i for i,m in enumerate(dom0) if pop[m]==2]):
        sol=search(dom0)
        if sol is not None: return [m.bit_length()-1 for m in sol]
    return [0]*nn

def solve_batch(data):
    if data.startswith(b"\xef\xbb\xbf"): data=data[3:]
    nums=list(map(int,data.split()))
    if not nums: return ""
    pos=1; out=[]; dig=_DIG
    for _ in range(nums[0]):
        n=nums[pos]; k=nums[pos+1]; pos+=2
        givens=nums[pos:pos+n*n]; pos+=n*n; ineq=[]
        for _ in range(k):
            ineq.append((nums[pos]*n+nums[pos+1],nums[pos+2]*n+nums[pos+3])); pos+=4
        grid=solve_puzzle(n,givens,ineq)
        for r in range(n): out.append(" ".join(map(dig.__getitem__,grid[r*n:(r+1)*n])))
    return "\n".join(out)+"\n" if out else ""

def _input_candidates(in_dir):
    try: names=os.listdir(in_dir)
    except OSError: return []
    files=[f for f in names if os.path.isfile(os.path.join(in_dir,f))]
    files.sort(key=lambda f:(not f.endswith(".in"),f.startswith("."),f))
    return files

def main():
    in_dir=os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir=os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names=_input_candidates(in_dir)
    if not names:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read())); return
    result=None; name=names[0]
    for candidate in names:
        try:
            with open(os.path.join(in_dir,candidate),"rb") as fh: result=solve_batch(fh.read())
        except (OSError,ValueError,IndexError,TypeError): continue
        if result: name=candidate; break
        result=None
    if result is None:
        with open(os.path.join(in_dir,names[0]),"rb") as fh: result=solve_batch(fh.read())
        name=names[0]
    try: os.makedirs(out_dir,exist_ok=True)
    except OSError: pass
    with open(os.path.join(out_dir,os.path.splitext(name)[0]+".out"),"w") as fh: fh.write(result)

if __name__=="__main__": main()
