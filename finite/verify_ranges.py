"""Independent checker. No Java, external packages or floating-point square tests.
Usage:
    python verify_ranges.py part_*.gz
    python verify_ranges.py part_*.gz --show 12345
"""
import argparse
from glob import glob
from gzip import open as gzopen
from math import isqrt
from struct import iter_unpack, unpack

MASK=(1<<21)-1
def require(valid, error):
    if not valid:
        raise ValueError(error)

def header(path):
    with gzopen(path,'rb') as f:
        magic,lo,hi=unpack('>III',f.read(12))
    require(magic==0x53513331 and 2<=lo<=hi and 3*hi<=MASK, f"bad header {path}")
    return lo,hi,path

def check(lo,hi,path,show=None):
    # slot[v] stores the smallest member of the triple currently containing v.
    slot=[0]*(3*hi+1)
    peak=total=changes=0
    at=None
    with gzopen(path,'rb') as f:
        f.read(12)
        for n in range(lo,hi+1):
            k=unpack('>I',f.read(4))[0]
            require(0<k<=n,f"bad length at {n}")
            block=f.read(8*k)
            require(len(block)==8*k,f"incomplete at {n}")
            fresh={}
            broken=set()
            new_bound=3*n
            for rec, in iter_unpack('>Q',block):
                a,b,c=rec>>42,(rec>>21)&MASK,rec&MASK
                if not 0<a<b<c<=new_bound:
                    raise ValueError((path,n,'range',a,b,c))
                prod=a*b*c+1
                r=isqrt(prod)
                if r*r!=prod:
                    raise ValueError((path,n,'square',a,b,c))
                if a in fresh or b in fresh or c in fresh:
                    raise ValueError((path,n,'repeated',a,b,c))
                fresh[a]=fresh[b]=fresh[c]=a
                broken.update((slot[a],slot[b],slot[c]))
            broken.discard(0)
            d=len(broken)
            require(k-d==(n if n==lo else 1),f"incomplete cover at {n}")
            # The 3k fresh labels belong to a union of d old triples and all
            # new labels. Its size is exactly 3k, so all those labels occur.
            for v,x in fresh.items():slot[v]=x
            if n==show:
                groups={}
                for j,x in enumerate(slot[1:3*n+1],1):
                    groups.setdefault(x,[]).append(j)
                require(len(groups)==n and all(len(g)==3 for g in groups.values()),'coverage')
                for a,b,c in groups.values():
                    print(a,b,c,isqrt(a*b*c+1))
            if d>peak: peak=d;at=n
            changes+=d
            total+=k
        require(f.read(1)==b'',f"unparsed data in {path}")
    print(f"PASS n={lo}..{hi}, partitions={hi-lo+1}, new_triples={total}, "
          f"max_replaced={peak} at {at}, mean_replaced={changes/max(1,hi-lo):.3f}",flush=True)
    return total

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('files',nargs='+')
    p.add_argument('--show',type=int)
    p.add_argument('--start',type=int,default=2,help="first n requested")
    args=p.parse_args()
    files=sorted(header(f) for pat in args.files for f in (glob(pat) or [pat]))
    last=args.start-1
    total=0
    for lo,hi,path in files:
        require(lo==last+1,f"expected {last+1}, found {lo}")
        total+=check(lo,hi,path,args.show)
        last=hi
    require(args.show is None or args.start<=args.show<=last,'requested partition not in files')
    print(f"Verified every n from {args.start} to {last} with {total} new square identities.")
