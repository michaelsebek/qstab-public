#!/usr/bin/env python3
"""Exact rational convex-polygon separation used by the comparison scripts.

The edge-normal candidates make the strict-separation existence test complete
for a finite planar point set. Extra simple directions select a compact
certificate; they are not a restriction to coordinate separators.
"""
from fractions import Fraction as Q
from math import gcd,lcm

def enc(x):
    if isinstance(x,Q): return str(x)
    if isinstance(x,dict): return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [enc(v) for v in x]
    return x

def cross(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])

def hull(points):
    p=sorted(set(points))
    if len(p)<=1:return p
    lower=[]
    for x in p:
        while len(lower)>1 and cross(lower[-2],lower[-1],x)<=0:lower.pop()
        lower.append(x)
    upper=[]
    for x in reversed(p):
        while len(upper)>1 and cross(upper[-2],upper[-1],x)<=0:upper.pop()
        upper.append(x)
    return lower[:-1]+upper[:-1]

def primitive(v):
    z=lcm(*(q.denominator for q in v))
    nums=[int(q*z) for q in v]
    d=gcd(abs(nums[0]),abs(nums[1]))
    return tuple(n//d for n in nums) if d else (0,0)

def separator(points):
    p=hull(points)
    if not p:return None
    candidates={(1,0),(-1,0),(0,1),(0,-1)}
    avg=[sum(x[k] for x in p)/len(p) for k in (0,1)]
    scale=max(map(abs,avg))
    if scale:
        for m in (1,2,4,8,16,32):
            candidates.add(tuple(round(m*x/scale) for x in avg))
    if len(p)>1:
        for a,b in zip(p,p[1:]+p[:1]):
            candidates.add(primitive((a[1]-b[1],b[0]-a[0])))
    else:candidates.add(primitive(p[0]))
    valid=[]
    for h in candidates:
        if not any(h):continue
        eps=min(h[0]*x+h[1]*y for x,y in p)
        if eps>0:valid.append((eps/(abs(h[0])+abs(h[1])),h,eps))
    if not valid:return None
    # Prefer a simple normal whenever it achieves at least 1/4 the best gap.
    best=max(v[0] for v in valid)
    valid=[v for v in valid if v[0]>=best/4]
    valid.sort(key=lambda z:(max(map(abs,z[1])),sum(map(abs,z[1])),-z[0],z[1]))
    gap,h,eps=valid[0]
    return h,eps,gap

