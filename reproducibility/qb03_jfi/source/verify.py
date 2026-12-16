#!/usr/bin/env python3
"""Independent exact coverage, polynomial identity, and positivity audit."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import json,time,sys
import generate as b

def det(A):
    A=[list(map(F,row)) for row in A];n=len(A);v=F(1)
    for k in range(n):
        z=next((i for i in range(k,n) if A[i][k]),None)
        if z is None:return F(0)
        if z!=k:A[k],A[z]=A[z],A[k];v=-v
        v*=A[k][k]
        for i in range(k+1,n):
            f=A[i][k]/A[k][k]
            for j in range(k+1,n):A[i][j]-=f*A[k][j]
    return v

def norm_direct(p):
    q=tuple((a,-c,-d,-e) for a,c,d,e in p)
    z=b.pmul(p,q)
    assert all(v[1:]==(0,0,0) for v in z)
    return tuple(v[0] for v in z)

def hurwitz(c):
    a=list(reversed(c));n=len(a)-1
    return [det([[a[2*j-i+1] if 0<=2*j-i+1<=n else F(0) for j in range(k)] for i in range(k)]) for k in range(1,n+1)]

def audit(path):
    st=time.monotonic();d=json.loads(Path(path).read_text());ps=tuple(tuple(tuple(map(F,c)) for c in p) for p in d['vertices'])
    case=d.get('case','original');sigma=F(d['shift_sigma']); assert sigma in map(F,['0','1/4','1/2','5/8','7/10','3/4','79/100'])
    assert case=='perturbed' and d['mode'] in ['full','faces','triangles']
    assert (sigma==F(79,100))==(d['mode']=='triangles')
    L=8 if d['mode']=='triangles' else 7
    assert d['settings']['max_frequency_depth']==L and d['settings']['cutoff']==30
    expected=tuple(tuple(tuple(sum(p[k][j]*comb(k,r)*(-sigma)**(k-r) for k in range(r,len(p))) for j in range(4)) for r in range(len(p))) for p in b.family(case))
    assert ps==expected; n=len(ps);checks=0
    assert all(p[-1]==b.ONE for p in ps);checks+=1
    assert all(sum(x*x for x in c)<=29**2 for p in ps for c in p[:-1]);checks+=1
    deltas=[hurwitz(norm_direct(p)) for p in ps]
    assert all(v>0 for row in deltas for v in row);checks+=len(ps)
    assert d['summary']['status']=='certified'
    h0=tuple(map(F,d['endpoint_certificate']['h']))
    dots=tuple(sum(h0[k]*p[0][k] for k in range(4)) for p in ps)
    assert tuple(map(F,d['endpoint_certificate']['dot_products']))==dots and min(dots)>0
    assert all(norm_direct(p)[0]==sum(x*x for x in p[0]) for p in ps)
    checks+=len(ps)+1
    ids_expected=[tuple(range(n))] if d['mode']=='full' else list(combinations(range(n),3 if d["mode"]=="triangles" else 4))
    assert [tuple(r['indices']) for r in d['roots']]==ids_expected;checks+=1
    seen=[]
    def visit(node,w):
        nonlocal checks
        if 'leaf' in node:
            k=node['leaf'];seen.append(k);assert [tuple(map(F,a)) for a in d['leaves'][k]['weights']]==w
            checks+=1;return
        i,j=node['edge'];assert 0<=i<j<len(w)
        verts=b.blend(ps,w)
        assert (i,j)==max(combinations(range(len(w)),2),key=lambda ij:b.dist2(verts[ij[0]],verts[ij[1]]))
        mid=tuple((x+y)/2 for x,y in zip(w[i],w[j]));a=w.copy();c=w.copy();a[i]=mid;c[j]=mid
        visit(node['left'],a);visit(node['right'],c);checks+=1
    for ids,r in zip(ids_expected,d['roots']):
        visit(r['tree'],[tuple(F(int(i==j)) for j in range(n)) for i in ids])
    assert sorted(seen)==list(range(len(d['leaves'])));checks+=1
    identities=0;positive_coefficients=0;cells=0
    for leaf in d['leaves']:
        verts=b.blend(ps,[tuple(map(F,w)) for w in leaf['weights']]);ctrl=b.controls(verts)
        # Polarization verified independently through quaternion multiplication.
        ns=[norm_direct(p) for p in verts]
        for (i,j),c in zip(((i,j) for i in range(len(verts)) for j in range(i,len(verts))),ctrl):
            zz=norm_direct(b.padd(verts[i],verts[j]))
            assert c==tuple((z-x-y)/2 for z,x,y in zip(zz,ns[i],ns[j]));checks+=1
        intervals=[tuple(map(F,f['interval'])) for f in leaf['frequency_cells']]
        assert all(lo<hi for lo,hi in intervals)
        assert intervals[0][0]==0 and intervals[-1][1]==30
        assert all(x[1]==y[0] for x,y in zip(intervals,intervals[1:]));checks+=1
        for f,(lo,hi) in zip(leaf['frequency_cells'],intervals):
            h=tuple(f['h']);eps=F(f['epsilon']);gap=F(f['gap']);vals=[]
            assert eps>0 and gap==eps/(abs(h[0])+abs(h[1]));checks+=1;cells+=1
            for co in ctrl:
                re,im=b.reim(co)
                assert f['endpoint_scaled']==(lo==0)
                if f['endpoint_scaled']:
                    im_original=im
                    im=im[1:]+(F(0),)
                    assert im_original==(F(0),)+im[:-1]
                    checks+=1
                sc=tuple(h[0]*x+h[1]*y for x,y in zip(re,im));D=len(sc)-1
                bs=b.bern(sc,lo,hi); assert min(bs)>=eps
                power=[F(0)]*(D+1)
                for ell,bl in enumerate(bs):
                    for r in range(D-ell+1):power[ell+r]+=bl*comb(D,ell)*comb(D-ell,r)*(-1)**r
                shifted=[sum(sc[k]*comb(k,r)*lo**(k-r)*(hi-lo)**r for k in range(r,D+1)) for r in range(D+1)]
                assert power==shifted;vals.extend(bs);identities+=1;positive_coefficients+=len(bs);checks+=1
            assert min(vals)==eps;checks+=1
    assert identities==d['summary']['scalar_bernstein_identities'] and cells==d['summary']['frequency_cells'];checks+=1
    result={'status':'all exact checks passed','mode':d['mode'],'checks':checks,'scalar_bernstein_identities':identities,
            'positive_bernstein_coefficients':positive_coefficients,'parameter_frequency_cells':cells,
            'vertex_hurwitz_determinants':deltas,'verification_runtime_s':time.monotonic()-st,
            'scope':'all initial simplex domains, exact bisection coverage, affine constant coefficient separation at omega=0, exact transformed polynomial identities and strict Bernstein positivity for omega>0, complete frequency coverage through 30, common Cauchy tail bound, stable reference vertices','endpoint_h':h0,'endpoint_dot_products':dots,'note':'No sampling is used; scaled separation gaps are not asserted as uniform unscaled norm margins.'}
    assert max(a['parameter_depth'] for a in d['leaves'])==d['summary']['maximum_parameter_depth_seen']<=24
    assert max(c['depth'] for a in d['leaves'] for c in a['frequency_cells'])<=L
    assert d['summary']['parameter_cells']==len(seen)
    assert d['summary']['parameter_splits']==len(seen)-len(ids_expected)==len(d['terminal_failures'])
    nc=len(ctrl)
    assert d['summary']['attempted_control_polynomials']==nc*d['summary']['frequency_nodes']
    result['shift_sigma']=sigma
    result['certificate']=Path(path).name
    return result

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions (omit -O).")
    files=sys.argv[1:] or sorted(b.OUT.glob('*.json'))
    if not files: raise RuntimeError('No certificates found')
    for p in files:
        print(json.dumps(b.enc(audit(p)),indent=2),flush=True)
