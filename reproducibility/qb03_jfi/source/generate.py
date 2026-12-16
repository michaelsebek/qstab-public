#!/usr/bin/env python3
"""Exact-rational six-generator cubic comparison with an affine zero test.

Both routes use the same rational arithmetic, frequency Bernstein bounds,
strict-separation existence test, longest-edge subdivision and frequency
limit. At omega=0 the constant-coefficient hull is separated exactly;
intervals starting at zero use the polynomial coordinates
(Re B(i omega), Im B(i omega)/omega), continuously extended to zero.
These scripts certify the stated example; they are not a general toolbox.
"""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import comb
from pathlib import Path
import argparse, json, time, sys, platform
from rational_separator import separator, enc

OUT=Path(__file__).resolve().parent / "certificates"
OUT.mkdir(exist_ok=True)
Z=(F(0),)*4
ONE=(F(1),F(0),F(0),F(0))

def qmul(x,y):
    a,b,c,d=x; A,B,C,D=y
    return (a*A-b*B-c*C-d*D,a*B+b*A+c*D-d*C,
            a*C-b*D+c*A+d*B,a*D+b*C-c*B+d*A)

def pmul(p,q):
    out=[list(Z) for _ in range(len(p)+len(q)-1)]
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            v=qmul(x,y)
            for k in range(4):out[i+j][k]+=v[k]
    return tuple(tuple(x) for x in out)

def padd(p,q,scale=F(1)):
    return tuple(tuple((p[i][k] if i<len(p) else F(0))+
                       scale*(q[i][k] if i<len(q) else F(0))
                       for k in range(4)) for i in range(max(len(p),len(q))))

def family(case='perturbed'):
    phi=((F(1),F(1),F(0),F(0)),ONE)
    psi=((F(3),F(0),F(0),F(1)),ONE)
    dirs=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
    ps=[pmul(pmul(phi,((F(2),)+tuple(F(3*x) for x in u),ONE)),psi) for u in dirs]
    if case=='perturbed':
        ps.append(padd(ps[0],((F(0),F(0),F(0),F(1)),(F(0),F(0),F(1),F(0))),F(1,5)))
        ps.append(padd(ps[0],(Z,Z,(F(0),F(0),F(2),F(0)))))
    else:raise ValueError(case)
    return tuple(ps)

def polar(p,q):
    co=[F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):co[i+j]+=sum(x*y for x,y in zip(a,b))
    return tuple(co)

def controls(vertices):
    return [polar(p,q) for i,p in enumerate(vertices) for q in vertices[i:]]

def reim(c):
    return (tuple(v*((-1)**(k//2)) if k%2==0 else F(0) for k,v in enumerate(c)),
            tuple(v*((-1)**(k//2)) if k%2 else F(0) for k,v in enumerate(c)))

@lru_cache(None)
def bern_matrix(lo,hi,D):
    w=hi-lo
    return tuple(tuple(sum(F(comb(i,r),comb(D,r))*comb(k,r)*lo**(k-r)*w**r
                           for r in range(min(i,k)+1)) for k in range(D+1)) for i in range(D+1))

def bern(c,lo,hi):
    return tuple(sum(a*b for a,b in zip(row,c) if a and b) for row in bern_matrix(lo,hi,len(c)-1))

def blend(original,weights):
    return [tuple(tuple(sum(w[j]*original[j][r][k] for j in range(len(original)))
                        for k in range(4)) for r in range(len(original[0]))) for w in weights]

def dist2(p,q):return sum((a-b)**2 for x,y in zip(p,q) for a,b in zip(x,y))

class Limit(Exception):pass

def one_run(mode, sigma, maxfreq, maxparam=24, maxnodes=100000, wall_limit=3600):
    case='perturbed'
    raw=family(case)
    ps=tuple(tuple(tuple(sum(p[k][j]*comb(k,r)*(-sigma)**(k-r) for k in range(r,len(p))) for j in range(4)) for r in range(len(p))) for p in raw)
    assert all(sum(x*x for x in c)<29**2 for p in ps for c in p[:-1])
    n=len(ps); roots=[tuple(range(n))] if mode=='full' else list(combinations(range(n),3 if mode=="triangles" else 4))
    endpoint_h=(F(9),F(36),F(-16),F(4)) if sigma else tuple(sum(p[0][k] for p in ps) for k in range(4))
    endpoint_dots=tuple(sum(a*b for a,b in zip(endpoint_h,p[0])) for p in ps)
    assert min(endpoint_dots)>0
    start=time.monotonic(); last=start; stats={'parameter_nodes':0,'parameter_splits':0,'frequency_nodes':0,
             'attempted_control_polynomials':0,'maximum_parameter_depth_seen':0}
    leaves=[]; trees=[]; terminal_failures=[]
    def freq(ctrl,lo=F(0),hi=F(30),depth=0):
        stats['frequency_nodes']+=1
        stats['attempted_control_polynomials']+=len(ctrl)
        beta=[]
        for c in ctrl:
            re,im=reim(c)
            if lo==0:im=im[1:]+(F(0),)
            beta.extend(zip(bern(re,lo,hi),bern(im,lo,hi)))
        sep=separator(beta)
        if sep:
            h,eps,gap=sep
            return [{'interval':(lo,hi),'h':h,'epsilon':eps,'gap':gap,'depth':depth,'endpoint_scaled':lo==0}]
        if depth>=maxfreq:
            terminal_failures.append({'interval':(lo,hi),'depth':depth})
            return None
        mid=(lo+hi)/2
        left=freq(ctrl,lo,mid,depth+1)
        if left is None:return None
        right=freq(ctrl,mid,hi,depth+1)
        return None if right is None else left+right
    def rec(weights,depth=0):
        nonlocal last
        now=time.monotonic()
        if stats['parameter_nodes']>=maxnodes:raise Limit('node_limit')
        if now-start>wall_limit:raise Limit('wall_limit')
        if depth>maxparam:raise Limit('parameter_depth_limit')
        stats['parameter_nodes']+=1;stats['maximum_parameter_depth_seen']=max(depth,stats['maximum_parameter_depth_seen'])
        if now-last>10:
            print(mode,'progress',stats['parameter_nodes'],'nodes',len(leaves),'leaves',round(now-start,2),'s',flush=True);last=now
        vertices=blend(ps,weights); cert=freq(controls(vertices))
        if cert is not None:
            idx=len(leaves);leaves.append({'weights':weights,'frequency_cells':cert,'parameter_depth':depth})
            return {'leaf':idx}
        i,j=max(combinations(range(len(vertices)),2),key=lambda ij:dist2(vertices[ij[0]],vertices[ij[1]]))
        mid=tuple((a+b)/2 for a,b in zip(weights[i],weights[j]));a=weights.copy();b=weights.copy();a[i]=mid;b[j]=mid
        stats['parameter_splits']+=1
        return {'edge':(i,j),'left':rec(a,depth+1),'right':rec(b,depth+1)}
    status='certified'; reason=None
    try:
        for ids in roots:
            w=[tuple(F(int(i==j)) for j in range(n)) for i in ids]
            trees.append({'indices':ids,'tree':rec(w)})
            print(mode,'completed root',len(trees),'of',len(roots),'leaves',len(leaves),flush=True)
    except Limit as e:status='inconclusive';reason=str(e)
    runtime=time.monotonic()-start
    summary={**stats,'status':status,'limit_reason':reason,'completed_roots':len(trees),'initial_roots':len(roots),
             'parameter_cells':len(leaves),'frequency_cells':sum(len(l['frequency_cells']) for l in leaves),
             'scalar_bernstein_identities':sum(len(l['weights'])*(len(l['weights'])+1)//2*len(l['frequency_cells']) for l in leaves),
             'runtime_s':runtime,
             'maximum_frequency_depth':max((f['depth'] for l in leaves for f in l['frequency_cells']),default=0),
             'minimum_separation_gap_not_global_norm_bound':min((f['gap'] for l in leaves for f in l['frequency_cells']),default=None)}
    data={'experiment':'six-vertex cubic simplex; exact comparison with affine endpoint treatment','case':case,'mode':mode,
          'environment':{'python':sys.version,'platform':platform.platform(),'timing_note':'machine-dependent wall time; includes certificate search, excludes verification and JSON writing'},
          'settings':{'cutoff':30,'max_frequency_depth':maxfreq,'max_parameter_depth':maxparam,
                      'max_parameter_nodes':maxnodes,'wall_limit_s':wall_limit,'metric':'Euclidean real polynomial coefficient metric',
                      'arithmetic':'fractions.Fraction','split':'midpoint of first longest edge','separator':'complete polygon separation with unchanged rational direction selector','endpoint_rule':'separate actual omega=0 affinely; use (Re B, Im B/omega) exactly only on intervals with lower endpoint zero'},
          'shift_sigma':sigma,'terminal_failures':terminal_failures,
          'endpoint_certificate':{'h':endpoint_h,'dot_products':endpoint_dots},
          'vertices':ps,'roots':trees,'leaves':leaves,'summary':summary}
    prefix='s'+str(sigma).replace('/','-')+'_d'+str(maxfreq)+'_'
    path=OUT/(prefix+mode+'.json');path.write_text(json.dumps(enc(data),indent=2)+'\n')
    print(json.dumps(enc(summary),indent=2),flush=True)
    return data


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('mode',choices=['full','faces','triangles'])
    args.add_argument('sigma',type=F,choices=[F(0),F(1,4),F(1,2),F(5,8),F(7,10),F(3,4),F(79,100)])
    args.add_argument('--depth',type=int,default=7)
    a=args.parse_args()
    if (a.sigma==F(79,100)) != (a.mode=='triangles'):
        args.error("Use triangles only for 79/100, and full or faces for the other rates.")
    if not __debug__: raise RuntimeError("Enable assertions (omit -O).")
    result=one_run(a.mode,a.sigma,a.depth)
    if result['summary']['status']!='certified': sys.exit(1)
