#!/usr/bin/env python3
"""Exact witnesses that distinguish zero-frequency and positive-frequency issues."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import generate as b
from verify import norm_direct, hurwitz, det

if not __debug__: raise RuntimeError("Enable assertions (omit -O).")
sigma = F(3,4)
ps = tuple(tuple(tuple(sum(p[k][j]*comb(k,r)*(-sigma)**(k-r)
    for k in range(r,len(p))) for j in range(4))
    for r in range(len(p))) for p in b.family('perturbed'))
omega = F(1,2)
pairs = ((0,0),(0,1),(2,5))
values=[]
for i,j in pairs:
    # Independent polarization by quaternion-polynomial multiplication.
    co=tuple((a-c-d)/2 for a,c,d in zip(
        norm_direct(b.padd(ps[i],ps[j])),norm_direct(ps[i]),norm_direct(ps[j])))
    assert co==b.polar(ps[i],ps[j])
    re,im=b.reim(co)
    values.append((sum(c*omega**k for k,c in enumerate(re)),
                   sum(c*omega**k for k,c in enumerate(im))))
expected=[(F(465645,4096),F(401820,4096)),
          (F(-147795,4096),F(-82020,4096)),
          (F(-90995,4096),F(-110180,4096))]
assert values==expected
weights=tuple(F(n,4662144) for n in (918817,1535537,2207790))
assert min(weights)>0 and sum(weights)==1
assert all(sum(a*z[k] for a,z in zip(weights,values))==0 for k in (0,1))
assert {i for ij in pairs for i in ij}=={0,1,2,5}
# Dividing the imaginary coordinate by nonzero omega keeps this same witness.
assert sum(a*z[1]/omega for a,z in zip(weights,values))==0
result={'status':'all exact witness checks passed','sigma':sigma,'omega':omega,
        'pairs_one_based':[(i+1,j+1) for i,j in pairs], 'values':values,
        'weights':weights,'face_one_based':[1,2,3,6],
        'conclusion':'The unreduced norm-control enclosure contains zero at a strictly positive frequency on this face. Frequency subdivision alone cannot repair that enclosure.'}
# Affine dimension, then the interior member of the tetrahedron (2,3,4,6).
raw=b.family('perturbed')
coords=[tuple(p[0])+(p[2][2],) for p in raw]
minor=det([[x-y for x,y in zip(c, coords[0])] for c in coords[1:]])
assert minor==3456
alpha=tuple(F(n,10) for n in (0,1,2,2,0,5))
assert sum(alpha)==1 and [k+1 for k,x in enumerate(alpha) if x>0]==[2,3,4,6]
p=b.blend(raw,[alpha])[0]
sigma=F(79,100)
q=tuple(tuple(sum(p[k][j]*comb(k,r)*(-sigma)**(k-r)
    for k in range(r,len(p))) for j in range(4)) for r in range(len(p)))
norm=norm_direct(q)
assert norm==b.polar(q,q)
deltas=hurwitz(norm)
assert all(x>0 for x in deltas[:4]) and -43408<deltas[4]<-43407
assert deltas[5]==norm[0]*deltas[4]<0
interior={'shift_sigma':sigma,'weights':alpha,'unshifted_coefficients':p,
          'shifted_coefficients':q,'shifted_norm_in_ascending_powers':norm,
          'hurwitz_determinants':deltas,'fifth_determinant_strict_bounds':[-43408,-43407],
          'conclusion':'The shifted norm fails the strict Hurwitz test.'}
results=b.enc({'affine_minor':minor,'positive_frequency':result,'relative_interior':interior})
if __name__=='__main__':
    import sys
    file=Path(__file__).with_name('witnesses.json')
    if '--write' in sys.argv:
        file.write_text(json.dumps(results,indent=2)+'\n')
    assert json.loads(file.read_text())==results
    print(json.dumps(results,indent=2))
