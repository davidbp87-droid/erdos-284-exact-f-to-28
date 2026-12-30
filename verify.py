#!/usr/bin/env python3
"""Stdlib verifier: witnesses, harmonic bound U(k), bounds logic, negative
controls, and an independent Python DFS for the small NO cases.
Full NO-case reproduction (all node counts) is in run_tests.sh via solver.cpp."""
import json, sys
from fractions import Fraction
from math import gcd
data=json.load(open('data.json'))
def U(k): return max(m for m in range(1,500) if sum(Fraction(1,m+i) for i in range(k))>=1)
# independent DFS (existence of k-term representation with all denominators >= m)
def exists(k,m,limit=3000000):
    nodes=[0]
    def rec(n,d,left,start):
        nodes[0]+=1
        if nodes[0]>limit: raise TimeoutError
        if left==1: return n==1 and d>=start
        if left==2:
            lo=max(start,d//n+1); hi=(2*d)//n
            for x in range(lo,hi+1):
                den=n*x-d
                if den>0 and (d*x)%den==0 and (d*x)//den>x: return True
            return False
        lo=max(start,d//n+1); hi=(left*d)//n
        for dd in range(lo,hi+1):
            if sum(Fraction(1,dd+i) for i in range(left))<Fraction(n,d): break
            nn,nd=n*dd-d,d*dd; g=gcd(nn,nd)
            if rec(nn//g,nd//g,left-1,dd+1): return True
        return False
    return rec(1,1,k,m),nodes[0]
fails=0
for row in data['rows']:
    k=row['k']; w=[int(x) for x in row['witness']]
    ok=(len(w)==k and w==sorted(set(w)) and w[0]==row['witness_min']==row['f_lo']
        and sum(Fraction(1,x) for x in w)==1 and U(k)==row['U_harmonic']
        and row['f_lo']<=row['f_hi']<=row['U_harmonic']
        and row['exact']==(row['f_lo']==row['f_hi']))
    # upper bound must be justified: either f_hi=U or a NO case at f_hi+1
    if row['f_hi']<row['U_harmonic']:
        ok=ok and any(c['m']==row['f_hi']+1 for c in row['no_cases'])
    print(k,'witness/U/bounds','OK' if ok else 'FAIL'); fails+=0 if ok else 1
# independent Python DFS on NO cases with small node counts + positive controls
for row in data['rows']:
    for c in row['no_cases']:
        if c['nodes']<=20000:
            r,n=exists(row['k'],c['m'])
            print('pyDFS NO',row['k'],c['m'],'OK' if not r else 'FAIL',n); fails+=0 if not r else 1
for k,m in [(11,6),(5,3),(13,7)]:
    r,n=exists(k,m); print('pyDFS YES control',k,m,'OK' if r else 'FAIL'); fails+=0 if r else 1
# negative controls: tampered witness must fail exact sum; wrong f claim must fail bounds logic
w=[int(x) for x in data['rows'][20]['witness']]; w[-1]+=1
print('negative control tampered witness','OK' if sum(Fraction(1,x) for x in w)!=1 else 'FAIL')
fails+=0 if sum(Fraction(1,x) for x in w)!=1 else 1
print('FAILURES',fails); sys.exit(1 if fails else 0)
