from fractions import Fraction
from itertools import combinations_with_replacement as multisets, combinations, permutations
from math import comb
from pathlib import Path
import copy
import json

C = Fraction(309069183739, 126000000000)
ROOT = Path(__file__).parent

def require(test, name):
    if not test:
        raise ValueError(name)

def check(data):
    """Check all inequalities on multisets. Equal labels retain multiplicity."""
    tables, mix = data['tables'], data['mixture']
    total = sum(v[1] for v in mix)
    require(total == 10**10 and len(mix) == 41, 'mass')
    costs = [Fraction() for _ in range(121)]
    count = 0
    for name in sorted(tables):
        q = int(name[-1])
        idx = dict(zip(multisets(range(q), 3), map(int, tables[name]), strict=True))
        m = 1 + max(idx.values())
        prob = [0]*m
        for tri, i in idx.items():
            prob[i] += len(set(permutations(tri)))
        require(sum(prob) == q**3 and min(prob) > 0, 'classes')
        # A four-multiset is in sorted order. Its four deletions also are.
        rows = [tuple(idx[t] for t in combinations(u, 3)) for u in multisets(range(q), 4)]
        require(len(rows) == comb(q+3,4), 'rows')
        for label, weight, left, right in mix:
            if label != name:
                continue
            count += 1
            require(type(weight) is int and weight > 0, 'weight')
            for vec in (left, right):
                require(len(vec)==m and all(type(x) is int and 0<=x<=120 for x in vec), 'threshold')
                require(all(sum(vec[i] for i in row)<=120 for row in rows), 'capacity')
            for n,x,y in zip(prob,left,right,strict=True):
                a,b = sorted((x,y))
                require(b > 0, 'atom at zero')
                p = Fraction(n * weight, q**3 * total)
                for j in range(121):
                    if j>=b:
                        costs[j]+=p
                    elif j>a:
                        costs[j]+=p*Fraction(j-a,b-a)
    require(count==len(mix), 'unrecognised label')
    require(costs[0]==0 and costs[-1]==1, 'endpoints')
    ratios=[costs[j]*120/j for j in range(1,121)]
    require(all(v<=C for v in ratios) and ratios[41]==C, 'bound')
    return max(ratios)

def main():
    data=json.loads((ROOT/'segments.json').read_text())
    print('Four-set mixture:',check(data),'at 42/120.')
    for error,i,new in [('mass',1,0), ('capacity',2,[120]*3), ('atom at zero',2,[0]*3)]:
        t=copy.deepcopy(data)
        if error=='atom at zero':
            t['mixture'][0][3]=new
        t['mixture'][0][i]=new
        try:
            check(t)
        except ValueError as ex:
            if str(ex)!=error:
                raise
        else:
            raise RuntimeError('invalid data accepted')
    print('41 segments, 120 positive breakpoints, 3 altered inputs rejected.')

if __name__=='__main__':
    main()
