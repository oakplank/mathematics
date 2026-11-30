"""Check the finite borrow certificates used in the target-side sieve."""

from functools import cache
from math import comb, gcd, prod
from random import Random


def valuation(x, p):
    count = 0
    while x % p == 0:
        x //= p
        count += 1
    return count


def factorial_valuation(n, p):
    result = 0
    while n:
        n //= p
        result += n
    return result


def choose_valuation(m, a, p):
    return factorial_valuation(m, p) - factorial_valuation(a, p) - factorial_valuation(m-a, p)


@cache
def rising(m, r, p):
    factors = [valuation(m-i, p) for i in range(r)]
    return sum(factors), max(factors), factors.index(max(factors))


def credit(m, a, p, r, J, d, t):
    """Return individual lower and upper-window borrow levels."""
    needed, H, i = rising(m, r, p)
    assert H <= d and J <= d and r < p**J
    low = set(range(J, H+1)) if a % (p**J) > i else set()
    high = set()
    for j in range(d, t):
        power = p**j
        if (a // power) % p > (m // power) % p:
            high.add(j+1)
    assert low.isdisjoint(high)
    levels = low | high
    assert all(a % p**level > m % p**level for level in levels)
    v = choose_valuation(m, a, p)
    assert len(levels) <= v
    assert needed <= r // (p-1) + H
    if len(low) >= H-J and len(high) >= r // (p-1) + J:
        assert v >= needed
        return True
    return False


def small_exact_rows():
    # These controls compare Legendre's formula, the borrow definition,
    # and the actual integer binomial coefficient, independently.
    total = large = failed = medium = 0
    joint_pass = joint_failure = 0
    for n, r in [(35, 2), (71, 3), (47, 5), (96, 6), (198, 8), (317, 10), (447, 13)]:
        m = n+r
        W = prod(range(n+1, m+1))
        primes = [p for p in range(2, m+1) if all(p % j for j in range(2, int(p**.5)+1))]
        for a in range(1, m):
            b = comb(m, a)
            actual = b % W == 0
            all_val = True
            for p in primes:
                wanted, H, i = rising(m, r, p)
                calculated = choose_valuation(m, a, p)
                assert calculated == valuation(b, p)
                assert wanted == valuation(W, p)
                all_val &= calculated >= wanted
                if not wanted:
                    continue
                if p>r and a%p>=r:
                    assert calculated>=wanted==H
                    large += 1
                if p>r and a%p<r and calculated<wanted:
                    failed += 1
                J=1
                while p**J<=r:
                    J+=1
                t=1
                while p**t<=m:
                    t+=1
                d=max(J,H)
                if d<=t:
                    medium+=int(credit(m,a,p,r,J,d,t))
                total+=1
            assert all_val == actual
            joint_pass+=int(actual)
            joint_failure+=int(not actual)
    assert min(large,failed,medium,joint_pass,joint_failure)>0
    return total, large, failed, medium, joint_pass, joint_failure


def high_valuation_stress():
    # Deliberately force a long low zero run, a disjoint partly favourable
    # top window, and different progressions through the same target.
    rng=Random(295400)
    tests=strong=negative=high_rejections=0
    for p,r,J,d,t in [(7,16,2,8,24),(13,22,2,7,18),
                      (19,37,2,6,16),(37,11,1,6,16),(67,107,2,6,18)]:
        for wanted_H in (J-1, J, d-1, d):
            i=rng.randrange(r)
            m=p**t+sum(rng.randrange(p)*p**j for j in range(d+1,t))
            m+=p**wanted_H+i
            _,H,i=rising(m,r,p)
            if H>d:
                assert (m-i)%p**(d+1)==0
                high_rejections+=1
                continue
            for step in (1,6,35,143):
                if gcd(p,step)>1:
                    continue
                start=rng.randrange(m//5,m//2)
                for j in range(160):
                    a=start+step*j
                    strong+=int(credit(m,a,p,r,J,d,t))
                    tests+=1
            # Dropping the low-residue safeguard can add fake levels.
            a=(m//(2*p**J))*(p**J)
            if H>=J and not a%p**J>i and a%p**J<=m%p**J:
                negative+=1
    assert min(strong,negative,high_rejections)>0
    return tests,strong,negative,high_rejections


def target_fibres():
    # For a target shifted by the other coordinates, check the copied
    # residue formula at 2 and 3, including reversed argument order.
    def digit_sum(v,p):
        s=0
        while v:
            s+=v%p
            v//=p
        return s
    total=0
    for n in (4011,10007,15653,65519):
        for z in (0,n//8):
            w=n+11-z
            for a in range(15,w-1,16):
                b=w-a
                if (b+1)%27:
                    continue
                for x,y,p,Q,J in [(a,b,2,16,4),(b,a,3,27,3)]:
                    j=(x+1)//Q
                    h,v=divmod(w+1,Q)
                    assert digit_sum(x,p)+digit_sum(y,p)==(p-1)*J+digit_sum(j-1,p)+digit_sum(h-j,p)+digit_sum(v,p)
                    total+=1
    return total


if __name__=='__main__':
    print('small checks, certified large-prime cases, negative controls, certified medium cases, full passing and failing splits', small_exact_rows())
    print('long-valuation progression checks, certified medium cases, unsafe unscreened starts, genuinely high-valuation rejected rows', high_valuation_stress())
    print('fixed-target digit identities', target_fibres())
