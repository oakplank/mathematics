from math import comb, factorial

def digits(n, p):
    acc=0
    while n:
        n, digit=divmod(n,p)
        acc+=digit
    return acc

def window_test(center):
    # Small integer grid tests the counting translation across powers of 3 and 5.
    S,F,A,J=27,5,16,13
    W,M=16,2
    dmin=S*J+W*(M+2)
    dmax=dmin+S*J
    X=max(400,center*3//4)
    count=0
    low=r=2
    T=2
    for target in range(center-8,center+6):
        for i in range((X//4+A-1)//A, (X//2+A-1)//A):
            for h in range(F):
                offset=A*i+S*h-(target+2*T)-r-2
                lo=-((offset-dmin)//(S*F))
                hi=(dmax-1-offset)//(S*F)
                actual=[j for j in range(0,center+50) if dmin<=offset+S*F*j<dmax]
                assert actual == list(range(lo,hi+1))
                assert len(actual) in (J//F, -(-J//F))
                count+=len(actual)
    return count

def shifts_test(center):
    T=2
    r=2
    fixed=[2,3,5]
    losses={p:max(digits(i,p)+digits(2*T-i,p) for i in range(2*T+1)) for p in fixed}
    passed=all_shifts=exact_full=missed=0
    for n in range(center-8,center+6):
        target=n+r+2*T
        for a in range(target//4,target//2+1):
            b=target-a
            if any(digits(a,p)+digits(b,p)-digits(n,p)<r+losses[p] for p in fixed):continue
            passed+=1
            for u in range(2*T+1):
                a1,b1=a-u,b-(2*T-u)
                assert a1+b1==n+r
                for p in fixed:
                    lo=digits(a,p)+digits(b,p)-digits(u,p)-digits(2*T-u,p)
                    assert digits(a1,p)+digits(b1,p)>=lo>=r+digits(n,p)
                den=1
                for z in range(n+1,n+r+1):den*=z
                exact_full+=comb(n+r,a1)%den==0
                all_shifts+=1
    return passed,all_shifts,exact_full

if __name__=='__main__':
    for center in [3**6,5**4,3**7,5**5]:
        grids=window_test(center)
        passed,total,valid=shifts_test(center)
        assert grids and total and valid
        print(f'center={center} grid_hits={grids} passing_origins={passed} fixed_prime_shifts={total} fully_divisible_shifts={valid}')
