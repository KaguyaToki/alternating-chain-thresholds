"""Run with Python 3.9+ and no dependencies. All comparisons use rational arithmetic.
The Gaussian example is from github.com/xiujiang4/alternating-particle-chains.
The two-vs-four comparison concerns BKN Theorem 2.8, DOI 10.1007/s10955-020-02603-2.
"""
from fractions import Fraction as F
from functools import lru_cache


def check(condition):
    if not condition:
        raise ArithmeticError("Certificate failed")


@lru_cache(None)
def gauss(d):
    # d = twice the absolute distance. Bound exp(x) by a series and
    # a geometric majorant, then invert to enclose exp(-x).
    x = F(d*d, 16)
    total = term = F(1)
    n = 220
    for i in range(1, n+1):
        term *= x/i
        total += term
    check(x < n+2)
    tail = term*x/(n+1)/(1-x/(n+2))
    return 1/(total+tail), 1/total


def energy(sites):
    # Positions in half-units; images -5,...,+5. The first omitted
    # distance is >=21, subsequent ones grow by 4. exp(1)>2.
    radius = 16*F(1, 2**110)  # 2 sides * 16/4 pairs * geometric factor 2
    lo, hi = -radius, radius
    for k in range(-5, 6):
        for i, u in enumerate(sites):
            for j, v in enumerate(sites):
                if i == j and k == 0:
                    continue
                a, b = gauss(abs(v-u+8*k))
                if (i-j) % 2 == 0:
                    a, b = -b, -a
                lo += a/4
                hi += b/4
    return lo, hi


def show(name, lo, hi, digits=14):
    # Round the endpoints outwards, never to nearest.
    scale = 10**digits
    def fmt(n):
        a, b = divmod(abs(n), scale)
        return ('-' if n < 0 else '') + str(a) + '.' + str(b).zfill(digits)
    print(name, '[%s, %s]' % (fmt(lo*scale//1), fmt(-((-hi)*scale//1))))


def excess(gaps, k, r):
    n = len(gaps)
    spans = [sum(gaps[(i+j) % n] for j in range(k)) for i in range(n)]
    return sum(d**(-r) for d in spans)/n - F(1,k**r)


def zeta(r, n=100):
    a = sum(F(1,k**r) for k in range(1,n+1))
    return a, a+F(1,(r-1)*n**(r-1))


if __name__ == '__main__':
    u = energy((0,2,4,6))
    v = energy((0,3,4,5))
    show('Gaussian uniform', *u)
    show('Gaussian moved  ', *v)
    show('Gaussian gain   ', u[0]-v[1], u[1]-v[0])
    check(u[0]-v[1] > F(7488,100000))

    # Bound every two-site coefficient ratio, using the proof in the note.
    bound = F(42,156)*(1+F(1,3**8)+F(1,7*3**7))
    check(bound < F(27,100))
    print('Two-site threshold below 0.27: proved by the coefficient bound.')
    gaps = [F(19,20)]*3+[F(23,20)]
    check(sum(gaps) == 4)
    for t in [F(28,100), F(29,100)]:
        d = sum(t*excess(gaps,k,12)+(-1)**k*excess(gaps,k,6) for k in range(1,5))
        err = sum(w*F(20,19)**r/((r-1)*4**(r-1)) for w,r in [(t,12),(1,6)])
        show('Four-site scaled excess at t='+str(t),d-err,d+err,9)
        check(d+err < -F(1,1000))
    a,b = zeta(6)
    c,d = zeta(12)
    show('All-period threshold in t', F(31,64)*a/d, F(31,64)*b/c,10)
    check(zeta(3,2)[1] == F(5,4))
    print('All rational checks passed. The general theorem requires the analytic proof.')
