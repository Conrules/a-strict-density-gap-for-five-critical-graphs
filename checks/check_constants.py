"""Exact numerical checks for A Strict Density Gap for Five-Critical Graphs.

Use Python 3.9 or later. Only the Python standard library is needed.
The inequalities in the paper are proved there. The checks below are optional.
"""
from fractions import Fraction as F

def require(test, label):
    if not test:
        raise ArithmeticError(label)

def show(label, number):
    print(f"{label:<38} {str(number):>22}    {float(number):.12f}")

def check_gap():
    beta = F(1, 2000)
    delta = beta**2
    b = F('0.26')
    require(F(1,4) - delta == (1-F(1,10**6))/4, "stated density")
    require(F(1,4)+2*beta < b, "non-cut side")
    R, P, B = 2*delta, beta/2+4*delta, beta+10*delta
    require(B == 2*delta+2*P, "missing-pair count")

    # The two sides initially have size at least m n. The removed
    # proportion r is at most rmax. The bad-edge bound is increasing
    # and the lower bound for the number of edges is decreasing in r.
    m, t, c = F('0.49'), F('0.05'), F('0.007')
    rmax = c/t
    require(rmax == F('0.14'), "deletion bound")
    require(m-rmax-2*t > 4*t, "frequent colors after restriction")
    require(m-rmax-t > t, "monochromatic neighborhood")
    require(1-t-2*rmax > 0, "monotone upper bound")
    bad = (1-rmax)*(rmax+t)
    cross = (m-rmax)*(1-m)-c
    require(bad == F('0.1634') and cross == F('0.1715') and bad < cross,
            "choice of an edge")
    # For s=c-tr the dimension fraction before the O(1/n) term
    # is A+Bs. Its difference from sqrt(s) is at least A-1/(4B).
    A = m-4*t-2*rmax
    slope = 2/t
    require(A == F('0.01') and slope == 40, "dimension bound")
    rank_margin = A-1/(4*slope)
    require(rank_margin > 0, "rank comparison")
    show("Uniform dimension margin", rank_margin)
    low = c*(1-delta/(F(1,2)-m)**2)-2*delta
    require(low == F('0.006982') and low > F('0.00697'), "triangle lower bound")
    show("Triangle lower bound (liminf)", low)

    paws = 2*R+b*(2*P+B)
    omega = F('0.000263')
    require(paws == F('0.00026217') and paws < omega, "paw upper bound")
    show("Paw upper bound (limsup)", paws)
    # u <= eta*n + u^2/(4*eta*n). The two endpoint contributions
    # are bounded using sum d_x a_x^2 <= n sum a_x^2.
    eta = F('0.01')
    weighted = b+2*eta
    err = R/4 + delta/(8*eta)
    require(weighted == F('0.28') and err == 13*delta, "weighted count")
    c1, c2 = 3*weighted+F(3,4), 3*err+F(9,2)*delta
    require(c1 == F('1.59') and c2 == F('43.5')*delta, "degree contributions")
    num = c1*omega + c2
    den = F(1,16)-beta
    require(num == F('0.000429045'), "upper numerator")
    require(den*F('0.00695') == F('0.0004309'), "upper comparison")
    require(num < den*F('0.00695') and F('0.00695') < F('0.00697') < low,
            "strict separation")
    show("Triangle upper bound (limsup)", num/den)
    show("Separation of the bounds", low-num/den)
    show("Density saving", delta)

def check_cycles():
    # The symbolic proof covers all orders. Enumerate odd cycle
    # lengths for small orders to check the parity term and isolates.
    best = -1
    pairs = []
    for n in range(6, 2002):
        if n % 2 == 0:
            for p in range(3, n//2 + 1, 2):
                q = n-p
                cost = p*q+n
                if cost > best:
                    best = cost
                    pairs = [(p,q)]
                elif cost == best:
                    pairs.append((p,q))
        m = 2*(n//2)
        require(best == m*m//4+m-int(m%4 == 0), f"cycle formula at {n}")
        require(len(pairs)==1 and sum(pairs[0])==m and pairs[0][1]-pairs[0][0]<=2,
                f"cycle uniqueness at {n}")
    print("Odd cycle pairs for orders 6 through 2001 passed.")

if __name__ == "__main__":
    check_gap()
    check_cycles()
    print("All checks passed.")
