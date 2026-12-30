"""Exact algebraic checks for the scaling results. Standard library only."""
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise RuntimeError("This verification needs assertions enabled.")


class Poly:
    """Sparse polynomial over the rationals, with named commuting symbols."""

    def __init__(self, value=0):
        if isinstance(value, Poly):
            self.data = value.data
        elif isinstance(value, dict):
            self.data = {m: F(c) for m, c in value.items() if c}
        elif isinstance(value, str):
            self.data = {(value,): F(1)}
        else:
            self.data = {(): F(value)} if value else {}

    def __add__(self, other):
        out = dict(self.data)
        for m, c in Poly(other).data.items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __mul__(self, other):
        out = {}
        for a, u in self.data.items():
            for b, v in Poly(other).data.items():
                m = tuple(sorted(a + b))
                out[m] = out.get(m, 0) + u*v
        return Poly(out)

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __truediv__(self, other):
        return self * (F(1)/other)

    def __pow__(self, exponent):
        assert isinstance(exponent, int) and exponent >= 0
        value = Poly(1)
        for _ in range(exponent):
            value = value*self
        return value


def same(left, right):
    residue = (Poly(left) - right).data
    assert not residue, residue


def positive_coeffs(a):
    a = Poly(a).data
    assert a and all(c > 0 for c in a.values()), a


def symbols(names):
    return tuple(Poly(v) for v in names.split())


half, third = F(1, 2), F(1, 3)
# Kernel identities, critical loss, and scaling clocks.
X, Y, U, V, Z, W, p, theta = symbols("X Y U V Z W p theta")
# X,Y represent the two H values, U,V the weights x^d,y^d and Z=(x+y)^d.
Hsum = X + Y - X*Y
same(1-Hsum, (1-X)*(1-Y))
same(Z*Hsum - U*X - V*Y + (U+V-Z)*X*Y,
     (Z-U)*X*(1-Y) + (Z-V)*Y*(1-X))
# y^p >= x^p > R^p, clear x^p in the critical excess estimate.
same(U*(V-W) - V*(U-W), W*(V-U))
# K/(1+z) <= kappa+1 for kappa>=0, z>=1, after multiplying by z.
z, kappa = symbols("z kappa")
same((1+kappa)*(1+z)*z - (2*kappa*z+z**2+1),
     (z-1)*(1+kappa*z))
positive_coeffs(X*(1+Y*(1+X)))          # z=1+X, kappa=Y
positive_coeffs(X*(1+(1+Y)*(1+X)))      # original range kappa=1+Y
# x<=y, x^a>=y^a and x^b>=y^b in the two-negative case.
same(U*V+Z*W-U*W-Z*V, (U-Z)*(V-W))
# Dilation exponent for a homogeneous loss after differentiating s^r F.
r, i, lam, c, d = symbols("r i lam c d")
same((r-i)+(r-lam) + lam + i - 2*r, 0)
same((1-lam)-c-(1-d), d-c-lam)
# Section 2. Represent each Holder factor by the exponents of size and
# time, with denominators 1+c for size and c(1+c) for time cleared.
size_high, size_low = -1-c, 0
time_high, time_low = -1, c  # c times exponents of N(t) and t
same(c*size_high+size_low, -c*(1+c))
same(c*time_high+time_low, 0)
# More generally use a doubling threshold 2^(u/c), 0<u<1.
u = symbols("u")[0]
same((u-1)+(1-u), 0)
assert half-1 == -half < 0
# In a dyadic system, incoming and outgoing mass cancel except the last.
r0, r1, r2, m0, m1, m2 = symbols("r0 r1 r2 m0 m1 m2")
out = [r0*m0**2, r1*m1**2, r2*m2**2]
same(-out[0]+(out[0]-out[1])+(out[1]-out[2]), -out[-1])
print("PASS  collision identities, critical excess and dyadic mass balance")

# Logarithmic comparison. All denominator factors are positive on the
# indicated domains. n = 2+t, m in [m0,1], m0 >= v > 0.
t, v, m, lo = symbols("t v m lo")
n = 2+t
positive_coeffs(n-2*(1-X))             # n-2m, X=1-m
same(m*(n-lo) - lo*(n-m), n*(m-lo))  # upper ratio comparison
same((n-v)-(n-lo), lo-v)
# d_n/d_(n-1)=(n-v)/n gives the telescoping comparison in (5).
same(n-(n-v), v)
same(lo*(n-v)-lo*(n-lo), lo*(lo-v))
# The square completion for the average of the two primitives.
same((X+Y)**2 + (X-Y)**2, 2*(X**2+Y**2))
same((m*X-Y)**2, m**2*X**2 + Y**2-2*m*X*Y)
# The rates for sums, mixed powers, and Brownian powers, respectively.
same((2-v+v)/2, 1)
same(1*(1-v)-v, 2*(half-v))
lo_mix = (F(2,3)+v)/2
same(lo_mix*(1-v)-v, (third-v)*(2+v)/2)
same(1-(F(5,3)+v)/2, (third-v)/2)
same(half*(1-p)-p, 3*(third-p)/2)
# Slope order: write epsilon_j=Y+X, epsilon_d=Y, 1-epsilon_j=Z.
# The two nonnegative margins certify 0 <= epsilon_j-gamma*epsilon_d <= 1.
g0 = symbols("g0")[0]
positive_coeffs(X+g0*Y)  # g0=1-gamma
positive_coeffs(Z+g0*Y)  # g0=gamma
same((2-p+p-(X-Y))/2,1-(X-Y)/2)
# The slope order is by opposite monotonicity of tilt and test.
same((X-Y)*(U-V), X*U+Y*V-X*V-Y*U)

# Two lower bounds for the retained series.  Its tail is bounded by
# (m/v) d_N times the extreme values of (n-v)/(n-m) for n>N.
def series_bounds(power, rate, last):
    assert 0 < power <= rate <= 1 and last >= 2
    coeff = 1-power
    total = F(0)
    for index in range(2, last+1):
        prior = coeff
        coeff *= 1-power/index
        assert prior-coeff == power*coeff/(index-power)
        total += rate*coeff/(index-rate)
    remainder = rate*coeff/power
    return total+remainder, total+remainder*(last+1-power)/(last+1-rate)


assert series_bounds(F(27,50), F(1), 8)[0] > F(1006,1000)
assert series_bounds(F(17,50), half, 8)[0] > F(10005,10000)
assert (half/F(2,5))*(1-F(2,5))*F(16,15) == F(4,5)
# Uniform bounds for m0=(1-r+v)/2 in the mixture comparison.
assert (F(3,5)+F(3,10))*(1-F(3,10)) > 2*F(3,10)
same((F(3,5)+v)*(1-v)-2*v, F(3,5)-F(8,5)*v-v**2)
assert -F(10,7)-F(10,17)+F(10,9)+third < 0

# Proposition 11.1. A convex lower bound and its supporting line.
def check_power_weight():
    power = F(613, 1000)
    rate = (1+power)/2
    z = F(289, 1000)
    coeff = F(1)
    # Each triple is the term c/(a+b*z).
    terms = []
    for index in range(1, 9):
        coeff *= 1-power/index
        ratio = (index-rate)/rate
        terms.append((coeff, ratio, 1/ratio-ratio))
    terms.append((rate*coeff/power, F(1), (rate/(9-rate))**2-1))
    assert all(c > 0 and min(a, a+b) > 0 for c, a, b in terms)
    for endpoint in (0, 1):
        tangent = sum(c*(a+2*b*z-b*endpoint)/(a+b*z)**2
                      for c, a, b in terms)
        assert tangent > 1+F(1, 5000)

    # A fixed z rules out every admissible m at the upper bound.
    power = F(614, 1000)
    rate = (1+power)/2
    z = F(288, 1000)
    coeff = F(1)
    value = F(0)
    for index in range(1, 25):
        coeff *= 1-power/index
        ratio = index/rate-1
        value += coeff*ratio/((1-z)*ratio**2+z)
    value += rate*coeff*(25-power)/(power*(1-z)*(25-rate))
    assert value < F(9998, 10000)
    width = (1-rate)/8
    for cell in range(8):
        left = rate+cell*width
        right = left+width
        coeff = F(1)
        derivative = F(0)
        for index in range(1, 9):
            coeff *= 1-power/index
            high = (1-z)*(index/left-1)**2
            low = (1-z)*(index/right-1)**2
            if index == 1:
                assert high < z
                denominator = right**2*(high+z)**2
            else:
                assert low > z
                denominator = left**2*(low+z)**2
            derivative += index*coeff*(high-z)/denominator
        derivative += F(9, 8)**2*coeff/(power*(1-z))
        assert derivative < -F(9, 100)


check_power_weight()

print("PASS  variable rates, primitive squares and series for all n >= 2")

# Polarization and energy identities. Use independent symbols for the two
# profiles. No measure or frequency sampling enters the comparison.
f1, f2, a1, a2, b1, b2, l1, l2 = symbols("f1 f2 a1 a2 b1 b2 l1 l2")
P, A, B, L = (f1+f2)/2, (a1+a2)/2, (b1+b2)/2, (l1+l2)/2
h, ha, hb, hl = f1-f2, a1-a2, b1-b2, l1-l2
eta, k, gamma = symbols("eta k gamma")
same(f1*l1-f2*l2, L*h+P*hl)
same(a1*b1-a2*b2, A*hb+B*ha)
same(f1**2-f2**2, 2*P*h)
positive_coeffs(2*P*L-(f1*l1+f2*l2)/2)
positive_coeffs(2*L*A-(l1*a1+l2*a2)/2)
positive_coeffs(2*P*A-(f1*a1+f2*a2)/2)
dh = (1-L)*h-P*hl
same(2*h*dh-k*h**2-(1-2*L)*h**2, (1-k)*h**2-2*P*h*hl)
cross = P*hl + eta*(A*hb+B*ha)
dh_mix = (1-L)*h-cross
same(2*h*dh_mix - (k+gamma*(1-d-2*(1+eta)*L))*h**2,
     (2-k-gamma*(1-d))*h**2-2*(1-gamma*(1+eta))*L*h**2-2*h*cross)
# gamma=(3+eta)/(4*(1+eta)), clear its denominator.
num, den = 3+eta, 4*(1+eta)
same(num-half*den, 1-eta)
same(den-(1+eta)*num, (1+eta)*(1-eta))
same((F(5,3)-2)*den+num*(1-d),
     F(2,3)*(1-eta)+num*(third-d))
dh_tail = theta*((1-2*kappa*P)*h-A*hb-B*ha)
k_tail = 2-p
DA_over_A_lower = theta-p-2*theta*(kappa+1)*P
same(2*h*dh_tail - (k_tail+DA_over_A_lower)*h**2,
     -(2-2*p-theta)*h**2-2*theta*(kappa-1)*P*h**2
     -2*theta*h*(A*hb+B*ha))
same(2-2*p-theta, third+2*(third-p)+(1-theta))

# Damping with the exact cost of each kernel, including the case
# where only the strictly positive part remains.
cost = symbols("cost")[0]
same(2*L*A-(l1*a1+l2*a2)/2, (l1*a2+l2*a1)/2)
same(2-(2-r)-gamma*(1-d), -(gamma*(1-d)-r))
same(2*theta*(1-2*kappa*P)-(2-p)
     -gamma*(theta-p-2*theta*cost*P),
     -(2-p-2*theta+gamma*(theta-p))-2*theta*(2*kappa-gamma*cost)*P)
same(2*kappa*(1-p)-p*(1+kappa), (2-3*p)*kappa-p)
same((1-p)*(2-p-2*theta)+p*(theta-p), (1-theta)*(2-3*p))
same(2-p-2*theta+theta-p, 1-2*p+(1-theta))

print("PASS  polarization, all three energy derivatives and strict margins")

# Exact vertex certificates for the piecewise-affine power bounds.
x, y = symbols("x y")


def affine(poly):
    coeff = Poly(poly).data
    assert set(coeff) <= {(), ("x",), ("y",)}
    return tuple(coeff.get(name, F(0)) for name in (("x",), ("y",), ()))


def evaluate(poly, point):
    a0, b0, c0 = affine(poly)
    return a0*point[0]+b0*point[1]+c0


def polygon(conditions):
    """Vertices of a bounded intersection of closed affine half planes."""
    vertices = set()
    for (a0,b0,c0), (d0,e0,f0) in combinations(map(affine, conditions), 2):
        det = a0*e0-b0*d0
        if not det:
            continue
        point = ((b0*f0-c0*e0)/det, (c0*d0-a0*f0)/det)
        if all(evaluate(g, point) >= 0 for g in conditions):
            vertices.add(point)
    assert len(vertices) >= 3, vertices
    return vertices


def bound(vertices, poly, floor=0):
    lower = min(evaluate(poly, pt) for pt in vertices)
    assert lower >= floor, (lower, floor, Poly(poly).data)
    return lower


# With x=|lambda| and y an auxiliary interval parameter, check the sum
# kernel down to zero via the open margin min(x,1-x).
box = polygon([x, half-x, y, 1-y])
for degree, c0, d0, l0 in ((x, 0, x, x), (-x, x, 0, 0)):
    same(d0-c0, degree)
    same(1-degree-c0, 1-d0)
    bound(box, 1-d0, half)
    bound(box, 1-l0-c0, half)
    bound(box, 1-2*d0)
    k0 = 2-x
    bound(box, k0-1, half)
    # choose epsilon=x/4 for the signed input in (5)
    same(2*(1-x/4)+x-k0, 3*x/2)
    bound(box, k0-x-2*x/4, F(3,4))
    bound(box, 2*(2-d0)-k0-1, half)
    bound(box, k0-l0-x/4, F(7,8))
# With x=a, y=b, split into the four sign patterns. All conditions in
# each polygon are closed. The extra inequalities never use lambda != 0.
base = [x+third, y-x, third-y, x+y+third, third-x-y]
count = 0
for extra, c0, d0, l0 in [
    ([x], 0, x+y, x+y),
    ([-y], -x-y, 0, 0),
    ([-x,y,x+y], -x, y, x+y),
    ([-x,y,-x-y], -x, y, 0),
]:
    corners = polygon(base+extra)
    count += 1
    for e0 in (c0,d0,l0):
        bound(corners,e0)
        bound(corners,third-e0)
    same(d0-c0, x+y)
    same(1-x-y-c0, 1-d0)
    bound(corners,1-c0-l0,F(2,3))
    bound(corners,1-2*d0,third)
    bound(corners,1-d0,F(2,3))  # finite-mass averaged flux decay
    for index in (0,x+y,x,y):
        bound(corners,index+c0)
        bound(corners,d0-index)
        bound(corners,third-(l0-index))
        bound(corners,1+index-l0,F(2,3))
    bound(corners,2*(2-d0)-F(5,3)-1,F(2,3))
assert count == 4
eps = F(1,24)
assert third-F(5,3)+third+2*third+3*eps < 0
assert 3-F(5,3)-1 > 0
assert third+eps < 1-third

# For d=v>1/2 the shell exponent differs from the one in the box.
same((2-2*v)+(v-1), 1-v)
same(2*(2-v)-(2-v)-1, 1-v)
same(-(2-v)+v, -2*(1-v))
same(v-(2-v)+2*(2-2*v), 2*(1-v))
# Larger mixtures have r<2/5. The high-frequency margins are open.
same(r-(2-r)+r+2*r, 5*(r-F(2,5)))
assert 3*F(2,5)-2 < 0

print("PASS  finite-mass endpoint exponents on both sums and four mixed regions")

# Fat-tail bootstrap. Here x=p, y=theta. Split on theta=1-p and theta=2p.
# Strict conditions are certified by exhibiting a positive multiple of p
# or one of the stated open margins as a lower bound.
count = 0
for first, small in ((True,True),(True,False),(False,True),(False,False)):
    conditions = [x, third-x, y-x, 1-y]
    conditions += [1-x-y if first else x+y-1, 2*x-y if small else y-2*x]
    if not first and small:
        # theta >= 1-p and theta <= 2p force p=1/3 and theta=2/3.
        same((x+y-1)+(2*x-y)+3*(third-x), 0)
        corners = {(third,2*third)}
        assert all(evaluate(g,next(iter(corners))) >= 0 for g in conditions)
    else:
        corners = polygon(conditions)
    count += 1
    l0 = y if first else 1-x
    bound(corners,l0-x)
    bound(corners,y-l0)
    bound(corners,1-x-l0)
    bound(corners,1+x+l0-y-(1-x))
    # The new powers after dividing the difference numerator by q^theta.
    same((y-x)+(y+r+x)-y, y+r)
    same((y-x)+1-y, 1-x)
    same((x+l0)+(y+r-x)-y, l0+r)
    same((x+l0)+1-y, 1+x+l0-y)
    # Endpoint powers with epsilon removed.
    h0 = y+1-x
    hp = y+1-2*x if small else 1
    k0 = 2-x
    e_energy = 2*h0-k0-(y-x)
    e_minus = 2*h0+x-k0
    e_plus = 2*hp+x-k0+(x+l0)-(y-x)
    same(e_energy,y)
    same(e_minus,2*y)
    same(e_plus, y+l0 if small else 4*x+l0-y)
    for exponent in (e_energy,e_minus,e_plus):
        bound(corners,exponent-x)
    for exponent in (-k0,2*x-2,3*x-2):
        bound(corners,-exponent,1)
    bound(corners,2-2*x-y,third)
    # Positive exponents for small-size cutoffs and the density flux tail.
    bound(corners,1-x,F(2,3))
    bound(corners,1-y)
    bound(corners,y-x)
    # Explicit admissible losses: (theta-p)/2 for the dyadic upper
    # number tail, and p/8 per lost endpoint power in Section 8.
    same(y-(y-x)/2-x, (y-x)/2)
    for exponent in (e_energy,e_minus,e_plus):
        bound(corners,exponent-3*x/8-x/2)
assert count == 4
# Forward interpolation and the two equal orders, after clearing j.
j, s = symbols("j s")
same((j-1)*(j+s)+j*(theta-j), j*(theta-1)+(j-1)*s)
same(j*(theta+s)-(j+s), j*(theta-1)+(j-1)*s)
# Flux exponents in (30)-(31) and the critical and supercritical bounds.
same((1-p)+(p-theta),1-theta)
same(1-theta-2,-1-theta)
same(p-1+1,p)      # small sizes in the critical integral
same((2-p)*theta-theta,theta*(1-p))
same((theta-p)+(p+r)-theta,r)

# At theta=1 use A>=c*q, B=O(q) and h=O(q^(2-p)).
same(2*(2-p)-(2-p)-1, 1-p)
same(2*(2-p)+p-(2-p), 2)
same(2+p-(2-p), 2*p)
# The enlarged parameter range has four full-dimensional cells.
for first, small in ((True,True),(True,False),(False,True),(False,False)):
    cells = [x, F(2,5)-x, y-x, 1-y,
             1-x-y if first else x+y-1, 2*x-y if small else y-2*x]
    corners = polygon(cells)
    ell = y if first else 1-x
    hp = y+1-2*x if small else 1
    bound(corners,ell-x)
    bound(corners,1+x+ell-y-(1-x))
    bound(corners,4*x-2+ell-y+2*hp-x)
    bound(corners,2-3*x,F(4,5))

print("PASS  tail bootstrap, interpolation, contraction and both frequency endpoints")

# Section 10. Clear the time denominators in the two profile identities.
# D denotes z F'(z) and v denotes u b'(u)/b(u).  The limiting equation
# yields v D=F-L after multiplication by u^2.
same(v*theta*(X-Y)-(X-Y),(v*theta-1)*(X-Y))
same(2-(1-p),1+p)                       # exponent in beta_T
same((1+p)-1,p)                         # dt = T du
# Choose epsilon=(1/theta-1)/2.  theta*alpha remains positive.
same(p*(1-(1-theta)/2-theta), p*(1-theta)/2)
positive_coeffs(X*Y/2)                   # X=p, Y=1-theta
same((p*(i-1))-1, p*i-1-p)             # remaining time integrand

# With u and z=b_0(u)^p, multiply the number balance by u^2*z.
mass, defect, u0, z0, pos, neg = symbols("mass defect u0 z0 pos neg")
same(kappa*mass**2*z0+(z0*pos+defect*u0)*neg,
     z0*(kappa*mass**2+pos*neg)+defect*neg*u0)
# Truncating the excess at sqrt(R) and bounding beta on a first-hit
# interval give the two tail powers and cancel all powers of B(T),T.
same(half*(1-p)-(1-p), -(1-p)/2)
same((1+p)-1-p, 0)
same(-p+p, 0)
assert 1-F(2,5) > 0

print("PASS  converse scale equation and integrability at the initial time")
print("All exact finite certificates passed.")
