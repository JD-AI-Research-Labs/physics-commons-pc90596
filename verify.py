"""Exact Hermite algebra and finite-time profile checks, standard library only."""
from fractions import Fraction as R
from itertools import product
from math import factorial


# Vectors in the unnormalized Hermite basis. The zero tail is implicit.
def add(*args):
    n = max(map(len, args))
    return tuple(sum((p[i] for p in args if i < len(p)), R(0))
                 for i in range(n))


def scale(a, p):
    return tuple(a*x for x in p)


def same(p, q):
    assert not any(add(p, scale(-1, q))), (p, q)


def create(p):
    return (R(0),)+p


def derivative(p):
    return tuple(n*p[n] for n in range(1, len(p)))


def velocity(p):
    return add(create(p), derivative(p))


def reflect(p):
    return tuple((-1)**n*x for n, x in enumerate(p))


def dot(p, q):
    return sum(factorial(n)*x*y for n, (x, y) in enumerate(zip(p, q)))


def fields(eps, F, j):
    """Test (3),(5),(6) with arbitrary high modes, retaining the defect Gr."""
    H2 = (0, 0, 1)
    rho, drho = R(4, 3), R(-3, 5)
    m, dm = j/rho, -j*drho/rho**2
    r = (rho, eps*j)+tuple(j*eps**2*R((-1)**n, factorial(n))
                             for n in range(2, 10))
    dr = (drho, 0)+tuple(j*eps**2*R(n, factorial(n)) for n in range(2, 10))

    def generator(p, dp):
        return add(scale(-1, create(derivative(p))),
                   scale(-eps, velocity(dp)), scale(eps*F, create(p)))

    def direction(p, m1):
        return add(scale(1/(2*j), add(p, scale(-1, reflect(p)))),
                   scale(eps**2*m1, H2))

    g, dg = direction(r, m), direction(dr, dm)
    assert g[0] == 0 and g[1] == eps
    P = add(scale(-1/(eps*j), derivative(reflect(r))),
            (2*eps**2*dm, 2*eps*m, eps**2*(dm-F*m)))
    Q = scale(1/eps, g[1:])
    same(scale(eps, create(Q)), g)
    Gr = generator(r, dr)
    # G Pi + Pi G = -2N Pi. For stationary r the Gr term drops out.
    same(scale(eps, create(P)),
         add(scale(-1, generator(g, dg)),
             scale(1/(2*j), add(Gr, reflect(Gr)))))


def expansions(m, F, dm):
    """Second-order coefficients of Gaussian averages with denominator r/rho."""
    def quadratic(t0, t1, t2):
        vt0 = velocity(t0)
        first = 2*dot(t0, t1)-m*dot(vt0, t0)
        assert first == 0
        return (2*dot(t0, t2)+dot(t1, t1)-2*m*dot(vt0, t1)
                +m*m*dot(vt0, vt0)-m*F*(dot(vt0, vt0)-dot(t0, t0))/2)

    # Hermite orthogonality leaves the nonconstant remainders arbitrary,
    # subject to the constraints just after (9).
    assert quadratic((0, 1), (0, 0, m), (2, 0, 3, 4)) == m*m-m*F
    assert quadratic((1,), (0, m), (0, -3, 2)) == 0
    assert quadratic((1,), (0, 2*m-F), (2*dm, 1, -3)) == (m-F)**2+4*dm


def profile():
    """Formal exact time integrals. E=exp(-S) and S treated as symbols.
    Evaluating the polynomial identities on a grid also checks the endpoints.
    """
    for S, E in product(map(R, [0, 1, 2]), map(R, [0, 1, 2])):
        # For l=exp(-s), r=exp(s-S), use int(l)=int(r)=1-E,
        # int(l^2)=int(r^2)=(1-E^2)/2, int(l*r)=S*E.
        b0 = 1-E
        norm_b = 4*S-8*b0+(1-E*E)+2*S*E
        norm_db = (1-E*E)-2*S*E
        K = 2*S-2*b0
        assert b0*b0+(norm_b+norm_db)/2 == K


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    count = 0
    for eps, F, j in product((R(1, 10), R(2, 3)),
                             map(R, range(-3, 4)), (R(-1, 2), R(1), R(3))):
        fields(eps, F, j)
        count += 1
    print("Hermite direction identities through input degree 9:", count)
    count = 0
    for m, F, dm in product(map(R, range(-3, 4)), repeat=3):
        expansions(m, F, dm)
        count += 1
    print("Gaussian cost expansions for three quadratic forms:", count, "triples")
    profile()
    print("Free time-profile identity passed on an exact polynomial grid.")


if __name__ == "__main__":
    main()
