# tools.py
#
#   License: Boost Software License - Version 1.0 - August 17th, 2003
#
#            see http://www.boost.org/LICENSE_1_0.txt 
#
#   Copyright (c) 2026 Sergey Strukov. All rights reserved.
#

from sympy import *
from common import *

from sympy.polys.rings import PolyRing, PolyElement

#
# This code is a modified variant of the code from the sympy.
# It solves the equation f1*c1 + f2*c2 + f3*c3 == 1 for the given polynoms (f1,f2,f3).
#

def CalcGroebnerBasis(P, ring, *gens):
    order = ring.order

    monomial_mul = ring.monomial_mul
    monomial_div = ring.monomial_div
    monomial_lcm = ring.monomial_lcm

    basis = P[:]

    def toElement(x):
        p = Poly(x, *gens, domain=ring.domain)
        return ring.from_dict(p.rep.to_dict())

    def initialCoeff(i, L):
        return [ toElement( 1 if j == i else 0 ) for j in range(L) ]

    L = len(P)

    coeff = [ initialCoeff(i,L) for i in range(L) ]

    def calcCoeffI(q, J, i):
        N = len(q)
        ret = toElement(0)
        for j in range(N):
            ret = ret + q[j]*coeff[J[j]][i] 
        return ret

    def calcCoeff(cg, q, J):
        return [ cg[i] - calcCoeffI(q, J, i) for i in range(L) ]

    def testCoeffP(p, cf):
        sum = toElement(0)
        for j in range(L):
            sum = sum + cf[j]*basis[j]
        assert p == sum    

    def testCoeff():
        for i in range(len(P)):
            p = P[i]
            cf = coeff[i]
            testCoeffP(p, cf)

    def select(CP):
        # normal selection strategy
        # select the pair with minimum LCM(LM(p), LM(g))
        return min(CP, key=lambda pair: order(monomial_lcm(P[pair[0]].LM, P[pair[1]].LM))) 

    def normal(g, cg, J):
        q, h = g.div([ P[j] for j in J ])
        ch = calcCoeff(cg, q, J)

        if not h:
            return None, None
        else:
            den = h.LC
            h = h.monic()
            ch = [ ch[i]/den for i in range(L) ]

            if h not in I:
                I[h] = len(P)
                P.append(h)
                coeff.append(ch)

            return h.LM, I[h]

    def spoly(p1, c1, p2, c2):
        LM1 = p1.LM
        LM2 = p2.LM
        LCM12 = monomial_lcm(LM1, LM2)
        m1 = monomial_div(LCM12, LM1)
        m2 = monomial_div(LCM12, LM2)
        s1 = p1.mul_monom(m1)
        s2 = p2.mul_monom(m2)
        s = s1 - s2
        return s, [ c1[i].mul_monom(m1) - c2[i].mul_monom(m2) for i in range(L) ]

    def update(G, B, ih):
        # update G using the set of critical pairs B and h
        h = P[ih]
        mh = h.LM

        # filter new pairs (h, g), g in G
        C = G.copy()
        D = set()

        while C:
            # select a pair (h, g) by popping an element from C
            ig = C.pop()
            g = P[ig]
            mg = g.LM
            LCMhg = monomial_lcm(mh, mg)

            def lcm_divides(ip):
                # LCM(LM(h), LM(p)) divides LCM(LM(h), LM(g))
                m = monomial_lcm(mh, P[ip].LM)
                return monomial_div(LCMhg, m)

            # HT(h) and HT(g) disjoint: mh*mg == LCMhg
            if monomial_mul(mh, mg) == LCMhg or (
                not any(lcm_divides(ipx) for ipx in C) and
                    not any(lcm_divides(pr[1]) for pr in D)):
                D.add((ih, ig))

        E = set()

        while D:
            # select h, g from D (h the same as above)
            ih, ig = D.pop()
            mg = P[ig].LM
            LCMhg = monomial_lcm(mh, mg)

            if not monomial_mul(mh, mg) == LCMhg:
                E.add((ih, ig))

        # filter old pairs
        B_new = set()

        while B:
            # select g1, g2 from B (-> CP)
            ig1, ig2 = B.pop()
            mg1 = P[ig1].LM
            mg2 = P[ig2].LM
            LCM12 = monomial_lcm(mg1, mg2)

            # if HT(h) does not divide lcm(HT(g1), HT(g2))
            if not monomial_div(LCM12, mh) or \
                monomial_lcm(mg1, mh) == LCM12 or \
                    monomial_lcm(mg2, mh) == LCM12:
                B_new.add((ig1, ig2))

        B_new |= E

        # filter polynomials
        G_new = set()

        while G:
            ig = G.pop()
            mg = P[ig].LM

            if not monomial_div(mg, mh):
                G_new.add(ig)

        G_new.add(ih)

        return G_new, B_new
        # end of update ################################

    if not P:
        return []

    # replace P with a reduced list of initial polynomials

    while True:
        P1 = []
        coeff1 = []

        for i in range(len(P)):
            p = P[i]
            q, r = p.div(P[:i])
            cr = calcCoeff(coeff[i], q, range(i))

            if r:
                den = r.LC
                P1.append(r.monic())
                coeff1.append( [ cr[i]/den for i in range(L) ] )

        if P == P1:
            break
        else:
           P = P1 
           coeff = coeff1

    # algorithm GROEBNERNEWS2

    I = {}            # ip = I[p]; p = P[ip]
    F = set()         # set of indices of polynomials
    G = set()         # set of indices of intermediate would-be Groebner basis
    CP = set()        # set of pairs of indices of critical pairs

    for i, p in enumerate(P):
        I[p] = i
        F.add(i)

    while F:
        # select p with minimum monomial according to the monomial ordering
        p = min([P[i] for i in F], key=lambda p: order(p.LM))
        ip = I[p]
        F.remove(ip)
        G, CP = update(G, CP, ip)

    # count the number of critical pairs which reduce to zero

    reductions_to_zero = 0

    while CP:
        ig1, ig2 = select(CP)
        CP.remove((ig1, ig2))

        h, ch = spoly(P[ig1], coeff[ig1], P[ig2], coeff[ig2])
        G1 = sorted(G, key=lambda ig: order(P[ig].LM))
        ht, ih = normal(h, ch, G1)

        if ht:
            G, CP = update(G, CP, ih)
        else:
            reductions_to_zero += 1

    # now G is a Groebner basis; reduce it

    R = set()

    for ig in G:
        ht, ih = normal(P[ig], coeff[ig], G - {ig})
        if ht:
            R.add(ih)

    testCoeff()            

    IGB = [ig for ig in R] 

    # order according to the monomial ordering

    IGB = sorted(IGB, key=lambda i: order(P[i].LM), reverse=True)

    GB = [P[ig] for ig in IGB]

    CGB = [coeff[ig] for ig in IGB]

    return GB, CGB

def GroebnerBasisRing(P, ring, *gens):
    domain, orig = ring.domain, None

    if not domain.is_Field or not domain.has_assoc_Field:
        try:
            orig, ring = ring, ring.clone(domain=domain.get_field())
        except DomainError:
            raise DomainError(f"Cannot compute a Groebner basis over {domain}")
        else:
            P = [ p.set_ring(ring) for p in P ]

    GB, CGB = CalcGroebnerBasis(P, ring, *gens)

    def clearDenom(cf):
        denoms, gup = zip(*(g.clear_denoms() for g in cf))
        den = lcm_list(denoms)
        return [ (gup[i]*(den//denoms[i])).set_ring(orig) for i in range(len(gup)) ]

    if orig is not None:
        GB = [ g.clear_denoms()[1].set_ring(orig) for g in GB ]
        CGB = [ clearDenom(cf) for cf in CGB ]

    return GB, CGB

def GroebnerBasis(F, *gens):
    P, opt = parallel_poly_from_expr(F, *gens)

    ring = PolyRing(opt.gens, opt.domain, opt.order)

    P = [ring.from_dict(p.rep.to_dict()) for p in P if p]

    GB, CGB = GroebnerBasisRing(P, ring, *gens)

    GB = [Poly._from_dict(g, opt) for g in GB]

    CGB = [ [ Poly._from_dict(g, opt) for g in cf ] for cf in CGB ]

    return GB, CGB

def calcOneCoeff(F, *gens):
    GB, CGB = GroebnerBasis(F, gens)
    assert len(GB)==1
    assert GB[0].degree() == 0
    return CGB[0]
