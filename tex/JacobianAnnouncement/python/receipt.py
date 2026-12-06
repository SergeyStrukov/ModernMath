# receipt.py
#
#   License: Boost Software License - Version 1.0 - August 17th, 2003
#
#            see http://www.boost.org/LICENSE_1_0.txt 
#
#   Copyright (c) 2026 Sergey Strukov. All rights reserved.
#

from sympy import *
from common import *
from tools import *
from Jacobian import *

def calcCof(f):
    cf = calcOneCoeff(f, x, y)
    cof = Vect(cf[0].as_expr(), cf[1].as_expr(), cf[2].as_expr())
    mul = linProd(f, cof)
    ret = simplify( cof/mul )
    assert isPolynomial(ret)
    return ret 

def receipt(n):

    # step 1

    pC = 1 + x**(n-2)*y
    pD = x 

    # step 2

    f1 = pC**n
    f2 = pC**(n-1)*pD
    f3 = pD**n

    f = Vect(f1, f2, f3)

    # step 3

    a = x**(n-1)
    b = 1 - (n-3)*x**(n-2)*y
    c = pC**(n-2)

    # step 4

    cof = calcCof(f)

    fy = diff(f,y)

    h = simplify( (linProd(cof,fy)*f - fy)/(a*c) )

    # step 5

    Gamma = det3(f,h)

    v = calcCof(Gamma)

    # step 6

    J = n*(n-1)

    gamma = -J*pC**(n-1)*pD

    beta = (pC**(n-2)-1)/pD**(n-2) + J*pC**(n-2)*pD*(pC*v[1]-pD*v[0])

    g = simplify( beta*h+gamma*v )

    # final

    def calc_cf():    
        cf, rem = pdiv(g[2], f[2])
        return cf

    cf = calc_cf()    

    g = simplify( g - cf*f )

    return f, g

def check(n):
    f, g = receipt(n)
    if n <= 4:
        print(latex(f))
        print(latex(g))
    checkJacobian(f, g)

for n in range(3,10):
    check(n)








