# common.py
#
#   License: Boost Software License - Version 1.0 - August 17th, 2003
#
#            see http://www.boost.org/LICENSE_1_0.txt 
#
#   Copyright (c) 2026 Sergey Strukov. All rights reserved.
#

from sympy import *

x = Symbol('x')
y = Symbol('y')

def Vect(arg1, arg2, arg3):
    return ImmutableMatrix([arg1, arg2, arg3])

ort1 = Vect(1, 0, 0)
ort2 = Vect(0, 1, 0)
ort3 = Vect(0, 0, 1)

def Block(arg1, arg2, arg3):
    return arg1.row_join(arg2).row_join(arg3)

def detBlock(arg1, arg2, arg3):
    return simplify( Block(arg1, arg2, arg3).det() )

def GCD(arg1, arg2, arg3):    
    return gcd_list([arg1, arg2, arg3])   

def det3(arg1, arg2):    
    d1 = detBlock(arg1, arg2, ort1)
    d2 = detBlock(arg1, arg2, ort2)
    d3 = detBlock(arg1, arg2, ort3)
    return d1, d2, d3

def denom3(arg1, arg2):    
    d1, d2, d3 = det3(arg1, arg2)
    return GCD(d1, d2, d3)

def deg(X, arg):
    ret = cancel( X(arg)/arg )
    assert ret.is_polynomial()
    return ret

def linProd(arg1, arg2):
    return simplify( arg1[0]*arg2[0] + arg1[1]*arg2[1] + arg1[2]*arg2[2] )   

def isPolynomial(arg):    
    for elem in arg:
        if not elem.is_polynomial():
            return False
    return True




