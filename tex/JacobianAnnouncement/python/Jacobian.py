# Jacobian.py
#
#   License: Boost Software License - Version 1.0 - August 17th, 2003
#
#            see http://www.boost.org/LICENSE_1_0.txt 
#
#   Copyright (c) 2026 Sergey Strukov. All rights reserved.
#

from sympy import *
from common import *

def mixJac(u, v, f):
    return detBlock(diff(u, x), diff(v, y), f)

def checkJacobian(f, g):    

    assert mixJac(f, f, f) == 0
    assert simplify( mixJac(f, g, f) + mixJac(g, f, f) ) == 0
    J = mixJac(g, g, f)
    print(f"J = {J}")
    assert J.is_constant() and J != 0 


