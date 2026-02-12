# this file contains the more complicated math functions
import math
import numpy as np
from src.common import Sq, Cube


def SolveQuadraticEquation( a, b ):
    """Solves a quadratic equation of the shape a + bx + x^2 = 0
    a, b: constants
    returns x"""

    sum1 = -0.5 * b
    sum2 = math.sqrt( Sq( 0.5 * b ) - a )

    return [ sum1 - sum2, sum1 + sum2 ]


def SolveCubicEquation( a, b ):
    """Solves a Cubic equation of the shape a + bx + x^3 = 0
    a,b: constants
    returns x"""

    root = math.sqrt( Sq( 0.5 * a ) - Cube( -b/3.0 ) )

    return np.cbrt( 0.5 * -a + root ) + np.cbrt( 0.5 * -a - root )


def SolveQuarticEquation( a, b ):
    """Solves an equation of the form a + bx + x^4 = 0 for x
    a,b: constants in the equation
    returns x"""

    # this solution mainly follows Stillwell's "Mathematics and its history" Chap. 6.7
    # in a first step we add an arbitrary y as follows:
    # (x^2 + y)^2 = -bx - a + 2yx^2 + y^2
    # this equation is quadratic for 0 = b^2 - 8y(y^2-a), therefore we first try to find values of y that fulfill this condition

    pass
