# this file contains the more complicated math functions
import math
import numpy as np
from src.common import Sq, Cube


def SolveQuadraticEquation( a, b ):
    """Solves a quadratic equation of the shape a + bx + x^2 = 0
    a, b: constants
    returns x"""

    sum1 = -0.5 * b
    try:
        sum2 = math.sqrt( Sq( 0.5 * b ) - a )
    except:
        sum2 = float( "NaN" )       # I do not deal with complex numbers for this program

    return [ sum1 - sum2, sum1 + sum2 ]


def SolveCubicEquation( a, b ):
    """Solves a Cubic equation of the shape a + bx + x^3 = 0, only returns _one_ of the real solutions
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

    y = SolveCubicEquation( -0.125 * Sq( b ), -a )  #technically any of the three solutions of the cubic equation could be used for the next step, however, for simplicity we aim at using a non-complex one

    #create a list of all solutions
    Sols = SolveQuadraticEquation( y + math.sqrt( Sq( y ) - a ), -math.sqrt( 2.0 * y ) ) + SolveQuadraticEquation( y - math.sqrt( Sq( y ) - a ), math.sqrt( 2.0 * y ) )

    #pick the right solution
    #to pick the solution we know that there should be only one positive, real solution for our application
    for Sol in Sols:
        if Sol >= 0.0:
            return Sol
