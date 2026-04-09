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


def BinSearch( ordList, val ):
    """searches for the closed element in an ordered list to the value val
    orList: the ordered list to be searched
    val: the value to be found
    returns the index of the closest element"""

    if val < ordList[0]:
        return 0

    if val > ordList[-1]:
        return len( ordList ) - 1

    size = int( len( ordList ) / 2 )
    nElem = size

    while size > 1:
        size = int( size / 2 )

        if val < ordList[ nElem ]:
            nElem -= size
        else:
            nElem += size

    dist = abs( val - ordList[nElem] )

    if ( nElem > 0 and ordList[nElem - 1] > ordList[nElem] ) or ( nElem < len( ordList ) - 1 and ordList[nElem + 1] < ordList[nElem] ):
        raise ValueError( "List is not sorted!" )

    if nElem > 0 and dist > abs( val - ordList[nElem - 1] ):
        nElem -= 1
    elif nElem < len( ordList ) - 1 and dist > abs( val - ordList[nElem + 1] ):
        nElem += 1

    return nElem
