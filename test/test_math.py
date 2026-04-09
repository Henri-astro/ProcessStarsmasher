from src.common import Cube
from src.math import *

import pytest


def test_SolveQuadraticEquation():

    # Testcase 1: 4 = x^2
    sol = SolveQuadraticEquation( -4, 0 )
    assert -2.0 == sol[0]
    assert 2.0 == sol[1]

    # Testcase 2: x = 3, b = 4
    a = -9.0 - 12.0
    sol = SolveQuadraticEquation( a, 4.0 )
    assert -7.0 == sol[0]
    assert 3.0 == sol[1]


def test_SolveCubicEquation():
    #testcase1
    xs = [0.0, 3.0, 4.5]
    bs = [2.0, 5.0, 6.1]

    for x in xs:
        for b in bs:
            a = -Cube( x )-b * x

            assert x == pytest.approx( SolveCubicEquation( a,b ))


def test_SolveQuarticEquation():

    xs = [0.0,1.0]
    bs = [1.0,5.0]

    for x in xs:
        for b in bs:
            a = -Sq( Sq( x ))-b * x

            assert x == pytest.approx( SolveQuarticEquation( a,b ))


def test_BinSearch():

    ordList = [ 0.5, 1.0, 1.2, 1.6, 2.4, 5.3, 6.4, 7.8 ]

    assert 2 == BinSearch( ordList, 1.3 )
    assert 0 == BinSearch( ordList, 0.4 )
    assert 5 == BinSearch( ordList, 5.3 )
    assert 6 == BinSearch( ordList, 6.7 )
    assert 7 == BinSearch( ordList, 8.0 )

    ordList2 = [-200.1092296925105, -100.14117291103, -50.141772843240915, -25.184997615714558, -12.857599764304796, -7.391007731301789, -8.234084570718553, -4.413315769697733, -2.206658085773392, -1.1033290428880982]

    with pytest.raises( ValueError, match = "List is not sorted!" ):
        BinSearch( ordList2, -4.5 )
