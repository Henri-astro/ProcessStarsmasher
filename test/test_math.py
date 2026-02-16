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
