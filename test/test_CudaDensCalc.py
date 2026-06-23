from src.common import Sq
from src.CudaDensCalc import cCudaDensCalculator

import pytest


class cMockdata:
    def __init__( self, particledata ):
        self.__particledata = particledata


    def GetParticles( self ):
        return self.__particledata


    def SetDensMap( self, densMap ):
        self.__densMap = densMap


    def GetDensMap( self ):
        return self.__densMap


def testCCudaCalculator():
    """tests the cuda calculator"""

    #create mock data
    particledata = { "x": [0], "y": [0], "am": [0.1], "hp": [0.2] }

    data = cMockdata( particledata )

    boundaries = [[-0.5,0.5],[-0.5,0.5],[0.0,0.0]]
    res = 10

    calculator = cCudaDensCalculator( boundaries, res )

    calculator.CalcProjectedDensity( data )

    density2D = data.GetDensMap()

    Mtot = 0

    for Line in density2D:
        for value in Line:
            Mtot += value

    Mtot = Mtot / Sq( res )

    assert particledata["am"][0] == pytest.approx( Mtot, 1e-2 )
