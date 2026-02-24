from src.common import Cube
from src.readdata import cDataReader
from src.calc import cCalculator
import pytest


def Setup():
    DataReader = cDataReader( "test/resources/6MsunZAMS.sph" )
    return DataReader.GetData()


def test_MakeDensityMeshXY():
    data = Setup()

    bounds = data.GetBoundaries()

    numSlices = 15
    EdgeSize = ( data.GetBoundaries()[0][1] - data.GetBoundaries()[0][0] ) / float( numSlices )
    CellSize = Cube( EdgeSize )

    calculator = cCalculator()

    totMass = 0

    for nZSlice in range( numSlices ):
        zCoord = data.GetBoundaries()[0][0] + ( nZSlice + 0.5 ) * EdgeSize
        calculator.MakeDensityMeshXY( data, [numSlices, numSlices], zCoord )

        densMap = data.GetDensMap()

        for nX in range( numSlices ):
            for nY in range( numSlices ):
                print( densMap[nX][nY] )
                totMass += densMap[nX][nY] * CellSize

    assert 6.0 == pytest.approx( totMass, 1e-2 )


def test_GetFieldValue():
    data = Setup()

    calculator = cCalculator()

    TestCoords = [[1.0,2.0,1.0], [-1.0,3.0,0.0], [0.0,0.0,0.0]]

    for Coords in TestCoords:
        assert 1e-6 > abs( calculator.GetFieldValue( data, Coords, "vx" ) )
        assert 1e-6 > abs( calculator.GetFieldValue( data, Coords, "vy" ) )
        assert 1e-6 > abs( calculator.GetFieldValue( data, Coords, "vz" ) )


def test_GetTemperature():
    data = Setup()

    calculator = cCalculator()

    assert 26170741.24839331 == calculator.GetTemperature( data, [0.0,0.0,0.0] )
    assert 16637.923 == pytest.approx( calculator.GetTemperature( data, [2.81,0.0,0.0] ))
