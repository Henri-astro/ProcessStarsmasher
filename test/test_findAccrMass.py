from src.findAccrMass import cAccrMassFinder
from src.data import cData

import pytest


def test_computeHillRadius():

    # use Hill radius of moon as test subject
    MoonMass = 7.342e22
    EarthMass = 5.972e24
    Dist = 384400
    HillR = 61264.03

    MassFinder = cAccrMassFinder()
    Result = MassFinder.computeHillRadius( MoonMass, EarthMass, Dist )

    assert HillR == pytest.approx( Result )


def test_CalcJacobiConstants():

    KgToMsun = 5e-31
    KmToRsun = 1.5e-6
    KmSToUnits = 2.3e-3

    MoonMass = 7.342e22 * KgToMsun
    EarthMass = 5.972e24 * KgToMsun
    Dist = 384400 * KmToRsun
    HillR = 61264.03 * KmToRsun

    partData = { "am": [], "x": [], "y": [], "z": [], "vx": [], "vy": [], "vz": [] }

    partData["am"] = [ 0.1 * MoonMass, 0.1 * MoonMass, MoonMass, 0.1 * MoonMass ]
    partData["x"] = [ Dist - 0.2 * HillR, Dist , Dist, Dist ]
    partData["y"] = [ 0.0, 2.0 * HillR, 0.0, 0.0 ]
    partData["z"] = [ 0.0, 0.0, 0.0, -0.1 * HillR ]

    partData["vx"] = [0.0,0.0,0.0,0.0]
    partData["vy"] = [KmSToUnits,KmSToUnits,KmSToUnits,KmSToUnits]
    partData["vz"] = [0.0,0.0,0.0,3.0]

    data = cData( {}, partData )
    data.SetBHPos( 2 )
    data.SetBHCoords( [Dist,0.0,0.0] )

    MassFinder = cAccrMassFinder()

    CJs = MassFinder.CalcJacobiConstants( data, EarthMass, Dist, MoonMass )

    print( CJs )

    MassFactor = MoonMass / ( EarthMass + MoonMass )
    CJL1 = 3.0 + pow( 9.0 * MassFactor, 0.666666666666 ) - 3.33333333333 * MassFactor

    assert CJs[0] > CJL1
    assert CJs[1] != CJs[1]
    assert CJs[2] != CJs[2]
    assert CJs[3] < CJL1
