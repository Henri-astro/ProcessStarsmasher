from src.findAccrMass import cAccrMassFinder
from src.data import cData
from src.common import Sq

import pytest
import numpy as np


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

    #test case 1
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

    MassFactor = MoonMass / ( EarthMass + MoonMass )
    CJL1 = 3.0 + pow( 9.0 * MassFactor, 0.666666666666 ) - 3.33333333333 * MassFactor

    assert CJs[0] > CJL1
    assert CJs[1] != CJs[1]
    assert CJs[2] != CJs[2]
    assert CJs[3] < CJL1

    #test case 2
    Mass1 = 10000.0
    Mass2 = 3000.0

    r1 = 4.0
    r2 = 3.0
    r = 5.0

    v = 2.0

    x = 16.0 / 5.0 - 15.0 / 13.0
    y = 4.0 * np.sin( np.arccos( 0.8 ) )

    partData = { "am": [Mass2,1.0], "x": [50.0/13.0, x], "y": [0.0, y], "z": [0.0, 0.0], "vx": [0.0,0.0], "vy": [0.0,2.0], "vz": [0.0,0.0] }

    data = cData( {}, partData )
    data.SetBHPos( 0 )
    data.SetBHCoords( [50.0/13.0,0.0,0.0] )

    CJs = MassFinder.CalcJacobiConstants( data, Mass1, r, Mass2 )

    assert CJs[1] != CJs[1]

    #test case 3
    Mass21 = 10000.0
    Mass22 = 1000.0

    r21 = 5.1
    r22 = 0.15
    r20 = 5

    v2 = 1.0

    #compute the small angle of the triangle
    angle = np.arccos( -( Sq( r22 ) - Sq( r21 ) - Sq( r20 ) ) / (2.0 * r20 * r21))

    x2 = r21 * np.cos( angle ) - 5.0 / 11.0
    y2 = r21 * np.sin( angle )

    CJ = ( Sq( x2 ) + Sq( y2 ) ) / Sq( r20 ) + 2.0 * r20 / ( Mass21 + Mass22 ) * ( Mass21 / r21 + Mass22 / r22 ) - r20 * Sq( v2 ) / ( Mass21 + Mass22 )

    partData2 = { "am": [Mass22,1.0], "x": [50.0 / 11.0, x2], "y": [0.0, y2], "z": [0.0, 0.0], "vx": [0.0,0.0], "vy": [3.0,2.0], "vz": [0.0,0.0] }

    data2 = cData( {}, partData2 )
    data2.SetBHPos( 0 )
    data2.SetBHCoords( [50.0/11.0,0.0,0.0] )

    CJs2 = MassFinder.CalcJacobiConstants( data2, Mass21, r20, Mass22 )

    assert CJ == pytest.approx( CJs2[1] )
