from src.findAccrMass import cAccrMassFinder

import pytest


def test_computeHillRadius():

    # use Hill radius of moon as test subject
    GravPot = [[0],[7.342e22],[0]]
    EarthMass = 5.972e24
    Dist = 384400
    HillR = 61264.03

    MassFinder = cAccrMassFinder()
    MassFinder.computeHillRadius( GravPot, EarthMass, Dist )

    assert HillR == pytest.approx( GravPot[3][0] )


def test_FindDistFromPot():

    MassFinder = cAccrMassFinder()

    GravPot = [ [ 0.4, 1.4, 2.5, 4.0, 6.7 ],\
                  [ 10.6, 10.8, 11.0, 11.3, 11.7 ],\
                    [ -6.7, -3.2, -2.1, -1.9, -1.8 ]]

    dist = 1.0
    mass = 10.72
    field = -4.6

    res = MassFinder.FindDistFromPot( GravPot, field )

    assert dist == pytest.approx( res[0] )
    assert mass == pytest.approx( res[1] )

    GravPot2 = [[0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6],\
      [10.005461484625526, 10.014117291103, 10.028354568648183, 10.073999046285824, 10.286079811443837, 11.825612370082863, 26.349070626299373, 28.245220926065493, 28.24522349789942, 28.245223497935317],\
        [-200.1092296925105, -100.14117291103, -50.141772843240915, -25.184997615714558, -12.857599764304796, -7.391007731301789, -8.234084570718553, -4.413315769697733, -2.206658085773392, -1.1033290428880982]]

    field2 = -4.5

    with pytest.raises( RuntimeError, match = "Could not find correct position of potential" ):
        res2 = MassFinder.FindDistFromPot( GravPot2, field2 )
