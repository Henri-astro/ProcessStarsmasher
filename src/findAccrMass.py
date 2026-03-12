# this files contains the functions to determine the mass loss after the encounter of a star with a black hole

from src.readdata import cDataReader
from src.calc import cCalculator
from src.math import BinSearch

from pathlib import Path
import numpy as np


class cAccrMassFinder():
    """this class is build to find the accretion mass of the material accreted by the BH"""

    def __init__( self ):
        pass


    def ComputeAccretedMass( self, Folder ):
        """computes the accreted mass from the total data of a collision
        Folder: the folder where all the .sph files are stored"""

        directory = Path( Folder )

        TrappedMass = [[],[]]

        for path in sorted( directory.glob("out*.sph")):
            print( "Processing file: " + str( path ))

            datareader = cDataReader( path )
            data = datareader.GetData()

            calculator = cCalculator()

            calculator.SetBHPos( data )

            calculator.ComputeGravPotBH( data )

            GravPot = data.GetGravArBH()
            GravPotA = -4.5

            try:
                mass = self.FindDistFromPot( GravPot, GravPotA )[1]

                TrappedMass[0].append( data.GetHeader()["t"] )
                TrappedMass[1].append( mass )
            except:
                pass

        return TrappedMass


    def computeHillRadius( self, GravPot, extMass, extDist ):
        """computes the Hill radius at varying distances from the BH
        GravPot: the structure containing the gravitational potential and cummulative mass depending on the distance from the BH
        extMass: the mass of the external point source
        extDist: the distance from the external point source"""

        GravPot.append( [] )

        for CumMass in GravPot[1]:
            GravPot[-1].append( extDist * np.cbrt( CumMass / ( 3.0 * ( CumMass + extMass ) ) ) )


    def FindDistFromPot( self, GravPot, Val ):
        """returns the distance for a certain value of a grav. potential
        GravPot: the gravitational potential [[dist],[CumMass],[GravPot]] it is assumed to be sorted lower values and distances to the left
        Val: the value to be found"""

        self.computeHillRadius( self, GravPot, extMass, extDist )


        try:
            nElem = BinSearch( GravPot[2], Val )
        except ValueError as v:
            raise RuntimeError( "Could not find correct position of potential" ) from v

        if Val < GravPot[2][ nElem ] and nElem != 0:
            factor = ( Val - GravPot[2][ nElem - 1 ])  / (GravPot[2][nElem] - GravPot[2][ nElem - 1 ])
            dist = GravPot[0][nElem-1] + factor * ( GravPot[0][nElem] - GravPot[0][ nElem - 1 ] )
            mass = GravPot[1][nElem-1] + factor * ( GravPot[1][nElem] - GravPot[1][ nElem - 1 ] )
            return [dist, mass]
        elif nElem != len( GravPot[0] ) - 1:
            factor = ( Val - GravPot[2][ nElem ]) / (GravPot[2][nElem + 1] - GravPot[2][ nElem ])
            dist = GravPot[0][ nElem ] + factor * ( GravPot[0][nElem + 1] - GravPot[0][ nElem ] )
            mass = GravPot[1][ nElem ] + factor * ( GravPot[1][nElem + 1] - GravPot[1][ nElem ] )
            return [dist, mass]

        return [GravPot[0][ nElem ], GravPot[1][ nElem ]]
