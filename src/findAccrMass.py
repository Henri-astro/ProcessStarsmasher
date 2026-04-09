# this files contains the functions to determine the mass loss after the encounter of a star with a black hole

from src.readdata import cDataReader
from src.calc import cCalculator
from src.math import BinSearch
from src.common import Sq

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


    def computeHillRadius( self, BHMass, extMass, extDist ):
        """computes the Hill radius at varying distances from the BH
        BHMass: the mass of the BH
        extMass: the mass of the external point source (galactic centre)
        extDist: the distance from the external point source"""

        return extDist * np.cbrt( BHMass / ( 3.0 * ( BHMass + extMass ) ) )


    def CalcJacobiConstants( self, data, GalCentrMass, GalCentrDist, BoundPartMass ):
        """computes the Jacobi constant for all particles
        data: the particle data
        GalCentrMass: the mass of the galactic centre to be used
        GalCentrDist: the distance to the galactic centre
        BoundPartMass: the mass of particles bound to the BH + the BH mass"""

        HillRad = self.computeHillRadius( BoundPartMass, GalCentrMass, GalCentrDist )

        particleData = data.GetParticles()

        BH_pos = data.GetBHPos()
        BH_Coords = data.GetBHCoords()

        totMass = BoundPartMass + GalCentrMass
        InvTotMass = 1.0 / totMass

        # compute the between the BH + known bound particles and the COM between it and the galactic centre
        # since we are using a co-rotating coordinate system, we assume that the BH is on the positive x-axis and 0 is the COM of BH and galactic Centre
        BP_Xrotframe = GalCentrDist * GalCentrMass * InvTotMass
        # GC_Xrotframe = -GalCentrDist * BoundPartMass * InvTotMass

        CJ = []

        for nPart in range( len( particleData["x"] )):
            if nPart == BH_pos:
                CJ.append( float("NaN") )
                continue

            distPartBH = np.sqrt( Sq( particleData["x"][nPart] - particleData["x"][BH_pos] ) + Sq( particleData["y"][nPart] - particleData["y"][BH_pos] ) + Sq( particleData["z"][nPart] - particleData["z"][BH_pos] ) )

            if distPartBH > HillRad:
                CJ.append( float("NaN") )
                continue

            distPartGC = np.sqrt( Sq( particleData["x"][nPart] - particleData["x"][BH_pos] + GalCentrDist ) + Sq( particleData["y"][nPart] - particleData["y"][BH_pos] ) + Sq( particleData["z"][nPart] - particleData["z"][BH_pos] ) )
            SqVrotsys = Sq( particleData["vx"][nPart] - particleData["vx"][BH_pos] ) + Sq( particleData["vy"][nPart] - particleData["vy"][BH_pos] ) + Sq( particleData["vz"][nPart] - particleData["vz"][BH_pos] )

            CJ.append( ( Sq( particleData["x"][nPart] - BH_Coords[0] + BP_Xrotframe ) + Sq( particleData["y"][nPart] - BH_Coords[1] ) ) / Sq( GalCentrDist ) \
                + GalCentrDist * InvTotMass * ( 2.0 * ( GalCentrMass / distPartGC + BoundPartMass / distPartBH ) - SqVrotsys ) )

        return CJ


    def ComputeBoundMass( self, data, GalCentrMass, GalCentrDist ):
        """iteratively computes the mass bound to the BH
        data: the particle data
        GalCentrMass: the mass of the galactic centre to be used
        GalCentrDist: the distance to the galactic centre"""

        particleData = data.GetParticles()

        BH_pos = data.GetBHPos()

        BHMass = particleData["am"][BH_pos]
        BoundPartMass = BHMass

        epsilon = 0.01

        for nIter in range( 100 ):
            BoundPartMassOld = BoundPartMass

            CJs = self.CalcJacobiConstants( data, GalCentrMass, GalCentrDist, BoundPartMass )

            MassFactor = BoundPartMass / ( GalCentrMass + BoundPartMass )
            CJL1 = 3.0 + pow( 9.0 * MassFactor, 0.666666666666 ) - 3.33333333333 * MassFactor

            BoundPartMass = BHMass

            for nPart in range( len( CJs ) ):
                if CJs[nPart] > CJL1:
                    BoundPartMass += particleData["am"][nPart]

            if epsilon > abs( BoundPartMass - BoundPartMassOld ):
                return BoundPartMass, CJs

        raise RuntimeError( "cAccrMassFinder: ComputeBoundMass: Did not converge!" )
