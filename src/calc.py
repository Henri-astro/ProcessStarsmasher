from src.common import G_CGS, Sq, Cube
from src.math import SolveQuarticEquation
import math


class cCalculator():
    """a class for all the calculations"""


    def __init__( self ):
        pass


    def SetBHPos( self, data ):
        """finds and sets the position of a single BH
        data: the data structure"""

        header = data.GetHeader()
        particleData = data.GetParticles()

        #assume there is maximally one BH (or NS) and it is at least 1.0 Msun big
        for nPart in range( header["ntot"] ):
            if 1.0 < particleData["am"][nPart]:
                data.SetBHPos( nPart )
                data.SetBHCoords( [particleData["x"][nPart], particleData["y"][nPart], particleData["z"][nPart]] )


    def GetDensityAtPoints( self, data, points ):
        """computes the density for a given list of points
        data: the data structure
        points: a list of points [x,y,z] at which the density is to be computed"""

        Dens = [ 0 for point in points ]

        header = data.GetHeader()
        particleData = data.GetParticles()

        for nPart in range( header["ntot"] ):
            if nPart == data.GetBHPos():
                continue

            for nPoint in range( len( points ) ):
                SqDist = Sq( particleData["x"][nPart] - points[ nPoint ][0] ) + Sq( particleData["y"][nPart] - points[ nPoint ][1] ) + Sq( particleData["z"][nPart] - points[ nPoint ][2] )

                MaxDist = 2.0 * particleData["hp"][nPart]

                if SqDist > Sq( MaxDist ):
                    continue

                Dens[nPoint] += particleData["am"][nPart] * self.GetKernelValue( math.sqrt( SqDist ), particleData["hp"][nPart] )

        return Dens


    def GetDensity( self, data, pos ):
        """computes the density of the star at the point 'pos'
        data: the data structure
        pos: the position [x,y,z] at which the density is to be determined"""

        return self.GetDensityAtPoints( data, [pos] )[0]


    def MakeDensityMeshXY( self, data, size, z=0 ):
        """a function to transform the pointcloud into a density map
        data: the data structure
        size: the desired size of the density map"""

        # header = data.GetHeader()
        # particleData = data.GetParticles()
        # bounds = data.GetBoundaries()
        #
        # CellSizeX = ( bounds[0][1] - bounds[0][0] ) / size[0]
        # CellSizeY = ( bounds[1][1] - bounds[1][0] ) / size[1]
        #
        # Mesh = [[0] * size[0] for n in range( size[1] )]
        #
        # for nPart in range( header["ntot"] ):
        #     if nPart == data.GetBHPos():
        #         continue
        #
        #     PosX = int( ( particleData["x"][nPart] - bounds[0][0] ) / CellSizeX )
        #     PosY = int( ( particleData["y"][nPart] - bounds[1][0] ) / CellSizeY )
        #
        #     MaxDist = 2.0 * particleData["hp"][nPart]      #the distance up to which the particle affects the cells
        #
        #     #exclude particle too far away from z = 0
        #     if Sq( particleData["z"][nPart] - z ) > Sq( MaxDist ):
        #         continue
        #
        #     for CellX in range( PosX - int( MaxDist / CellSizeX ) - 1, PosX + int( MaxDist / CellSizeX ) + 1 ):
        #         if CellX >= size[0] or CellX < 0:
        #             continue
        #         for CellY in range( PosY - int( MaxDist / CellSizeY ) - 1, PosY + int( MaxDist / CellSizeY ) + 1 ):
        #             if CellY >= size[1] or CellY < 0:
        #                 continue
        #
        #             SqDist = Sq( particleData["x"][nPart] - ( bounds[0][0] + ( CellX + 0.5 ) * CellSizeX )) + Sq( particleData["y"][nPart] - ( bounds[1][0] + ( CellY + 0.5 ) * CellSizeY )) + Sq( particleData["z"][nPart] - z )
        #             Mesh[CellY][CellX] += particleData["am"][nPart] * self.GetKernelValue( math.sqrt( SqDist ), particleData["hp"][nPart] )
        #
        # data.SetDensMap( Mesh )

        bounds = data.GetBoundaries()

        CellSizeX = ( bounds[0][1] - bounds[0][0] ) / size[0]
        CellSizeY = ( bounds[1][1] - bounds[1][0] ) / size[1]

        Coords = []

        for nX in range( size[0] ):
            for nY in range( size[1] ):
                Coords.append( [ bounds[0][0] + ( nX + 0.5 ) * CellSizeX, bounds[1][0] + ( nY + 0.5 ) * CellSizeY, z ] )

        Densities = self.GetDensityAtPoints( data, Coords )

        Mesh = [ [] for nY in range( size[1] ) ]

        for nX in range( size[0] ):
            for nY in range( size[1] ):
                Mesh[nY].append( Densities[ size[0]*nY + nX ] )

        data.SetDensMap( Mesh )


    def GetKernelValue( self, Dist, h ):
        """returns the density kernel value
        q: the input parameter for the Kernel
        h: the particles smoothing length"""

        return self.WendlandKernel( Dist, h )


    def CubicKernel( self, Dist, h ):
        """returns the density kernel value for a Cubic Kernel
        Dist: the distance between particle and coordinate
        h: the particles smoothing length"""

        factor = 1.0 / ( math.pi * Cube( h ) )
        q = Dist/h

        if q < 0.0:
            raise ValueError( "Invalid value q in cCalculator:GetKernelValue" )
        elif q < 1.0:
            return factor * ( 1.0 - 1.5 * Sq( q ) + 0.75 * Cube( q ) )
        elif q < 2.0:
            return factor * 0.25 * Cube( 2.0 - q )
        else:
            return 0.0


    def WendlandKernel( self, Dist, h ):
        """returns the density kernel value for a Wendland Kernel
        Dist: the distance between particle and coordinate
        h: the particles smoothing length"""

        factor = 495.0 / ( 256.0 * math.pi * Cube( h ) )
        q = Dist/h

        if q < 0.0:
            raise ValueError( "Invalid value q in cCalculator:GetKernelValue" )
        elif q < 2.0:
            return factor * Sq( Cube( 1.0 - 0.5 * q )) * ( 1.0 + 3.0 * q + 35.0 / 12.0 * Sq( q ) )
        else:
            return 0.0


    def GetFieldValue( self, data, pos, field_value ):
        """computes the value for a component of a vector field from the data
        data: the data structure
        pos: the position [x,y,z] at which the density is to be determined
        field_value: the name of the component to be used"""

        particleData = data.GetParticles()

        val = 0

        for nPart in range( len( particleData["x"] )):
            SqrDist = Sq( particleData["x"][nPart] - pos[0] ) + Sq( particleData["y"][nPart] - pos[1] ) + Sq( particleData["z"][nPart] - pos[2] )

            if SqrDist < 4.0 * Sq( particleData["hp"][nPart] ):
                Dist = math.sqrt( SqrDist )

                val += particleData["am"][nPart] / particleData["rho"][nPart] * particleData[field_value][nPart] * self.GetKernelValue( Dist, particleData["hp"][nPart] )

        return val


    def GetTemperature( self, data, pos ):
        """computes the temperature at the given coordinates
        data: the data structure
        pos: the position [x,y,z] at which the density is to be determined"""

        # simulation units to cgs
        munit=1.9891e33        # number of g in unit of mass.  Use 1.9891e33 if want solar mass.
        runit=6.9599e10        # number of cm in the unit of length.  Use 6.9599e10 if want solar radius.

        #get all the variables from the data
        dens = self.GetDensity( data, pos )
        denscgs = dens * munit / Cube( runit )
        u = self.GetFieldValue( data, pos, "u" )
        ucgs = u * G_CGS * munit / runit
        meanmolecularmass = self.GetFieldValue( data, pos, "meanmolecular" )

        #some more constants
        boltz = 1.380658e-16    # boltzman constant in erg/kelvin
        c = 2.997924580e10      # speed of light in cm/sec
        planck = 6.6260755e-27  # Planck constant in gram*cm**2/sec
        sigma = Sq( math.pi ) * boltz * Cube( boltz * 2.0 * math.pi / planck) / ( 60.0 * Sq( c ))   # the Stephan Bolztman constant

        # u = u_gas + u_rad with u_gas = 1/(gamma - 1) k_B T / ( mu m_H ) and u_rad = 4 sigma/ (c rho) T^4
        # for a monoatomic gas gamma = 5/3 => 1/(gamme -1) = 1.5
        # this gives us an equation u = a T + b T^4 with:
        a = 1.5 * boltz / ( meanmolecularmass )
        b = 4.0 * sigma / ( c * denscgs )

        # it should be noted that a, b and u are all positive, which means that we expect only one positive solution for the temperature (a T + b T^4 is increasing monotonically for T > 0)
        return SolveQuarticEquation( -ucgs / b, a / b )


    def ComputeGravPotBH( self, data ):
        """computes the gravitational potential around the BH as a function of distance from the BH
        data: the data structure
        This function assumes a late stage of the simulation in which the material has circularised around the BH"""

        dist = [0.5 * pow(2.0, i) for i in range( 10 )]    #distance from the BH in Rsun

        # compute the mass of the shell around the BH
        #TODO
