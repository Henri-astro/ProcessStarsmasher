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


    def SetStarPos( self, data ):
        """sets the position of the star to the densest particle that is not a BH
        data: the data structure"""

        header = data.GetHeader()
        particleData = data.GetParticles()

        dens = 0
        Pos = -1

        for nPart in range( header["ntot"] ):
            if nPart == data.GetBHPos():
                continue

            if particleData["rho"][nPart] > dens:
                dens = particleData["rho"][nPart]
                Pos = nPart

        data.SetStarPos( Pos )


    def GetDensityAtPoints( self, data, points ):
        """computes the density for a given list of points
        data: the data structure
        points: a list of points [x,y,z] at which the density is to be computed"""

        return self.GetValsAtPoints( data, ["rho"], points )["rho"]


    def GetValsAtPoints( self, data, fields, points ):
        """computes the values for the given fields at a given list of points
        data: the data structure
        fields: the fields for which the values are to be computed
        points: a list of points [x,y,z] at which the density is to be computed"""

        # looking through all points takes time, therefore I want to compute the minimum and maximum coordinates in pre-processing
        # to quickly exclude points too far from the point cloud
        minVals = points[0].copy()
        maxVals = points[0].copy()

        for point in points:
            for nCoord in range( 3 ):
                if minVals[ nCoord ] > point[ nCoord ]:
                    minVals[ nCoord ] = point[ nCoord ]
                elif maxVals[ nCoord ] < point[ nCoord ]:
                    maxVals[ nCoord ] = point[ nCoord ]

        # detailed calculations

        Res = {}

        for field in fields:
            Res[field] = [ 0 for point in points ]

        header = data.GetHeader()
        particleData = data.GetParticles()

        CoordNames = [ "x", "y", "z" ]

        for nPart in range( header["ntot"] ):
            #exclude the BH
            if nPart == data.GetBHPos():
                continue

            MaxDist = 2.0 * particleData["hp"][nPart]

            #exclude particles too far away
            skip = False    # helper variable to determine if this particle should be skipped

            for nCoord in range( 3 ):
                if particleData[CoordNames[nCoord]][nPart] + MaxDist < minVals[nCoord]:
                    skip = True
                    break

                if particleData[CoordNames[nCoord]][nPart] - MaxDist > maxVals[nCoord]:
                    skip = True
                    break

            if skip:
                continue

            #use the remaining particles with points
            for nPoint in range( len( points ) ):
                SqDist = Sq( particleData["x"][nPart] - points[ nPoint ][0] ) + Sq( particleData["y"][nPart] - points[ nPoint ][1] ) + Sq( particleData["z"][nPart] - points[ nPoint ][2] )

                if SqDist > Sq( MaxDist ):
                    continue

                DensPart = particleData["am"][nPart] * self.GetKernelValue( math.sqrt( SqDist ), particleData["hp"][nPart] )
                RelDensPart = DensPart / particleData["rho"][nPart]

                for field in fields:
                    if field == "rho":
                        Res[field][nPoint] += DensPart
                    else:
                        Res[field][nPoint] += RelDensPart * particleData[field][nPart]

        return Res


    def GetDensity( self, data, pos ):
        """computes the density of the star at the point 'pos'
        data: the data structure
        pos: the position [x,y,z] at which the density is to be determined"""

        return self.GetDensityAtPoints( data, [pos] )[0]


    def MakeDensityMeshXY( self, data, size, z=0 ):
        """a function to transform the pointcloud into a density map
        data: the data structure
        size: the desired size of the density map
        z: the z-plane to be used"""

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


    def ComputeProjectedDensity( self, data, Resolution, direction ):
        """computes the projected density of the star
        data: the data to work on
        Resolution: the resolution to be used [pixel/Rsun]
        direction: the direction the map is looked at "x", "y", and "z" are valid inputs, "x" means that the resulting image will show the y-z-plane"""

        bounds = data.GetBoundaries()

        Size = []

        for nDim in range( len( bounds ) ):
            Size.append( int(( bounds[nDim][1] - bounds[nDim][0] ) * Resolution + 0.5 ))

        CellSize = 1.0 / Resolution

        Coords = []

        for nX in range( Size[0] ):
            for nY in range( Size[1] ):
                for nZ in range( Size[2] ):
                    Coords.append( [ bounds[0][0] + nX * CellSize, bounds[1][0] + nY * CellSize, bounds[2][0] + nZ * CellSize ] )

        print( "The number of Coords is:" + str( len( Coords ) ) )

        Densities = self.GetDensityAtPoints( data, Coords )

        Mesh = self.buildMeshFromVector( Densities, Size, CellSize, direction )

        data.SetDensMap( Mesh )


    def buildMeshFromVector( self, DensVector, Size, CellSize, direction ):
        """builds a projected density mesh from a vector containing all 3 dimensions
        DensVector: the vector containing the densities sorted by x times y times z
        Size: the number of cells [x,y,z]
        CellSize: the edge length of a cell in Rsun
        direction: the direction the map is looked at "x", "y", and "z" are valid inputs, "x" means that the resulting image will show the y-z-plane"""

        DirNumber = 0       # the number of the direction

        if direction == "x":
            DirNumber = 0
        elif direction == "y":
            DirNumber = 1
        elif direction == "z":
            DirNumber = 2
        else:
            raise ValueError( "cCalculator: buildMeshFromVector: Invalid direction!" )

        Mesh = [ [ 0 for nDir2 in range( Size[ (DirNumber + 2)%3 ] ) ] for nDir in range( Size[ (DirNumber + 1)%3 ] ) ]

        for nElem in DensVector:
            TDCoord = [ int( nElem / (Size[1] * Size[2]) ), int( nElem / Size[2] )%Size[1], nElem % Size[2] ]

            Line = TDCoord[ ( DirNumber + 1 ) % 3 ]
            Col = TDCoord[ ( DirNumber + 2 ) % 3 ]

            Mesh[Line][Col] += DensVector[nElem]

        for nLine in range( len( Mesh ) ):
            for nCol in range( len( Mesh ) ):
                Mesh[nLine][nCol] *= CellSize

        return Mesh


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


    def GetTemperature( self, data, points ):
        """computes the temperature at the given coordinates
        data: the data structure
        points: the coordinates [x,y,z] at which the density is to be determined"""

        # simulation units to cgs
        munit=1.9891e33        # number of g in unit of mass.  Use 1.9891e33 if want solar mass.
        runit=6.9599e10        # number of cm in the unit of length.  Use 6.9599e10 if want solar radius.

        Temps = []             # array for the temperatures in K

        #get all the variables from the data
        CompVals = self.GetValsAtPoints( data, ["rho", "u", "meanmolecular"], points )

        for nPoint in range( len( points )):

            dens = CompVals["rho"][nPoint]
            denscgs = dens * munit / Cube( runit )
            u = CompVals["u"][nPoint]
            ucgs = u * G_CGS * munit / runit
            meanmolecularmass = CompVals["meanmolecular"][nPoint]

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

            Temps.append( SolveQuarticEquation( -ucgs / b, a / b ) )

        # it should be noted that a, b and u are all positive, which means that we expect only one positive solution for the temperature (a T + b T^4 is increasing monotonically for T > 0)
        return Temps


    def ComputeGravPotBH( self, data ):
        """computes the gravitational potential around the BH as a function of distance from the BH
        data: the data structure
        This function assumes a late stage of the simulation in which the material has circularised around the BH"""

        # compute the mass of the shell around the BH
        particleData = data.GetParticles()

        BH_mass = particleData["am"][ data.GetBHPos() ]
        BH_Coords = data.GetBHCoords()

        # we assume circular simmetry, however, since the disc can have some structure we choose points from 6 directions ( -x, +x, -y, +y, -z, +z )
        # since the density gradient is going to be biggest close to the BH we choose a logarithmic distribution of distances

        dists = [0.05 * pow(2.0, i) for i in range( 10 )]    #distance from the BH in Rsun

        Coords = []

        for dist in dists:
            for Dir in range(3):
                NewCoords = BH_Coords.copy()
                NewCoords[Dir] += dist
                Coords.append( NewCoords )

                NewCoords = BH_Coords.copy()
                NewCoords[Dir] -= dist
                Coords.append( NewCoords )

        # compute the densities for the resulting point cloud
        RawDensities = self.GetDensityAtPoints( data, Coords )

        # every 6 points give the average density of a sphere
        factor = 1.0 / 6.0

        Densities = []

        for nDist in range( len( dists ) ):
            dens = sum( RawDensities[ 6*nDist: 6*( nDist + 1 ) ] )
            Densities.append( dens * factor )

        # use the densities to compute the commulative mass
        ftpi = 4.0 / 3.0 * math.pi

        CumMass = [ BH_mass + ftpi * Densities[0] * Cube( dists[0] ) ]      # in Msun

        for nDist in range( 1, len( dists ) ):
            CumMass.append( CumMass[-1] + ftpi * Densities[nDist] * ( Cube( dists[nDist] ) - Cube( dists[nDist-1] ) ) )

        GravPot = []

        for nDist in range( len( dists ) ):
            GravPot.append( -CumMass[nDist] / dists[nDist] )

        data.SetGravArBH( [ dists, CumMass, GravPot ] )


    def CalcDist( self, data ):
        """compute the distance between star and BH
        data: the data structure"""

        BHPos = data.GetBHPos()
        StarPos = data.GetStarPos()

        particleData = data.GetParticles()

        return math.sqrt( Sq( particleData["x"][BHPos] - particleData["x"][StarPos] ) + Sq( particleData["y"][BHPos] - particleData["y"][StarPos] ) + Sq( particleData["z"][BHPos] - particleData["z"][StarPos] ) )


    def CalcVrel( self, data ):
        """computes the relative velocity between star and BH
        data: the data structure"""

        BHPos = data.GetBHPos()
        StarPos = data.GetStarPos()

        particleData = data.GetParticles()

        return math.sqrt( Sq( particleData["vx"][BHPos] - particleData["vx"][StarPos] ) + Sq( particleData["vy"][BHPos] - particleData["vy"][StarPos] ) + Sq( particleData["vz"][BHPos] - particleData["vz"][StarPos] ) )


    def CalcVelMap( self, data ):
        """computes the velocity map of the star
        data: the data structure"""

        points = []

        res = 10        # resolution in points per Rsun

        particleData = data.GetParticles()
        boundaries = data.GetBoundaries()
        StarPos = data.GetStarPos()

        nPointsX = ( boundaries[0][1] - boundaries[0][0] ) * res
        nPointsY = ( boundaries[1][1] - boundaries[1][0] ) * res

        delta = 1.0 / res

        for XPos in range( nPointsX ):
            for YPos in range( nPointsY ):
                points.append( [ boundaries[0][0] + XPos * delta, boundaries[1][0] + YPos * delta, 0.0 ] )

        vals = self.GetValsAtPoints( data, ["vx", "vy", "vz"], points )

        #make final mesh
        mesh = [[ 0.0 for XPos in range( nPointsY ) ] for YPos in range( nPointsX ) ]

        for XPos in range( nPointsX ):
            for YPos in range( nPointsY ):
                veloX = vals["vx"][ XPos * nPointsY + YPos ] - particleData["vx"][StarPos]
                veloY = vals["vy"][ XPos * nPointsY + YPos ] - particleData["vy"][StarPos]
                veloZ = vals["vz"][ XPos * nPointsY + YPos ] - particleData["vz"][StarPos]

                mesh[YPos][XPos] = math.sqrt( Sq( veloX ) + Sq( veloY ) + Sq( veloZ ) ) * 436.8

        data.SetVeloMap( mesh )
