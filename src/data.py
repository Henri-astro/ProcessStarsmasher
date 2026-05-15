class cData():
    """a class to hold all the data required"""

    def __init__(self, header, particles):
        """fill initial data structs"""

        self.__header = header          # the header from the original file
        self.__particles = particles    # the data from the original file
        self.__boundaries = (( min(particles["x"]), max(particles["x"]) ),( min(particles["y"]), max(particles["y"]) ),( min(particles["z"]), max(particles["z"]) )) #the boundaries for the image
        self.__DensMap = None           # a density map of the area
        self.__velocityMap = None       # a velocity map of the area
        self.__BHPos = None             # the position of the black hole (if any)
        self.__BHCoords = None          # the coordinates x,y,z of the BH
        self.__GravArBH = None          # the commulative mass and gravitational potential around the BH
        self.__StarPos = None


    def GetHeader( self ):
        return self.__header


    def GetParticles( self ):
        return self.__particles


    def SetBoundaries( self, boundaries ):
        self.__boundaries = boundaries


    def GetBoundaries( self ):
        return self.__boundaries


    def SetBHPos( self, BHPos ):
        self.__BHPos = BHPos


    def GetBHPos( self ):
        return self.__BHPos


    def SetStarPos( self, StarPos ):
        self.__StarPos = StarPos


    def GetStarPos( self ):
        return self.__StarPos


    def SetBHCoords( self, BHCoords ):
        self.__BHCoords = BHCoords


    def GetBHCoords( self ):
        return self.__BHCoords


    def SetDensMap( self, DensMap ):
        self.__DensMap = DensMap


    def GetDensMap( self ):
        return self.__DensMap


    def SetVeloMap( self, VeloMap ):
        self.__velocityMap = VeloMap


    def GetVeloMap( self ):
        return self.__velocityMap


    def SetGravArBH( self, GravArBH ):
        self.__GravArBH = GravArBH


    def GetGravArBH( self ):
        return self.__GravArBH
