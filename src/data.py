class cData():
    """a class to hold all the data required"""

    def __init__(self, header, particles):
        """fill initial data structs"""

        self.__header = header          # the header from the original file
        self.__particles = particles    # the data from the original file
        self.__boundaries = (( min(particles["x"]), max(particles["x"]) ),( min(particles["y"]), max(particles["y"]) )) #the boundaries for the image
        self.__DensMap = None           # a density map of the area
        self.__BHPos = None             # the position of the black hole (if any)


    def GetHeader( self ):
        return self.__header


    def GetParticles( self ):
        return self.__particles


    def GetBoundaries( self ):
        return self.__boundaries


    def SetBHPos( self, BHPos ):
        self.__BHPos = BHPos


    def GetBHPos( self ):
        return self.__BHPos


    def SetDensMap( self, DensMap ):
        self.__DensMap = DensMap


    def GetDensMap( self ):
        return self.__DensMap
