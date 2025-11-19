class cColourmesh()
    """a class to hold the colourmesh structure"""

    def __init__( self, value = 0 ):
        self.__colourmeshList = None
        self.__value = value


    def SetValue( self, value ):
        self.__value = value
        self.__colourmeshList = None


    def SetColourmap( self, colourmeshlist ):
        self.__colourmeshList = colourmeshlist
        self.__value = None


    def GetContents( self ):
        if None != self.__colourmeshList:
            return self.__colourmeshList

        if None != self.__value:
            return self.__value

        raise ValueError( "Empty colourmesh" )
