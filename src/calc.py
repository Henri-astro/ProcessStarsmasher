from src.colourmesh import cColourmesh


class Calculator():
    """a class for all the calculations"""


    def __init__( self ):
        pass


    def FillDensityMap( Mesh, particleData, boundaries, coord0, coord1 ):
        """fills a density map
        particleData: the place were all the particle information is stored"""

        maxNumParticlesPCell = 20   #number of particles I allow in a cell

        nParticles = 0
        for nElem in range( len( particleData[coord0] ) ):
            if not ( boundaries[0][0] < particleData[coord0][nElem] < boundaries[0][1] ):
                continue

            if not ( boundaries[1][0] < particleData[coord1][nElem] < boundaries[1][1] ):
                continue

            nParticles += 1
            if nParticles == maxNumParticlesPCell:
                #divide grid further and run this function again
                Colourmeshlist = []
                for Dir0 in range( 2 ):
                    for Dir1 in range( 2 ):
                        colourmesh = cColourmesh()
                        Dist0 = 0.5 ( boundaries[0][1] - boundaries[0][0] )
                        Dist1 = 0.5 ( boundaries[1][1] - boundaries[1][0] )
                        FillDensityMap( colourmesh, particleData, ((boundaries[0][0] + Dir0 * Dist0, boundaries[0][0] + 2.0 * Dir0 * Dist0),((boundaries[1][0] + Dir1 * Dist1, boundaries[1][0] + 2.0 * Dir1 * Dist1))), coord0, coord1 )
                        Colourmeshlist.append( colourmesh )

                Mesh.SetColourmap( colourmesh )


    def MakeDensityMap( data ):
        """a function to transform the pointcloud into a density map
        data: the data structure"""

        header = data.GetHeader()
        particleData = data.GetParticles()
        bounds = data.GetBoundaries()


