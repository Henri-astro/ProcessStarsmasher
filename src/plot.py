import matplotlib.pyplot as plt


class cPlotter():
    """the main plotting class of this application"""

    def __init__( self ):
        pass


    def PlotPointCloudXY( self, data ):
        """plots the point cloud of the hydrodynamic simulations
        data: the dataclass"""

        particledata = data.GetParticles()

        plt.scatter( particledata["x"], particledata["y"], c=particledata["am"], marker=".", cmap="RdYlBu" )
        cbar = plt.colorbar()

        plt.show()


    def PlotDensity( self, data, hasBH = False ):
        """plots the density profile of the star
        data: the dataclass
        hasBH: is true if a BH was present in the symulations, default: False"""

        pass
