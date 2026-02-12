import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import numpy as np


class cPlotter():
    """the main plotting class of this application"""

    def __init__( self ):
        pass


    def PlotPointCloudXY( self, data ):
        """plots the point cloud of the hydrodynamic simulations
        data: the dataclass"""

        particledata = data.GetParticles()

        plt.scatter( particledata["x"], particledata["y"], c=particledata["am"], marker=".", s=0.1, cmap="RdYlBu" )
        cbar = plt.colorbar()

        plt.show()


    def PlotDensity( self, data, hasBH = False, Filename = None ):
        """plots the density profile of the star
        data: the dataclass
        hasBH: is true if a BH was present in the symulations, default: False"""

        particledata = data.GetParticles()
        densitymap = data.GetDensMap()
        boundaries = data.GetBoundaries()

        plt.rcParams['axes.facecolor'] = 'black'

        x = np.linspace(boundaries[0][0], boundaries[0][1], len(densitymap[0]) + 1 )
        y = np.linspace(boundaries[1][0], boundaries[1][1], len(densitymap) + 1 )

        plt.pcolormesh(x,y,densitymap, norm=LogNorm(vmin = 1e-8, vmax = 3e1), cmap='RdYlBu' )
        cbar = plt.colorbar()

        cbar.set_label( "$\\rho [M_\\odot/R_\\odot^3]$" )

        plt.xlabel( "$x [R_\\odot]$" )
        plt.ylabel( "$y [R_\\odot]$" )

        if hasBH:
            BHCoords = data.GetBHCoords()
            plt.scatter( [BHCoords[0]], [BHCoords[1]], marker = "o", facecolor='black', edgecolor='white' )

        plt.axis('equal')

        if Filename == None:
            plt.show()
        else:
            plt.savefig( Filename )
            plt.clf()
