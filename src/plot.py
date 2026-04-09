import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import numpy as np


class cPlotter():
    """the main plotting class of this application"""

    def __init__( self ):
        pass


    def PlotPointCloudXY( self, data, colour ):
        """plots the point cloud of the hydrodynamic simulations
        data: the dataclass"""

        particledata = data.GetParticles()

        cutoff = 3.0014134096431455

        Included = []

        for particle in colour:
            if particle > cutoff:
                Included.append( 1.0 )
            else:
                Included.append( 0.0 )

        plt.scatter( particledata["x"], particledata["y"], c=Included, marker=".", s=0.1, cmap="RdYlBu" )
        cbar = plt.colorbar()
        plt.scatter( data.GetBHCoords()[0], data.GetBHCoords()[1], marker="o", facecolor='none', edgecolor='black' )

        plt.xlim( left = -50, right = 50 )
        plt.ylim( top = 50, bottom = -50 )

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


    def PlotGravPot( self, inputVals ):
        """plots the gravitational potential over the distance to the BH
        inputVals: the input values containing [distance, cummulative mass, grav pot]"""

        fig, ax1 = plt.subplots()

        # First plot (left y-axis)
        ax1.plot(inputVals[0], inputVals[1], 'b-')
        ax1.set_xlabel('R [$R_\\odot$]')
        ax1.set_ylabel('Mass [$M_\\odot$]', color='b')
        ax1.tick_params(axis='y', labelcolor='b')

        # Second plot (right y-axis)
        ax2 = ax1.twinx()
        ax2.plot(inputVals[0], inputVals[3], 'r-')
        ax2.set_ylabel('$R_{\\rm Hill} [R_\\odot]$', color='r')
        ax2.tick_params(axis='y', labelcolor='r')

        plt.savefig( "SingPotential.png" )


    def PlotMassOverTime( self, MassOverTime ):
        """plots the mass being accreted by the BH or part of the accretion disk over time
        MassOverTime: the data to be plotted"""

        plt.plot( list( range( len(MassOverTime) ) ), MassOverTime )

        plt.axhline( 10.0, c="grey" )

        plt.ylim( 0.0, 30.0 )

        plt.xlabel( "t [0.1 sim units]" )
        plt.ylabel( "$m_{\\rm BH} + m_{\\rm acc} [M_\\odot]$" )

        plt.savefig( "CumMassOverTime.png" )
