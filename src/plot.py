import matplotlib.pyplot as plt
import matplotlib.colors as colors
from matplotlib.colors import LogNorm, Normalize
from matplotlib.colors import LinearSegmentedColormap
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
import matplotlib.font_manager as fm

from src.calc import cCalculator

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

        densitymap = data.GetDensMap()
        boundaries = data.GetBoundaries()

        plt.rcParams['axes.facecolor'] = 'black'

        x = np.linspace(boundaries[0][0], boundaries[0][1], len(densitymap[0]) + 1 )
        y = np.linspace(boundaries[1][0], boundaries[1][1], len(densitymap) + 1 )

        plt.pcolormesh(x,y,densitymap, norm=LogNorm(vmin = 1e-8, vmax = 3e1), cmap='RdYlBu' )
        cbar = plt.colorbar()

        cbar.set_label( "$\\rho [M_\\odot/R_\\odot^2]$" )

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


    def PlotDensityNice( self, data, textcolour = "white", hasBH = False, Filename = None ):
        """plots the density profile of the star for video production
        data: the dataclass
        hasBH: is true if a BH was present in the symulations, default: False"""

        densitymap = data.GetDensMap()
        boundaries = data.GetBoundaries()

        textsize = 12

        dpi = 100

        fig = plt.figure(figsize=(len(densitymap[0])/dpi, len(densitymap)/dpi), dpi=dpi)
        ax = fig.add_axes([0, 0, 1, 1])  # fill entire figure

        fig.patch.set_facecolor('black')
        ax.set_facecolor('black')

        #make colourmap
        base = plt.get_cmap('RdYlBu')

        new_cmap = LinearSegmentedColormap.from_list(
            'RdYlBu_black',
            ['black', base(0.0), base(0.2), base(0.4), base(0.6), base(0.8), base(1.0)]
        )

        # Use imshow instead of pcolormesh for exact pixel mapping
        c = ax.imshow(densitymap, cmap=new_cmap, norm=LogNorm(vmin = 1e-8, vmax = 3e1), interpolation='nearest', extent=[boundaries[0][0], boundaries[0][1], boundaries[1][0], boundaries[1][1]], origin="lower" )

        ax.autoscale(False)

        if hasBH:
            BHCoords = data.GetBHCoords()
            ax.scatter( [BHCoords[0]], [BHCoords[1]], marker = "o", s = 20, facecolor='black', edgecolor='white' )

        ax.set_axis_off()

        # Add colorbar (floating inside)
        # Manually add colorbar axes (does NOT affect main image)
        cax = fig.add_axes([0.89, 0.3, 0.03, 0.6])  # [x, y, width, height]
        cbar = fig.colorbar(c, cax=cax, fraction=0.046, pad=-0.04)
        cbar.ax.tick_params(labelsize=textsize, colors=textcolour)
        cbar.outline.set_edgecolor(textcolour)

        cbar.set_label( "$\\rho [M_\\odot/R_\\odot^2]$", fontsize=textsize, color = textcolour )

        #set scalebar
        fontprops = fm.FontProperties(size=textsize)

        scalebar = AnchoredSizeBar(
            ax.transData,     # use data coordinates
            5,               # length of the bar (in your data units!)
            '5 $R_\\odot$',       # label
            loc='lower right',
            pad=0.3,
            bbox_to_anchor=(0.95, 0.03),   # (x, y) in axes coords
            bbox_transform=ax.transAxes,
            borderpad=0.0,
            frameon=False,
            color=textcolour,
            size_vertical=0.1,  # thickness of the bar
            fontproperties=fontprops
        )

        ax.add_artist(scalebar)

        # add credit line
        ax.text(
            0.02, 0.02,                      # position (relative)
            "Credit: Henriette Wirth, Jaroslav Haas, Jamie Lombardi,\nTereza Jerabkova and Pavel Kroupa (2026)",        # multiline text
            transform=ax.transAxes,          # <-- key part
            color=textcolour,
            fontsize=textsize,
            va='bottom',
            ha='left'
        )

        #time
        ax.text(
            0.95, 0.95,                      # position (relative)
            "t = " + "{:.0f}".format( data.GetHeader()["t"] * 0.443 ) + " h",        # multiline text
            transform=ax.transAxes,          # <-- key part
            color=textcolour,
            fontsize=textsize,
            va='top',
            ha='right'
        )

        #initial masses and relative velocities
        calculator = cCalculator()
        vrel = calculator.CalcVrel( data )

        ax.text(
            0.02, 0.95,                      # position (relative)
            "$M_\\mathrm{\\ast}^\\mathrm{ini} = 50 M_\\odot$\n$M_\\mathrm{BH}^\\mathrm{ini} = 10 M_\\odot$",#\n$M_\\mathrm{rem} = 1.4 M_\\odot$\n\n$v_\\mathrm{rel} = 2500$ km/s",        # multiline text
            transform=ax.transAxes,          # <-- key part
            color=textcolour,
            fontsize=textsize,
            va='top',
            ha='left'
        )

        #save file
        plt.savefig(Filename, dpi=dpi)
        plt.close( fig )


    def PlotVeloMap( self, data ):
        """plots the velocity map
        data: the dataclass"""

        veloMap = data.GetVeloMap()
        boundaries = data.GetBoundaries()

        plt.rcParams['axes.facecolor'] = 'black'

        x = np.linspace(boundaries[0][0], boundaries[0][1], len(veloMap[0]) + 1 )
        y = np.linspace(boundaries[1][0], boundaries[1][1], len(veloMap) + 1 )

        # norm = colors.TwoSlopeNorm(
        #     vmin=0,     # red limit
        #     vcenter=42, # white center
        #     vmax=900    # blue limit
        # )

        cmap = colors.ListedColormap(["red", "blue"])

        # Boundary at 42
        norm = colors.BoundaryNorm([0, 42, 900], cmap.N)

        plt.pcolormesh(x,y,veloMap, cmap=cmap, norm=norm )
        cbar = plt.colorbar()

        particledata = data.GetParticles()
        StarPos = data.GetStarPos()

        plt.scatter( [particledata["x"][StarPos]], [particledata["y"][StarPos]], marker = "x", color = "black" )

        cbar.set_label( "$v$ [km/s]" )

        plt.xlabel( "$x [R_\\odot]$" )
        plt.ylabel( "$y [R_\\odot]$" )

        plt.axis('equal')

        plt.savefig( "velocities.png" )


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


    def plotDensityOverTime( self, time, density ):
        """very quickly and dirty function -> remove later"""

        plt.plot( time, density )

        plt.xlabel( "T [h]" )
        plt.ylabel( "$\\rho_c [M_\\odot/R_\\odot^3]$" )

        plt.savefig( "densovertime.png" )


    def plotParticlesWithColour( self, data, colours, outputfolder ):
        """plots the particles coloured depending on the colour list
        data: the dataclass containing all the particle data
        colours: a list of numbers translated to colours for the individual particles"""

        header = data.GetHeader()
        particledata = data.GetParticles()

        fig, ax = plt.subplots()

        plt.scatter( particledata["x"], particledata["y"], s = 0.1, c = colours.tolist(), cmap = "viridis", norm = Normalize(vmin=0, vmax=2) )

        ax.set_xlim( -20.0, 20.0 )
        ax.set_ylim( -20.0, 20.0 )

        ax.set_aspect('equal')

        plt.savefig( outputfolder + "/" + str( int( 10 * header["t"] ) ).zfill(4) + ".png" )
        plt.clf()
