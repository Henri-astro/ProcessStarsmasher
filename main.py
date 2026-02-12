from src.readdata import cDataReader
from src.plot import cPlotter
from src.calc import cCalculator


def main():
    """the main function"""

    #folder = "/home/henri/Research/StarSmasher/20Msun200000p/"

    #filelist = [ folder + "out" + str( num ).zfill(4) + ".sph" for num in range( 70 ) ]

    filelist = [ "out0320.sph" ]

    for entry in filelist:

        dataReader = cDataReader( entry )

        data = dataReader.GetData()

        data.SetBoundaries( [[-18,15],[-15,15]] )

        calculator = cCalculator()

        calculator.SetBHPos( data )
        calculator.MakeDensityMeshXY( data, (1000,1000) )

        plotter = cPlotter()

        # plotter.PlotPointCloudXY( data )
        plotter.PlotDensity( data, True, Filename = entry.replace( ".sph", ".png" ) )


if __name__ == "__main__":
    main()

