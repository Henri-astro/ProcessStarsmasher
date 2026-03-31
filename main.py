from src.readdata import cDataReader
from src.plot import cPlotter
from src.calc import cCalculator
from src.findAccrMass import cAccrMassFinder


def main():
    """the main function"""

    folder = "/home/henri/Research/StarSmasher/0kmsRp0"
    #
    # MassFinder = cAccrMassFinder()
    #
    # massOverTime = MassFinder.ComputeAccretedMass( folder )
    #
    # plotter = cPlotter()
    # plotter.PlotMassOverTime( massOverTime )

    filelist = [ folder + "/out" + str( num ).zfill(4) + ".sph" for num in range( 321 ) ]

    # filelist = [ "/home/henri/Research/StarSmasher/0kmsRp0/out0320.sph" ]

    BoundMasses = []

    for entry in filelist:

        dataReader = cDataReader( entry )

        data = dataReader.GetData()

        data.SetBoundaries( [[-15,15],[-15,15]] )

        calculator = cCalculator()

        calculator.SetBHPos( data )
        # calculator.MakeDensityMeshXY( data, (1000,1000) )

        calculator.ComputeGravPotBH( data )

        GravPot = data.GetGravArBH()

        MassFinder = cAccrMassFinder()

        BoundMass = MassFinder.ComputeBoundMass( data, 4.1e6, 8.9e5 )

        print( BoundMass )

        BoundMasses.append( BoundMass )

    plotter = cPlotter()
    plotter.PlotMassOverTime( BoundMasses )


if __name__ == "__main__":
    main()

