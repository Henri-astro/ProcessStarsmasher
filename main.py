from src.readdata import cDataReader
from src.plot import cPlotter


def main():
    """the main function"""

    dataReader = cDataReader( "out0003.sph" )

    data = dataReader.GetData()

    plotter = cPlotter()

    plotter.PlotPointCloudXY( data )
    plotter.PlotDensity( data, True )


if __name__ == "__main__":
    main()

