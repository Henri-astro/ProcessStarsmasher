from src.plot import cPlotter
from src.OnFileOperation import WorkOnFile
from src.CudaCalc import cCudaCalculator
from src.calc import cCalculator
from src.readdata import cDataReader

from concurrent.futures import ProcessPoolExecutor


def main():
    """the main function"""

    Folder = "/home/henri/Research/StarSmasher/100ZAMS2000kms"

    boundaries = [[-32,32],[-18,18],[-30,30]]

    CudaCalculator = cCudaCalculator( boundaries, 20, 2 )

    for nFile in range( 120 ): #996

        FileName = Folder + "/out" + str( nFile ).zfill(4) + ".sph"

        dataReader = cDataReader( FileName )

        data = dataReader.GetData()

        data.SetBoundaries( boundaries )

        calculator = cCalculator()
        calculator.SetBHPos( data )
        CudaCalculator.CalcProjectedDensity( data )

        plotter = cPlotter()
        plotter.PlotDensityNice( data, textcolour = "white", hasBH = True, Filename = "output/out" + str( nFile ).zfill(4) + ".png" )


if __name__ == "__main__":
    main()
