from src.plot import cPlotter
from src.OnFileOperation import WorkOnFile
from src.CudaDensCalc import cCudaDensCalculator
from src.CudaBoundPartCalc import cCudaBoundPartCalculator
from src.calc import cCalculator
from src.readdata import cDataReader

from concurrent.futures import ProcessPoolExecutor


def main():
    """the main function"""

    # Time = []
    # Dens = []
    #
    Folder = "/home/henri/Research/StarSmasher/50ZAMS0kmsRp4_5"

    boundaries = [[-32,32],[-18,18],[-30,30]]

    # CudaCalculator = cCudaDensCalculator( boundaries, 20 )
    CudaCalculator = cCudaBoundPartCalculator( 0.02 )

    for nFile in range( 450, 500 ):

        FileName = Folder + "/out" + str( nFile ).zfill(4) + ".sph"

        dataReader = cDataReader( FileName )

        data = dataReader.GetData()

        data.SetBoundaries( boundaries )

        calculator = cCalculator()
        calculator.SetBHPos( data )
        calculator.SetStarPos( data )

        # dist = calculator.CalcDist( data )
        #
        # if dist < 9.0:
        #     print( 436.8 * calculator.CalcVrel( data ) )
        #     return

        # CudaCalculator.CalcProjectedDensity( data )
        #
        # if nFile < 225:
        #     textcolour = "white"
        # elif nFile < 235:
        #     colourval = 0.1 * ( 235 - nFile )
        #     textcolour = ( colourval, colourval, colourval )
        # else:
        #     textcolour = "black"
        #
        # plotter = cPlotter()
        # plotter.PlotDensityNice( data, textcolour = textcolour, hasBH = True, Filename = "50Msun500kmsRp4/out" + str( nFile ).zfill(4) + ".png" )

        outputlist = CudaCalculator.CalcBoundMass( data )

        # plotter = cPlotter()
        # plotter.plotParticlesWithColour( data, outputlist, "output" )


    ##additional part for density calculation
#         header = data.GetHeader()
#         particleData = data.GetParticles()
#
#         Time.append( header["t"] * 0.443 )
#         Dens.append( particleData["rho"][data.GetStarPos()] )
#         dens = calculator.GetDensityAtPoints( data, [[particleData["x"][data.GetStarPos()],particleData["y"][data.GetStarPos()],particleData["z"][data.GetStarPos()]]] )
#
#     plotter = cPlotter()
#     plotter.plotDensityOverTime( Time, Dens )

    # FileName = "/home/henri/Research/StarSmasher/50ZAMS1000kmsRp4/out0254.sph"
    #
    # dataReader = cDataReader( FileName )
    # data = dataReader.GetData()
    #
    # boundaries = [[-15,15],[-15,15],[-30,30]]
    # data.SetBoundaries( boundaries )
    #
    # calculator = cCalculator()
    # calculator.SetBHPos( data )
    # calculator.SetStarPos( data )
    #
    # calculator.CalcVelMap( data )
    #
    # plotter = cPlotter()
    # plotter.PlotVeloMap( data )


if __name__ == "__main__":
    main()
