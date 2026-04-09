from src.plot import cPlotter
from src.OnFileOperation import WorkOnFile

from concurrent.futures import ProcessPoolExecutor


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


    with ProcessPoolExecutor() as executor:
        BoundMasses = list(executor.map(WorkOnFile, filelist))


    plotter = cPlotter()
    plotter.PlotMassOverTime( BoundMasses )


if __name__ == "__main__":
    main()

