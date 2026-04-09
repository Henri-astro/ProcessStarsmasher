# this file contains the function to be executed for each file

from src.readdata import cDataReader
from src.calc import cCalculator
from src.findAccrMass import cAccrMassFinder


def WorkOnFile( FileName ):
    """does the work to be performed on the individual files
    FileName: the name of the file to process"""

    dataReader = cDataReader( FileName )

    data = dataReader.GetData()

    data.SetBoundaries( [[-15,15],[-15,15]] )

    calculator = cCalculator()

    calculator.SetBHPos( data )
    # calculator.MakeDensityMeshXY( data, (1000,1000) )

    calculator.ComputeGravPotBH( data )

    GravPot = data.GetGravArBH()

    MassFinder = cAccrMassFinder()

    BoundMass = MassFinder.ComputeBoundMass( data, 4.1e6, 8.9e5 )[0]

    return BoundMass
