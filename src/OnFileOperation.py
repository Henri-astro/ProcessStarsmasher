# this file contains the function to be executed for each file

from src.readdata import cDataReader
from src.calc import cCalculator
from src.findAccrMass import cAccrMassFinder
from src.plot import cPlotter


def WorkOnFile( FileName ):
    """does the work to be performed on the individual files
    FileName: the name of the file to process"""

    dataReader = cDataReader( FileName )

    data = dataReader.GetData()

    data.SetBoundaries( [[-15,15],[-15,15],[-15,15]] )

    calculator = cCalculator()

    calculator.SetBHPos( data )
    calculator.ComputeProjectedDensity( data, 1, "z" )

    plotter = cPlotter()

    PlotDensity( data, hasBH = True, Filename = FileName[:-3] + "png" )
