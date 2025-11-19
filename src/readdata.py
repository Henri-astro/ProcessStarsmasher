import numpy as np
import mmap

from src.data import cData


class cDataReader():
    """a class to read in all the data needed for future computations"""

    def __init__( self, filename ):
        """initializes the dataReader"""

        self.__data = None

        #declare datatypes
        self.__header_dtype = np.dtype([
                    ('ntot', np.int32), ('nnopt', np.int32), ('hco', np.float64), ('hfloor', np.float64),
                    ('sep0', np.float64), ('tf', np.float64), ('dtout', np.float64), ('nout', np.int32),
                    ('nit', np.int32), ('t', np.float64), ('nav', np.int32), ('alpha', np.float64),
                    ('beta', np.float64), ('tjumpahead', np.float64), ('ngr', np.int32), ('nrelax', np.int32),
                    ('trelax', np.float64), ('dt', np.float64), ('omega2', np.float64), ('ncooling', np.int32),
                    ('erad', np.float64), ('ndisplace', np.int32), ('displacex', np.float64), ('displacey', np.float64),
                    ('displacez', np.float64), ('junk', np.float64)
                ])      #datatype for the header

        self.__particle_dtype = np.dtype([
                    ('x', np.float64), ('y', np.float64), ('z', np.float64), ('am', np.float64),
                    ('hp', np.float64), ('rho', np.float64), ('vx', np.float64), ('vy', np.float64),
                    ('vz', np.float64), ('vxdot', np.float64), ('vydot', np.float64), ('vzdot', np.float64),
                    ('u', np.float64), ('udot', np.float64), ('grpot', np.float64), ('meanmolecular', np.float64),
                    ('cc', np.int32), ('divv', np.float64)#, ('aa', np.float64), ('bb', np.float64),
                    #('dd', np.float64)
                    , ('junk', np.float64)
                ])      #datatype for one particle

        self.ReadFile( filename )


    def ReadFile( self, filename ):
        """reads the entire file
        filename: the name of the file to read
        """

        with open(filename, 'rb') as sphFile:
            # creates a memory map of the out*.sph file
            with mmap.mmap(sphFile.fileno(), 0, prot=mmap.PROT_READ) as memorymap:
                # accounts for junk data at the beginning of the file
                offset = 4

                header_data = np.frombuffer(memorymap, dtype=self.__header_dtype, count=1, offset=offset).copy()

                header = {}

                for name in self.__header_dtype.names:
                    header[name] = header_data[name][0]

                particles_data = np.frombuffer(memorymap, dtype=self.__particle_dtype, count=self.__header['ntot'], offset=offset + np.dtype(self.__header_dtype).itemsize).copy()

                particles = {}

                for name in self.__particle_dtype.names:
                    particles[name] = particles_data[name]

        self.__data = cData( header, particles )


    def GetData( self ):
        return self.__data
