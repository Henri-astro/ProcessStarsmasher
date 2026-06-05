# a class to call the cuda kernel that determines the bound particles

from src.common import PC_TO_SR
import numpy as np

import pycuda.driver as cuda
import pycuda.autoinit
from pycuda.compiler import SourceModule


class cCudaBoundPartCalculator():
    """a class to compute the bound particles around star and BH"""


    def __init__( self, distancepc ):
        """the constructor
        distance: the distance to the GC [pc]"""

        self.__distance = np.float32( distancepc * PC_TO_SR )
        self.__d_distance = cuda.mem_alloc( self.__distance.nbytes )
        cuda.memcpy_htod(self.__d_distance, self.__distance)

        # create the cuda module
        with open("src/cuda/BoundPartKernel.cu", "r") as f:
            kernel_code = f.read()

        self.__mod = SourceModule(kernel_code)


    def CalcBoundMass( self, data ):
        """computes the mass bound as a star and to the BH
        data: the data to do the computation on"""

        # prepare data for the gpu
        particleData = data.GetParticles()

        gpu_data = np.stack([particleData["x"], particleData["y"], particleData["z"], particleData["vx"], particleData["vy"], particleData["vz"], particleData["am"]], axis=0).astype(np.float32)

        d_data = cuda.mem_alloc(gpu_data.nbytes)
        cuda.memcpy_htod(d_data, gpu_data)

        output = np.zeros( len( gpu_data[0] ), dtype=np.int32 )
        d_output = cuda.mem_alloc( output.nbytes )

        # initialize the star and BH masses
        StarMass = np.full(1, particleData["am"][data.GetStarPos()], dtype=np.float32)
        d_StarMass = cuda.mem_alloc( StarMass.nbytes )
        cuda.memcpy_htod( d_StarMass, StarMass )

        BHMass = np.full(1, particleData["am"][data.GetBHPos()], dtype=np.float32)
        d_BHMass = cuda.mem_alloc( BHMass.nbytes )
        cuda.memcpy_htod( d_BHMass, BHMass )

        # create a variable to tell whether or not the BH is inside the star
        BHInStar = np.bool_( False )
        d_BHInStar = cuda.mem_alloc( BHInStar.nbytes )
        cuda.memcpy_htod( d_BHInStar, BHInStar )

        # load the cuda kernel
        compute_kernel = self.__mod.get_function( "ComputeBoundParticles" )
        ReduceKernel = self.__mod.get_function( "Reduce" )
        ResetKernel = self.__mod.get_function( "ResetMasses" )

        # start cuda kernel
        threads = int( 256 )
        blocks = int(( np.int32( len( gpu_data[0] )) + threads - 1) / threads )

        StarMass_old = StarMass[0]
        BHMass_old = BHMass[0]

        for iteration in range( 100 ):

            compute_kernel( d_data, d_output, np.int32( len( gpu_data[0] )), np.int32( data.GetStarPos() ), np.int32( data.GetBHPos() ), d_StarMass, d_BHMass, self.__d_distance, d_BHInStar, block=(threads, 1, 1), grid=(blocks, 1) )

            ResetKernel( d_StarMass, d_BHMass, block=(1,1,1), grid=(1,1) )
            ReduceKernel( d_data, d_output, np.int32( len( gpu_data[0] )), d_StarMass, d_BHMass, block=(threads, 1, 1), grid=(blocks, 1) )

            cuda.memcpy_dtoh( StarMass, d_StarMass )
            cuda.memcpy_dtoh( BHMass, d_BHMass )

            if StarMass_old == StarMass[0] and BHMass_old == BHMass[0]:
                break

            StarMass_old = StarMass[0]
            BHMass_old = BHMass[0]

        print( StarMass )
        print( BHMass )
        print( iteration )

        cuda.memcpy_dtoh( output, d_output )

        return output
