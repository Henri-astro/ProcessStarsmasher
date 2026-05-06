import numpy as np
import pycuda.driver as cuda
import pycuda.autoinit
from pycuda.compiler import SourceModule


location_WendKernelVals = "resources/projWendlandKernel.txt"


class cCudaCalculator():
    """does all the calculations that are to be moved to the gpu"""

    def __init__( self, bounds, res, z_res ):
        """constructor
        bounds: the boundaries to be used for future calculations [[minX,maxX],[minY,maxY],[minZ,maxZ]]
        res: the desired resolution [px/Rsun]"""

        # set the boundaries
        self.__bounds = np.stack( bounds, axis = 0 ).astype(np.float32)
        self.__bound_size = self.__bounds.nbytes
        self.__d_bounds = cuda.mem_alloc( self.__bound_size )
        cuda.memcpy_htod(self.__d_bounds, self.__bounds)

        self.__res = res
        self.__z_res = z_res

        self.__outputsize = np.int32( res * ( self.__bounds[0][1] - self.__bounds[0][0] )) * np.int32( res * ( self.__bounds[1][1] - self.__bounds[1][0] ))

        # create the cuda module
        with open("src/cuda/kernel.cu", "r") as f:
            kernel_code = f.read()

        self.__mod = SourceModule(kernel_code)

        #load the data for the projected Wendland Kernel
        WendlandFile = open( location_WendKernelVals, "r" )

        q = []          # the q value given in the file
        KernelVal = []  # the value for the projected kernel given in the file

        while line := WendlandFile.readline():
            vals = line.split()
            q.append( np.float32( vals[0] ) )
            KernelVal.append( np.float32( vals[1] ) )

        WendlandFile.close()

        KernelVal = np.stack( KernelVal, axis = 0 ).astype(np.float32)

        self.__d_WendlandVals = cuda.mem_alloc( KernelVal.nbytes )
        cuda.memcpy_htod(self.__d_WendlandVals, KernelVal)

        self.__WendKernelStepSize = np.float32( q[1] - q[0] )


    def CalcProjectedDensity( self, data ):
        """computes the values for the projected density in x-y
        data: the data structure"""

        # prepare data for the gpu
        particleData = data.GetParticles()

        gpu_data = np.stack([particleData["x"], particleData["y"], particleData["z"], particleData["am"], particleData["hp"]], axis=0).astype(np.float32)

        d_data = cuda.mem_alloc(gpu_data.nbytes)
        cuda.memcpy_htod(d_data, gpu_data)

        output = np.zeros( self.__outputsize, dtype=np.float32 )

        d_output = cuda.mem_alloc( output.nbytes )

        # load the cuda kernel
        compute_kernel = self.__mod.get_function("compute_proj_density_xy")

        # start cuda kernel
        threads = int( 256 )
        blocks = int(( self.__outputsize + threads - 1) / threads )

        compute_kernel( d_data, np.int32( len( gpu_data ) * len( gpu_data[0] ) ), d_output, self.__outputsize, self.__d_bounds, np.int32( 6 ), np.int32( self.__res ), self.__d_WendlandVals, self.__WendKernelStepSize, block=(threads, 1, 1), grid=(blocks, 1) )

        #read output data
        cuda.memcpy_dtoh(output, d_output)

        numPixX = int( self.__res * ( self.__bounds[0][1] - self.__bounds[0][0] ))
        numPixY = int( self.__res * ( self.__bounds[1][1] - self.__bounds[1][0] ))

        output2Dim = []

        for nLine in range( numPixY ):
            output2Dim.append( [] )
            for nRow in range( numPixX ):
                output2Dim[-1].append( output[ nRow * numPixY + nLine ] )

        data.SetDensMap( output2Dim )

        del d_data # prevent clogging up the gpu
        del d_output
