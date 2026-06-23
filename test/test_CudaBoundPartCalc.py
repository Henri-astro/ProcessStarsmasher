import numpy as np

from src.common import PC_TO_SR

import pycuda.driver as cuda
import pycuda.autoinit
from pycuda.compiler import SourceModule

import pytest


def Setup():
    """generates the cuda module"""

    # create the cuda module
    with open("src/cuda/BoundPartKernel.cu", "r") as f:
        kernel_code = f.read()

    return SourceModule( kernel_code )


def ReduceHelper( submasses, mask ):
    """a helper function that can take different test cases and run them
    submasses: the masses to be used
    mask: the mask to be used [[np.Int32]]"""

    mod = Setup()

    data = np.zeros( 7 * len( submasses ), dtype=np.float32 )

    for nIndex in range( len( submasses ) ):
        data[ nIndex + 6 * len( submasses ) ] = submasses[nIndex]

    d_data = cuda.mem_alloc(data.nbytes)
    cuda.memcpy_htod(d_data, data)

    d_mask = cuda.mem_alloc(mask.nbytes)
    cuda.memcpy_htod(d_mask, mask)

    # initialize the star and BH masses
    StarMass = np.zeros( 1, np.float32 )
    d_StarMass = cuda.mem_alloc( StarMass.nbytes )
    cuda.memcpy_htod( d_StarMass, StarMass )

    BHMass = np.zeros( 1, np.float32 )
    d_BHMass = cuda.mem_alloc( BHMass.nbytes )
    cuda.memcpy_htod( d_BHMass, BHMass )

    ReduceKernel = mod.get_function( "Reduce" )

    # start cuda kernel
    threads = int( 256 )
    blocks = int(( np.int32( len( submasses )) + threads - 1) / threads )

    ReduceKernel( d_data, d_mask, np.int32( len( submasses )), d_StarMass, d_BHMass, block=(threads, 1, 1), grid=(blocks, 1) )

    #read out the result
    cuda.memcpy_dtoh( BHMass, d_BHMass )
    cuda.memcpy_dtoh( StarMass, d_StarMass )

    expBHmass = sum(v for v, f in zip(submasses, mask) if f == 1)
    expStarmass = sum(v for v, f in zip(submasses, mask) if f == 0)

    assert BHMass[0] == pytest.approx( expBHmass )
    assert StarMass[0] == pytest.approx( expStarmass )

    d_data.free()
    d_mask.free()
    d_StarMass.free()
    d_BHMass.free()


def test_Reduce():
    """tests the reduce kernel"""

    # simple case
    submasses = [ 1.0, 2.0, 4.0 ]
    mask = np.ones( 3, np.int32 )

    ReduceHelper( submasses, mask )

    # multiple blocks
    submasses = [ np.float32( i ) for i in range( 1000 ) ]
    mask = np.ones( 1000, np.int32 )

    for nIndex in range( 300, 700 ):
        mask[nIndex] = 0

    for nIndex in range( 800, 900 ):
        mask[nIndex] = 2

    ReduceHelper( submasses, mask )


def test_ComputeBoundParticles():
    """tests that the particles are sorted into the correct bins"""

    return  #TODO: reactivate test later

    #create a simple system out of 1 BH and 1 star
    BHPos = 0
    StarPos = 1

    data = [[20.0,-20.0],[0.0,0.0],[0.0,0.0],[10.0,-10.0],[0.0,0.0],[0.0,0.0],[10.0,1.0]]
    data = np.stack(data, axis=0).astype(np.float32)

    d_data = cuda.mem_alloc(data.nbytes)
    cuda.memcpy_htod(d_data, data)

    output = np.zeros( len( data[0] ), dtype=np.int32 )
    d_output = cuda.mem_alloc( output.nbytes )
    cuda.memcpy_htod( d_output, output )

     # initialize the star and BH masses
    StarMass = np.full(1, data[6][StarPos], dtype=np.float32)
    d_StarMass = cuda.mem_alloc( StarMass.nbytes )
    cuda.memcpy_htod( d_StarMass, StarMass )

    BHMass = np.full(1, data[6][BHPos], dtype=np.float32)
    d_BHMass = cuda.mem_alloc( BHMass.nbytes )
    cuda.memcpy_htod( d_BHMass, BHMass )

    # additional parametres
    BHInStar = np.bool_( False )
    d_BHInStar = cuda.mem_alloc( BHInStar.nbytes )
    cuda.memcpy_htod( d_BHInStar, BHInStar )

    GCDist = np.float32(0.02 * PC_TO_SR)
    d_GCDist = cuda.mem_alloc( GCDist.nbytes )
    cuda.memcpy_htod( d_GCDist, GCDist )

    #run the actual test
    mod = Setup()

    compute_kernel = mod.get_function( "ComputeBoundParticles" )

    # start cuda kernel
    threads = int( 256 )
    blocks = int(( np.int32( len( data[0] )) + threads - 1) / threads )

    compute_kernel( d_data, d_output, np.int32( len( data[0] )), np.int32( StarPos ), np.int32( BHPos ), d_StarMass, d_BHMass, d_GCDist, d_BHInStar, block=(threads, 1, 1), grid=(blocks, 1) )

    cuda.memcpy_dtoh( output, d_output )

    assert 1 == output[0]
    assert 0 == output[1]


def test_ComputeJacobiConstant():
    """tests the function that computes the Jacobi constant"""

    # read in the code
    with open("src/cuda/BoundPartKernel.cu", "r") as f:
        src_code = f.read()

    with open("test/cuda/CudaBoundPartCalc.cu", "r") as f:
        test_code = f.read()

    code = src_code + test_code

    mod = SourceModule( code )

    # prepare the data
    data = [[0.0,1.0],\
            [0.0,0.0],\
            [0.0,0.0],\
            [0.0,0.0],\
            [0.0,0.0],\
            [0.0,0.0],\
            [8.0,0.1]]

    distGC = 4.2e6

    # move the data to the GPU
    gpu_data = np.stack(data, axis=0).astype(np.float32)

    d_data = cuda.mem_alloc(gpu_data.nbytes)
    cuda.memcpy_htod(d_data, gpu_data)

    output = np.zeros( len( gpu_data[0] ), dtype=np.float32 )
    d_output = cuda.mem_alloc( output.nbytes )

    #start the Kernel
    compute_kernel = mod.get_function( "TestComputeJacobiConstants" )

    threads = int( 256 )
    blocks = int(( np.int32( len( gpu_data[0] )) + threads - 1) / threads )

    compute_kernel( np.float32( 4.2e6 ), d_data, d_output, np.int32( len( gpu_data[0] )), np.int32( 0 ), block=(threads, 1, 1), grid=(blocks, 1) )

    #get the results and check
    cuda.memcpy_dtoh( output, d_output )

    print( output )

    assert 18.9999618 == pytest.approx( output[1] )
