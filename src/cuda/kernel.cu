#include <math_constants.h>
#include <math.h>


#define SQ( x ) ((x) * (x))
#define CUBE( x ) ((x) * (x) * (x))


// computes the result for the Wendland
// dist: the distance to the point
// h: the particles smoothing length
// returns the result of the kernel
__device__ float WendlandKernel( float dist, float h )
{
    float factor = 495.0 / ( 256.0 * CUDART_PI * CUBE( h ) );
    float q = dist / h;

    if( q < 2.0 )
    {
        return factor * SQ( CUBE( 1.0 - 0.5 * q )) * ( 1.0 + 3.0 * q + 35.0 / 12.0 * SQ( q ) );
    }
    else
    {
        return 0.0;
    }
}


// the main kernel function to compute the projected density
// data: a pointer to the input data
// data_size: the data size [bytes]
// output: the array for the output data
// output_size: the output size [bytes]
// bounds: the array that stores the boundaries
// bound_size: the size of the boundaries
// res: the desired resolution [px/R_sun]
extern "C"
__global__ void compute_proj_density_xy( float* data, int data_size, float* output, int output_size, float *bounds, int bound_size, int res, int z_res )
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    int numPixX = res * ( bounds[1] - bounds[0] );
    int numPixY = res * ( bounds[3] - bounds[2] );
    int numPixZ = z_res * ( bounds[5] - bounds[4] );

    int xPos = i / numPixY;
    int yPos = i % numPixY;

    if( xPos > numPixX )
        return;

    float distPoint = 1.0 / res;        // the distance between pixels [Rsun]
    float distPointZ = 1.0 / z_res;        // the distance between pixels [Rsun]

    int lenColumn = data_size / 5;

    float SumDensity = 0;               // the sum of all the densities along the z-axis

    for(int zPos = 0; zPos < numPixZ; zPos++)
    {
        float Coord[3] = { bounds[0] + xPos * distPoint, bounds[2] + yPos * distPoint, bounds[4] + zPos * distPointZ };

        for( int nPoint = 0; nPoint < lenColumn; nPoint++ )
        {
            //ignore points that are out of range
            if(( bounds[0] > data[nPoint] ) || ( bounds[1] < data[nPoint] ) || ( bounds[2] > data[lenColumn + nPoint] ) || ( bounds[3] < data[lenColumn + nPoint] ) )
                continue;

            //compute if the point is close enough to be considered
            float distSq = SQ( Coord[0] - data[nPoint] ) + SQ( Coord[1] - data[lenColumn + nPoint] ) + SQ( Coord[2] - data[2* lenColumn + nPoint] );

            if( distSq > 4.0 * data[ 4 * lenColumn + nPoint ] )
                continue;

            //compute the density at this point
            SumDensity += data[3* lenColumn + nPoint] * WendlandKernel( sqrt( distSq ), data[ 4 * lenColumn + nPoint ] );
        }
    }

    output[i] = SumDensity * distPointZ;
}
