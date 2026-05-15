#include <math_constants.h>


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


// computes the result for the projected Wendland Kernel
// dist: the distance to the point
// h: the particles smoothing length
// returns the result of the kernel
__device__ float ProjWendlandKernel( float dist, float h, float* LookupTable, float ElementDist )
{
    float factor = 495.0 / ( 256.0 * CUDART_PI * SQ( h ) );
    float q = dist / h;

    if( q < 2.0 )
    {
        return factor * LookupTable[ int( q / ElementDist + 0.5 ) ];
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
// WendLookupTable: the location at which the lookup table for the projected Wendland Kernel is stored
// ElementDist: the spacial distance between two elements in the lookup table
extern "C"
__global__ void compute_proj_density_xy( float* data, int data_size, float* output, int output_size, float *bounds, int bound_size, int res, float* WendLookupTable, float ElementDist )
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    int lenColumn = data_size / 4;

    float XCoord = data[i];
    float YCoord = data[lenColumn + i];

    int XPos = int(( XCoord - bounds[0] ) * res + 0.5);
    int YPos = int(( YCoord - bounds[2] ) * res + 0.5);

    float ValDist = 2.0 * data[ 3 * lenColumn + i ];   // the distance from the point that is affected by the sph particle
    int DistPx = int( ValDist * res + 1 );

    int numPixX = int( res * ( bounds[1] - bounds[0] ));
    int numPixY = int( res * ( bounds[3] - bounds[2] ));

    int StartPosX = XPos - DistPx;
    int EndPosX = XPos + DistPx + 1;

    if( 0 > StartPosX )
        StartPosX = 0;

    if( EndPosX > numPixX )
        EndPosX = numPixX;

    for( int nX = StartPosX; nX < EndPosX; ++nX )
    {
        int StartPosY = YPos - sqrtf( SQ( DistPx ) - SQ( nX - XPos ) );
        int EndPosY = YPos + sqrtf( SQ( DistPx ) - SQ( nX - XPos ) ) + 1;

        if( 0 > StartPosY )
            StartPosY = 0;

        if( EndPosY > numPixY )
            EndPosY = numPixY;

        for( int nY = StartPosY; nY < EndPosY; ++nY )
        {
            float distSq = float( SQ( nX - XPos ) + SQ( nY - YPos )) / SQ( res );
            float LineDens = data[2* lenColumn + i] * ProjWendlandKernel( sqrtf( distSq ), data[ 3 * lenColumn + i ], WendLookupTable, ElementDist );
            atomicAdd( output + ( nX * numPixY + nY ), LineDens );
        }
    }
}
