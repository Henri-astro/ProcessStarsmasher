//this file contains the cuda Kernel that can determine which particle is bound to the BH or the star and which is not
#include <math_constants.h>


#define SQ( x ) ((x) * (x))
#define CUBE( x ) ((x) * (x) * (x))


#define GCMASS 4.2e6            // the mass of Sgtr A* [Msun]
#define INVGCMASS 2.38e-7       // the inverse mass of Sgtr A* [1/Msun]
#define THREEINVGCMASS 7.14e-7  // the inverse mass of Sgtr A* times 3 [1/Msun]

#define COLNR 7                 // the number of columns


// computes the distance between to particles
// Part1: the pointer to the x-coordinate of Part1
// Part2: the pointer to the x-coordinate of Part2
// returns distance
__device__ float ComputeDistance( float* Part1, float* Part2, int sizeColumn )
{
    return sqrtf( SQ( Part1[0] - Part2[0] ) + SQ( Part1[sizeColumn] - Part2[sizeColumn] ) + SQ( Part1[2 * sizeColumn] - Part2[2 * sizeColumn] ) );
}


// computes the hill radius based on the given masses and radii
// distance: the distance between the object and the galCentr [Rsun]
// objectmass: the mass of the object for which the Hill radius is to be computed [Msun]
// returns the Hill radius of the object [Rsun]
__device__ float ComputeHillRadius( float distance, float objectmass )
{
    return distance * pow( objectmass * THREEINVGCMASS, 0.33333333333333 );
}


// computes the Jacobi constant of a single particle
// GalCentreDist: the distance to the Galactic centre [Rsun]
// ObjMass: the mass of the bound object [Msun]
// ObjCoords: the coordinates of the bound object [x[Rsun],y[Rsun],z[Rsun]]
// partMass: the mass of the particle [Msun]
// partCoords: the coordinates of the particle [x[Rsun],y[Rsun],z[Rsun]]
__device__ float ComputeJacobiConstant( float GalCentreDist, float ObjMass, float* ObjCoords, float* ObjVelo, float partMass, float* partCoords, float* partVelo, int sizeColumn )
{
    float totMass = GCMASS + ObjMass;
    float InvTotMass = 1.0 / totMass;

    // since we are using a co-rotating coordinate system, we assume that the BH is on the positive x-axis and 0 is the COM of BH and galactic Centre
    float Part_Xrotframe = GalCentreDist * GCMASS * InvTotMass;                                       //position of particles in co-rotating coordinate system

    float SqdistPartCOMYZ = SQ( partCoords[sizeColumn] - ObjCoords[sizeColumn] ) + SQ( partCoords[2 * sizeColumn] - ObjCoords[2 * sizeColumn] );        //compute this once

    float distPartObj = sqrtf( SQ( partCoords[0] - ObjCoords[0] ) + SqdistPartCOMYZ );                      //distance between particle and object
    float distPartGC = sqrtf( SQ( partCoords[0] - ObjCoords[0] + GalCentreDist ) + SqdistPartCOMYZ );     //distance between particle and GC

    float SqVrotsys = SQ( ObjVelo[0] - partVelo[0] ) + SQ( ObjVelo[sizeColumn] - partVelo[sizeColumn] ) + SQ( ObjVelo[2 * sizeColumn] - partVelo[2 * sizeColumn] ); //the square distance of the particle relative to the object

    return ( SQ( partCoords[0] - ObjCoords[0] + Part_Xrotframe ) + SQ( partCoords[sizeColumn] - ObjCoords[sizeColumn] )) / SQ( GalCentreDist ) + GalCentreDist * InvTotMass * ( 2.0 * ( GCMASS / distPartGC + ObjMass / distPartObj ) - SqVrotsys );
}


// the kernel to compute which particle is going to end up bound to which object
// data: the particle data to work on
// output: the mask to use to determine which particle belongs to BH/star
// sizeColumn: the size of the columns
// StarPos: the index at which the star is located
// BHPos: the index at which the BH data is located
// StarMass: the mass of the star
// BHMass: the mass of the BH
// GCDist: the distance to the galactic centre
// BHInStar: true if the BH has sunk into the star
extern "C"
__global__ void ComputeBoundParticles( float* data, int* output, int sizeColumn, int StarPos, int BHPos, float* StarMass, float* BHMass, float* GCDist, bool* BHInStar )
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if( i >= sizeColumn )
    {
        return;
    }

    if( i == BHPos )
    {
        output[i] = 1;
        return;
    }

    //check if the particle is inside the BH BHHillRad
    float BHHillRad = ComputeHillRadius( *GCDist, *BHMass );

    float distBH = 0.0;//ComputeDistance( data + i, data + BHPos, sizeColumn );

    float CJBH = 0.0;

    if( distBH > BHHillRad )
    {
        output[i] = 3;
    }
    else
    {
        float muBH = *BHMass / ( *BHMass + GCMASS );
        float CJ_LBH = 3.0 + pow( 3.0, 4.0/3.0 ) * pow( muBH, 2.0/3.0 ) - 10.0 / 3.0 * muBH;

        CJBH = ComputeJacobiConstant( *GCDist, *BHMass, data + BHPos, data + BHPos + 3 * sizeColumn, data[ i + 6 * sizeColumn ], data + i, data + i + 3 * sizeColumn, sizeColumn );

        if( CJBH > CJ_LBH )
        {
            output[i] = 1;

            if( StarPos == i )
            {
                *BHInStar = true;
            }
        }
        else
        {
            output[i] = 3;
        }
    }

    if( *BHInStar )
    {
        if( output[i] == 3 )
        {
            output[i] = 2;
        }
    }
    else
    {
        if( StarPos == i )
        {
            output[i] = 0;
            return;
        }

        float StarHillRad = ComputeHillRadius( *GCDist, *StarMass );
        float distStar = ComputeDistance( data + i, data + StarPos, sizeColumn );

        if( distStar > StarHillRad )
        {
            if( output[i] == 3 )
            {
                output[i] = 2;
            }

            return;
        }

        float muStar = *StarMass / ( *StarMass + GCMASS );
        float CJ_LStar = 3 + pow( 3.0, 4.0/3.0 ) * pow( muStar, 2.0/3.0 ) - 10.0 / 3.0 * muStar;

        float CJStar = ComputeJacobiConstant( *GCDist, *StarMass, data + StarPos, data + StarPos + 3 * sizeColumn, data[ i + 6 * sizeColumn ], data + i, data + i + 3 * sizeColumn, sizeColumn );

        if( CJStar < CJ_LStar )
        {
            if( output[i] == 3 )
            {
                output[i] = 2;
            }

            return;
        }
        else
        {
            if( output[i] == 3 || CJStar > CJBH )
            {
                output[i] = 0;
            }
        }
    }
}


// kernel to reduce the final mass and compute the new stellar and BH mass
// data: the particle data to work on
// output: the mask to use to determine which particle belongs to BH/star
// sizeColumn: the size of the columns
// StarMass: the mass of the star
// BHMass: the mass of the BH
extern "C"
__global__ void Reduce( float* data, int* output, int sizeColumn, float* StarMass, float* BHMass )
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    float localStarmass = 0.0;
    float localBHmass = 0.0;

    if( i < sizeColumn )
    {
        localStarmass = (output[i] == 0) ? data[i + 6 * sizeColumn] : 0;
        localBHmass = (output[i] == 1) ? data[i + 6 * sizeColumn] : 0;
    }

    __shared__ float sdataStar[256];
    __shared__ float sdataBH[256];

    sdataStar[threadIdx.x] = localStarmass;
    sdataBH[threadIdx.x] = localBHmass;

    __syncthreads();

    for(int stride = blockDim.x/2; stride > 0; stride >>= 1)
    {
        if(threadIdx.x < stride)
        {
            sdataStar[threadIdx.x] += sdataStar[threadIdx.x + stride];
            sdataBH[threadIdx.x] += sdataBH[threadIdx.x + stride];
        }

        __syncthreads();
    }

    if(threadIdx.x == 0)
    {
        atomicAdd(StarMass, sdataStar[0]);
        atomicAdd(BHMass, sdataBH[0]);
    }
}


extern "C"
__global__ void ResetMasses( float* StarMass, float* BHMass )
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if( 0 == i )
    {
        *StarMass = 0.0;
        *BHMass = 0.0;
    }
}
