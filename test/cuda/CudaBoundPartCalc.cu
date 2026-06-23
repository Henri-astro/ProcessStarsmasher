// to use this file, pycuda has to combine it with the right src file

// a function to test the device function ComputeJacobiConstant
__global__ void TestComputeJacobiConstants( float GalCentreDist, float* data, float* JakConst, int sizeColumn, int ObjPos )
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;

    if( i == ObjPos )
        return;

    float ObjMass = *(data + 6 * sizeColumn + ObjPos);
    float* ObjCoords = data + ObjPos;
    float* ObjVelo = data + 3 * sizeColumn + ObjPos;

    float partMass = *(data + 6 * sizeColumn + i);
    float* partCoords = data + i;
    float* partVelo = data + 3 * sizeColumn + i;

    JakConst[i] = ComputeJacobiConstant( GalCentreDist, ObjMass, ObjCoords, ObjVelo, partMass, partCoords, partVelo, sizeColumn );
}
