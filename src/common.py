"""this file is reserved for common math functions and functions"""
G_CGS = 6.67430e-8  # the gravitational constant in CGS units
PC_TO_SR = 4.44e7   # conversion of pc to solar radii


def Sq( x ):
    """computes the square of x"""

    return x * x


def Cube( x ):
    """computes the cube of x"""

    return Sq( x ) * x
