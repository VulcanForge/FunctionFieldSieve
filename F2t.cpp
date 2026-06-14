#include "F2t.h"

uint64_t F2tProduct(uint64_t f, uint64_t g, uint_fast8_t degree_g)
{
    // The running product
    uint64_t product = 0;
    // A bitmask for distributing the multiplication over the monomials of g
    uint64_t mask = 1;

    for(uint_fast8_t i = 0; i <= degree_g; i++)
    {
        // Compute the product of a single monomial of g with all of f,
        // then add it to the running product.
        product ^= (f * (g & mask));
        mask <<= 1;
    }

    return product;
}

uint64_t F2tPow(uint64_t f, uint_fast8_t exponent, uint_fast8_t degree_f)
{
    // A standard binary exponentiation algorithm.

    uint64_t power = 1;
    uint64_t base = f;
    uint16_t degreeBase = degree_f;

    while(exponent > 0)
    {
        if(exponent & 1)
            power = F2tProduct(power, base, degreeBase);

        exponent /= 2;
        base = F2tProduct(base, base, degreeBase);
        degreeBase *= 2;
    }

    return power;
}