#pragma once

/**
* @file  pcg32.h
*
* @brief PCG32 random number generator that can be used in CPU and GPU code.
*
* PCG32 (the XSH RR variant of M. E. O'Neill's PCG family) has 64 bits of
* state and returns 32-bit numbers. It's small, fast and doesn't use the
* standard library, so the same generator works on both the host and the
* device. On the CPU there is one generator per OpenMP thread, and on the
* GPU one per slot (see init_rngs.cu). Generators with the same seed but
* different seq values (streams) give independent sequences.
*/
#include <cmath>
#include <cstdint>

#include "constants.h"
#include "gpu_real.h"

// If using nvcc define this so that this struct can be used in CPU and GPU
// code
#ifdef __CUDACC__
#define HD __host__ __device__
#else
#define HD
#endif

// I just had AI give me this, very straightforward RNG that is STL-free and
// thus can be used in CUDA
/**
* PCG32 random number generator, usable on the host and the device.
*/
struct pcg32 
{
    uint64_t state;	///< Internal state, advanced on every call
    uint64_t inc;	///< Stream increment, always odd. Set from seq.

	bool has_spare {false};	///< True if spare holds an unused normal value
	double spare {};		///< Second value from the last Box-Muller
							///< transform, returned by the next normal call
	bool has_spare_f {false};	///< True if spare_f holds an unused value
	float spare_f {};		///< The same for normal_float, kept apart so
							///< it isn't converted to and from double

	/**
	* Creates a generator from a seed and a stream number.
	*
	* @param seed Starting seed.
	* @param seq Stream number. Generators with different seq values give
	*        independent sequences, even with the same seed.
	*/
	HD
    pcg32(uint64_t seed, uint64_t seq) {
        state = 0;
        inc = (seq << 1u) | 1u;
        next_uint();
        state += seed;
        next_uint();
    }

	/**
	* Returns the next random 32-bit unsigned integer.
	*
	* @return Uniformly distributed value in [0, 2^32 - 1].
	*/
	HD
    uint32_t next_uint() {
        uint64_t oldstate = state;
        state = oldstate * 6364136223846793005ULL + inc;
        uint32_t xorshifted = static_cast<uint32_t>(((oldstate >> 18u) ^ oldstate) >> 27u);
        uint32_t rot = static_cast<uint32_t>(oldstate >> 59u);
        return (xorshifted >> rot) | (xorshifted << ((-rot) & 31));
    }

	/**
	* Returns the next random double in [0, 1).
	*
	* Uses two calls to next_uint to fill all 53 bits of a double's
	* mantissa, so the result is a multiple of 2^-53 (about 1e-16). With
	* fewer bits, comparisons like r < p would be wrong for small p, since
	* every p smaller than the spacing would act the same.
	*
	* @return Uniformly distributed value in [0, 1).
	*/
	HD
    double next_double() {
        // Top 27 bits of one number and top 26 bits of the next, combined
        // into a 53-bit integer and scaled by 2^-53
        const uint64_t hi = next_uint() >> 5;
        const uint64_t lo = next_uint() >> 6;
        return (hi * 67108864.0 + lo) * (1.0 / 9007199254740992.0);
    }

	/**
	* Returns the next random float in [0, 1).
	*
	* The top 24 bits of one next_uint, a float's whole mantissa, scaled by
	* 2^-24, so the result is a multiple of 2^-24 (about 6e-8). It takes
	* one draw where next_double takes two. Use it only where that spacing
	* doesn't matter: not for r < p with p that can be small (a
	* probability of 1e-6 would be off by up to 6%), where next_double is
	* needed. -log(r) is at most 16.6 (r > 0) or infinite (r = 0).
	*
	* @return Uniformly distributed value in [0, 1).
	*/
	HD
	float next_float() {
		return static_cast<float>(next_uint() >> 8) * (1.0f / 16777216.0f);
	}

	/**
	* Returns a normally distributed random number.
	*
	* Uses the Box-Muller transform, which makes two independent normal
	* values from two uniform ones. The second is cached in spare and
	* returned by the next call, so only every other call draws new
	* uniform numbers. The cached value is in standard units, so the next
	* call can use a different mean and stddev.
	*
	* @param mean Mean of the distribution.
	* @param stddev Standard deviation of the distribution.
	* @return Random value from the normal distribution.
	*/
	HD
	double normal(double mean, double stddev)
	{
		// If spare random number was cached use it
		if (has_spare)
		{
			has_spare = false;
			return mean + stddev * spare;
		}

		// Box-Muller transform for two normally distributed random numbers.
		// u1 is kept above 0 so log(u1) is finite.
		double u1 = next_double();
		if (u1 < 1e-12) u1 = 1e-12;
		
		double u2 = next_double();

		double r = sqrt(-2.0 * log(u1));
		double theta = 2.0 * Constants::pi * u2;

		// Cache the second number
		spare = r * sin(theta);
		has_spare = true;

		return mean + stddev * (r * cos(theta));
	}

	/**
	* Returns a normally distributed random number, in float.
	*
	* The same Box-Muller transform as normal, with next_float's 24-bit
	* uniforms and the float math functions, for the GPU's float path. u1
	* is 1 - next_float, in (0, 1], so log(u1) is finite: the largest
	* radius is sqrt(2 * 24 log 2) = 5.8, a tail cut that 6e-8 of draws
	* would pass. Its spare is cached apart from normal's, in float: a
	* conversion to or from double is an FP64 instruction, which costs
	* tens of float ones on a consumer GPU. The two can still be mixed on
	* one generator; each then hands out its own pairs.
	*
	* @param mean Mean of the distribution.
	* @param stddev Standard deviation of the distribution.
	* @return Random value from the normal distribution.
	*/
	HD
	float normal_float(const float mean, const float stddev)
	{
		if (has_spare_f)
		{
			has_spare_f = false;
			return mean + stddev * spare_f;
		}
		const float u1 {1.0f - next_float()};
		const float u2 {next_float()};
		const float r {FlanMath::sqrt(-2.0f * FlanMath::log(u1))};
		const float theta {static_cast<float>(2.0 * Constants::pi) * u2};
		spare_f = r * FlanMath::sin(theta);
		has_spare_f = true;
		return mean + stddev * (r * FlanMath::cos(theta));
	}
};

/**
* A uniform random number in [0, 1) in the precision R: next_double for
* double, next_float for float. For code templated on its real type. Not
* for r < p with p that can be small in float (see next_float).
*
* @tparam R float or double.
* @param rng The generator.
* @return The number.
*/
template <typename R>
HD inline R uniform(pcg32& rng);

/// uniform for double: next_double
template <>
HD inline double uniform<double>(pcg32& rng) {return rng.next_double();}

/// uniform for float: next_float
template <>
HD inline float uniform<float>(pcg32& rng) {return rng.next_float();}

/**
* A standard normal random number in the precision R: normal(0, 1) for
* double, normal_float(0, 1) for float.
*
* @tparam R float or double.
* @param rng The generator.
* @return The number.
*/
template <typename R>
HD inline R std_normal(pcg32& rng);

/// std_normal for double: normal(0, 1)
template <>
HD inline double std_normal<double>(pcg32& rng) {return rng.normal(0.0, 1.0);}

/// std_normal for float: normal_float(0, 1)
template <>
HD inline float std_normal<float>(pcg32& rng)
	{return rng.normal_float(0.0f, 1.0f);}
