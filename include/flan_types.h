/**
* @brief Floating point type used in most of the simulation.
*
* This determines the precision used in the vectors within Background and
* Statistics classes. This is just to reduce memory overhead, since a
* Statistics object is copied for each thread, so the memory can balloon 
* quickly. Only double and float are valid, but others could be added if
* there is a good reason.
*/
//using BkgFPType = float;

// Double. The GPU copies its fields from these vectors and sets its own
// working precision, GpuReal (gpu_real.h); a float BkgFPType hasn't been
// tried with CUDA.
using BkgFPType = double;

// CUDA cannot handle STL types, so we make sure it doesn't try to compile
// them in when they sneak in through other compilation units.
#ifndef __CUDACC__

#ifndef FLAN_TYPES_H
#define FLAN_TYPES_H
/**
* @file flan_types.h
*
* @brief Contains aliases for some of the messier types used in Flan.
*/

#include <functional>
#include <map>
#include <string>
#include <tuple>
#include <variant>

#include "mpi.h"


/**
* @brief Alias for function pointer to mapc2p function.
*
* Alias for a function pointer that returns a tuple of three doubles and 
* accepts three doubles as input. Mainly used for mapc2p.
*/
using Mapc2p_ptr = std::function<std::tuple<double, double, double>
	(double, double, double)>;

/**
* @brief Alias for input options map
*
* Define type alias for input option map. Options are either an int, double
* or string. This is essentially a python dictionary if you are familiar with
* those. 
*/
using Inputs = std::map<std::string, std::variant<int, double, std::string, 
	Mapc2p_ptr>>;


// Templates to make sure the correct MPI type is select when we need to base
// it on BkgFPType. Can have it return the correct type by calling
// mpi_type<BkgFPType>::type 
template <typename T> struct mpi_type;
template <> struct mpi_type<int>  { static constexpr MPI_Datatype type = MPI_INT; };
template <> struct mpi_type<float>  { static constexpr MPI_Datatype type = MPI_FLOAT; };
template <> struct mpi_type<double> { static constexpr MPI_Datatype type = MPI_DOUBLE; };


#endif  // FLAN_TYPES_H
#endif  // __CUDACC__
