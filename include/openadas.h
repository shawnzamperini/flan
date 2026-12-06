/**
* @file openadas.h
* @brief Header file for openadas.cpp
*/
#pragma once

#include <string>
#include <vector>

#include "background.h"
#include "openadas_device.h"
#include "pcg32.h"
#include "slots.h"
#include "vectors.h"


namespace OpenADAS
{

	/**
	* Class to read and store the ionization and recombination rate
	* coefficients from OpenADAS.
	*/
	class OpenADAS
	{
	private:
		int m_atomic_number {};
		int m_ndens {};
		int m_ntemp {};
		int m_charge_low {};
		int m_charge_high {};
		std::vector<double> m_te {};
		std::vector<double> m_ne {};
		Vectors::Vector3D<double> m_rates {};
		std::string m_path {};

	public:
		
		OpenADAS();

		OpenADAS(const std::string_view openadas_root, const int openadas_year, 
			const int imp_atom_num, const std::string_view rate_type);
		
		std::string get_openadas_path(const std::string_view openadas_root, 
			const int openadas_year, const int imp_atom_num, 
			const std::string_view rate_type);

		void read_rate_coefficients(std::ifstream& openadas_stream);

		std::tuple<double, double, double, int, int> 
			get_bilinear_interp_vals(const std::vector<double>& vec, 
			double value) const;

		double get_rate_coeff(const int charge, double ne, double te) const;

		int atomic_number() const;

		/// The file the rates were read from ("" if none)
		const std::string& path() const;

		/// The table's electron temperatures (eV)
		const std::vector<double>& te() const;

		/// The table's electron densities (m^-3)
		const std::vector<double>& ne() const;


		// Create a device-side struct with the OpenADAS data. Defined in
		// src/cuda/openadas.cu
		OpenADASDevice to_device(int device_id);
	};


	void ioniz_recomb(Slots::Slots& slots, 
		const Background::Background& bkg, const OpenADAS& oa_ioniz, 
		const OpenADAS& oa_recomb, const double dt, 
		int& ioniz_warnings, int& recomb_warnings, std::vector<pcg32>& rngs,
		int max_charge = -1);

	/// Rates at or below this (m^3/s) are taken as zero. OpenADAS files
	/// floor negligible rates at 1e-74 cm^3/s (1e-80 m^3/s); this is well
	/// above the floor and far below any rate that matters.
	inline constexpr double negligible_rate {1e-70};

	std::vector<double> coronal_fractions(const OpenADAS& scd,
		const OpenADAS& acd, double ne, double te);

	// Free memory of device-side OpenADAS struct
	void free_oa(OpenADASDevice& oa_d, int device_id);
}
