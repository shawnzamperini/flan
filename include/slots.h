/**
* @file slots.h
* @brief Header file for slots.cpp.
*/

#pragma once

#include <vector>

#include "background.h"
#include "lifetimes.h"
#include "options.h"
#include "pcg32.h"
#include "slots_device.h"


// Declared in sputtering.h, which isn't included here to keep this header
// light
namespace Sputtering {class Source;}

namespace Slots
{

	// Structure to hold initialized particle
	struct ParticleInit {
		double t, x, y, z;
		double vx, vy, vz;
		double vX, vY, vZ;
		double weight;
		int zone, tidx, xidx, yidx, zidx, q, state;
	};

	/**
	*   t: Time of the particle
	*   x,y,z: Coordinates of the particle in computational space
	*   X,Y,Z: Coordinates of the particle in Cartesian space
	*   vX,vY,vZ: Velocity components of the particle in Cartesian space
	*   weight: The Monte Carlo weight of the particle
	*   prompt_by: Particle time up to which a return to the wall is
	*     prompt, one singly charged gyroperiod after it first ionized
	*     (-1 until then; host only)
	*   generation: How many times the particle has been self-sputtered
	*     (0 for an atom from the source; host only)
	*   reflections: How many times the particle has been reflected off
	*     the wall
	*   q: Current charge of the particle
	*   Z: Atomic number
	*   mass: The mass of the particle (kg)
	*/
    class Slots
    {
    private:
        int m_N;
		// 0 until set_Z and set_mass are called. A forgotten set_mass then
		// gives NaN in the push and collisions every time, instead of
		// results that depend on whatever memory the object got.
		int m_Z {};
		double m_mass {};

        std::vector<double> m_pt;  // particle time
        std::vector<double> m_t;
        std::vector<double> m_x;
        std::vector<double> m_y;
        std::vector<double> m_z;
        std::vector<double> m_vx;
        std::vector<double> m_vy;
        std::vector<double> m_vz;
        std::vector<double> m_vX;
        std::vector<double> m_vY;
        std::vector<double> m_vZ;

        std::vector<int> m_iters;
        std::vector<int> m_zone;  // see zone()
        std::vector<int> m_tidx;
        std::vector<int> m_xidx;
        std::vector<int> m_yidx;
        std::vector<int> m_zidx;

        std::vector<double> m_weight;
        std::vector<double> m_prompt_by;  // host only, see prompt_by()
        std::vector<int> m_generation;  // host only, see generation()
        std::vector<int> m_reflections;  // see reflections()
        std::vector<int> m_q;
        std::vector<int> m_state;

    public:
        // Constructor / Destructor
        explicit Slots(int N);
        ~Slots();

        // Accessors
        int N() const noexcept;
        int Z() const noexcept;
		double mass() const noexcept;
        const std::vector<double>& pt() const noexcept;
        const std::vector<double>& t() const noexcept;
        const std::vector<double>& x() const noexcept;
        const std::vector<double>& y() const noexcept;
        const std::vector<double>& z() const noexcept;
        const std::vector<double>& vx() const noexcept;
        const std::vector<double>& vy() const noexcept;
        const std::vector<double>& vz() const noexcept;
        const std::vector<double>& vX() const noexcept;
        const std::vector<double>& vY() const noexcept;
        const std::vector<double>& vZ() const noexcept;
        const std::vector<int>& iters() const noexcept;
        const std::vector<int>& zone() const noexcept;
        const std::vector<int>& tidx() const noexcept;
        const std::vector<int>& xidx() const noexcept;
        const std::vector<int>& yidx() const noexcept;
        const std::vector<int>& zidx() const noexcept;
        const std::vector<double>& weight() const noexcept;
        const std::vector<double>& prompt_by() const noexcept;
        const std::vector<int>& generation() const noexcept;
        const std::vector<int>& reflections() const noexcept;
        const std::vector<int>& q() const noexcept;
        const std::vector<int>& state() const noexcept;

		// Assume all particles share the same mass and atomic number
		void set_mass(double mass);
		void set_Z(int Z);

        // Element-level setters
        void set_pt(int i, double val);
        void set_t(int i, double val);
        void set_x(int i, double val);
        void set_y(int i, double val);
        void set_z(int i, double val);
        void set_vx(int i, double val);
        void set_vy(int i, double val);
        void set_vz(int i, double val);
        void set_vX(int i, double val);
        void set_vY(int i, double val);
        void set_vZ(int i, double val);
        void set_iters(int i, int val);
        void set_zone(int i, int val);
        void set_tidx(int i, int val);
        void set_xidx(int i, int val);
        void set_yidx(int i, int val);
        void set_zidx(int i, int val);
        void set_weight(int i, double val);
        void set_prompt_by(int i, double val);
        void set_generation(int i, int val);
        void set_reflections(int i, int val);
        void set_q(int i, int val);
        void set_state(int i, int val);

        // GPU transfer
        SlotsDevice to_device(int device_id = 0);
        Slots to_host(const SlotsDevice& slots_d);
    };

	// GPU cleanup
	void free_slots(SlotsDevice& slots_d, int device_id = 0);

	// Replace dead particles with alive ones
	void fill_slots_cpu(Slots& slots, int& rem_parts, int& alive_slots,
		const Background::Background& bkg, const Options::Options& opts,
		std::vector<pcg32>& rngs,
		const Sputtering::Source* source = nullptr,
		const Lifetimes::Binning* bins = nullptr,
		Lifetimes::Tally* tally = nullptr);

	// The particles' ages, for the progress estimate
	double scan_ages_cpu(Slots& slots, const Lifetimes::Binning& bins,
		Lifetimes::Tally& tally);

	// The same on the GPU (cuda/slots.cu)
	void enable_lifetimes_gpu(SlotsDevice& slots_d,
		const Lifetimes::Binning& bins);
	double scan_ages_gpu(SlotsDevice& slots_d, Lifetimes::Tally& tally);
}

