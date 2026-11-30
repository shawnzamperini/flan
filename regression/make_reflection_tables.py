"""
Writes the synthetic W on W table for reg_reflection: a constant
reflection coefficient R0 and yield Y0 at every energy and angle, and every
stored reflected atom the same, leaving with the share S0 of the impact
energy at the cosine C0 from the normal, straight ahead (azimuth 0). Run it
in the directory reg_reflection runs in, before the constant variants:

	python make_reflection_tables.py

It writes refl_r05_y03.h5 (R0 = 0.5, Y0 = 0.3, S0 = 0.5, C0 = 0.8), in the
layout python/rustbca_yields.py --reflection writes and Flan reads. The
lowest energy is 1e-3 eV, so even slow neutrals are reflected and sputter
(both are 0 below a table's lowest energy).
"""

import argparse

import h5py
import numpy as np


R0 = 0.5	# reflection coefficient
Y0 = 0.3	# self-sputtering yield
S0 = 0.5	# reflected energy over the impact energy
C0 = 0.8	# cosine of the reflected atoms' angle from the normal
N_R = 4		# stored atoms per point (all the same)
TABLE = "refl_r05_y03.h5"


def write_table(path):
	"""
	Writes the constant W on W table with reflection.

	Inputs:
	 - path (str) : Output file.
	"""
	energy = np.array([1e-3, 1.0, 1e3, 1e6])
	angle = np.array([0.0, 30.0, 60.0, 89.0])
	shape = (len(energy), len(angle))
	atoms = np.zeros(shape + (N_R, 3), dtype=np.float32)
	atoms[..., 0] = S0
	atoms[..., 1] = C0
	atoms[..., 2] = 0.0
	with h5py.File(path, "w") as f:
		f["energy"] = energy
		f["angle"] = angle
		f["yield"] = np.full(shape, Y0)
		f["reflection"] = np.full(shape, R0)
		f["num_reflected"] = np.full(shape, N_R, dtype=np.int32)
		f["reflected"] = atoms
		f["projectile/Z"] = 74.0
		f["projectile/mass_amu"] = 183.84
		f["target/Z"] = 74.0
		f["target/mass_amu"] = 183.84
		f["target/Es"] = 8.79
		f.attrs["n_reflected"] = N_R
		f.attrs["command"] = "regression/make_reflection_tables.py"
		f.attrs["description"] = ("constant R_N {}, yield {}, reflected "
			"atoms at {} of the impact energy and cosine {} for "
			"reg_reflection".format(R0, Y0, S0, C0))


def main():
	parser = argparse.ArgumentParser(description=__doc__,
		formatter_class=argparse.RawDescriptionHelpFormatter)
	parser.parse_args()
	write_table(TABLE)
	print("Wrote {} (R0 = {}, Y0 = {}, share {}, cosine {})".format(TABLE,
		R0, Y0, S0, C0))


if __name__ == "__main__":
	main()
