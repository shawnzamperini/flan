# Python interface to Gkeyll data via Postgkeyll. The high-level
# role of this script is to load the data using the well-maintained
# pgkyl package and then output in a format that is easily read
# in by Flan to do its calculations.
import postgkyl as pgkyl
import argparse
import os
import sys
import numpy as np


def fail(message):
	"""
	Print an error and exit with a nonzero status, so Flan stops the run
	instead of going on without the data.

	Parameters
	----------
	message : str
		What went wrong.
	"""
	print("read_gkyl.py: " + message, file=sys.stderr)
	sys.exit(1)


# Parameters that are time-independent
time_independent_data = ["jacobian", "metric_coeff00", "metric_coeff01", 
	"metric_coeff02", "metric_coeff11", "metric_coeff12", "metric_coeff22", 
	"tangent_basis_Xx", "tangent_basis_Yx", "tangent_basis_Zx", 
	"tangent_basis_Xy", "tangent_basis_Yy", "tangent_basis_Zy", 
	"tangent_basis_Xz", "tangent_basis_Yz", "tangent_basis_Zz", 
	"reciprocal_basis_xX", "reciprocal_basis_xY", "reciprocal_basis_xZ",
	"reciprocal_basis_yX", "reciprocal_basis_yY", "reciprocal_basis_yZ",
	"reciprocal_basis_zX", "reciprocal_basis_zY", "reciprocal_basis_zZ"]

# Data for one species, whose files have the species name in them
species_data = ["density", "temperature", "par_flow", "vperp_sq", "vpar_sq",
	"m3par", "m3perp"]

def load_binary_wrapper(args):
	"""
	Wrapper for loading binary (.gkyl) data with postgkyl

	Parameters
	----------
	args : Whatever parser.parse_args() return
		Contains all the arguments passed when calling read_gkyl.py

	Returns
	-------
	times : list
		List of all the times loaded

	grid : array
		3D (x,y,z) array of the grid coordinates

	values : array
		4D (t,x,y,z) array of the values loaded

	"""
	time = None
	grid = None
	value = None

	# Get the name of file containing our data (data_dname), what component
	# in the file it's stored in (comp) and what it needs to be scaled by,
	# if at all (value_scale).
	data_dname, comp, value_scale = load_binary_params(args)

	# Go through one frame at a time, appending data as we go
	times = []
	values = []
	for frame in range(args.gkyl_frame_start, args.gkyl_frame_end + 1):

		# Assemble path
		path = load_binary_path(args, data_dname, frame)

		# Load data from .gkyl file
		time, grid, value = load_binary(path, args, comp, value_scale)

		# When loading temperature and the data is stored as BiMaxwellian, 
		# the data in value is actually T_par. An additional call is needed to 
		# get perpendicular temperature. Then T = (Tpar + 2Tperp) / 3.
		if (args.gkyl_data_type == "temperature" and 
			args.gkyl_moment_file_type == "bimaxwellian"):

			time, grid, value_perp = load_binary(path, args, 3, value_scale)
			value = (value + 2.0 * value_perp) / 3.0

		# Append. Don't need to do grid since it's the same every time. That
		# means grid just gets overwritten each loop, but whaddya gonna do
		# about it!
		times.append(time)
		values.append(value)

		# Some parameters don't have value for each frame, like the geometry
		# things, so we only need to do once and then we can break.
		if (args.gkyl_data_type in time_independent_data): break

	return times, grid, values

def load_binary_params(args):
	"""
	Get the parameters needed to correctly load data from binary (.gkyl) file.

	Parameters
	----------
	args : Whatever parser.parse_args() return
		Contains all the arguments passed when calling read_gkyl.py

	Returns
	-------
	data_dname : str
		The str used in constructing the path to the needed .gkyl file

	comp : int
		The component to load from the Gkeyll file (often 0)

	value_scale : float
		Multiplicative scale factor to convert loaded data to different
		units. Mainly used to convert the thermal velocity (vT^2) to eV for
		temperature.
	"""

	data_dname = "null"
	comp = 0
	value_scale = 1.0

	# Density, temperature and parallel flow depend on how the moments were 
	# output from Gkeyll. In all these, the thermal velocity is stored so one 
	# needs to calculate the temperature (via the scale parameter). The options 
	# are:
	#   - M0M1M2: M0 = density, prim_moms = (?, vT^2, ?)
	#   - Maxwellian: (n, upar, vT^2)
	#   - BiMaxwellian: (n, upar, vT^2_par, vT^2_perp)
	# BiMaxwellian means we need to load twice, once for the parallel and
	# another for the perpendicular temperatures, 
	# then T = (Tpar + 2Tperp) / 3.
	if (args.gkyl_data_type == "temperature"):
		if (args.gkyl_moment_file_type == "m0m1m2"):
			data_dname = "prim_moms"
			comp = 1
		elif (args.gkyl_moment_file_type == "maxwellian"):
			data_dname = "MaxwellianMoments"
			comp = 2

		# Assigning to vT^2_par, will have additional load for vT^2_perp
		# (comp = 3) below to avoid a whole complicated logic since this is 
		# the only option that requires this.
		elif (args.gkyl_moment_file_type == "bimaxwellian"):
			data_dname = "BiMaxwellianMoments"
			comp = 2

		# Calculate mass of particle (kg) so we can convert to temperature
		m = 1.661e-27 * args.gkyl_species_mass_amu
		value_scale = m / 1.602e-19

	elif (args.gkyl_data_type == "density"):
		if (args.gkyl_moment_file_type == "m0m1m2"):
		   data_dname = "M0"
		elif (args.gkyl_moment_file_type == "maxwellian"):
			data_dname = "MaxwellianMoments"
		elif (args.gkyl_moment_file_type == "bimaxwellian"):
			data_dname = "BiMaxwellianMoments"
		comp = 0
		value_scale = 1.0

	# Perpendicular thermal velocity squared. This only exists in the 
	# BiMaxwellian moment files, so we must issue an error if this option
	# was not selected.
	elif (args.gkyl_data_type == "vperp_sq"):
		if (args.gkyl_moment_file_type == "bimaxwellian"):
			data_dname = "BiMaxwellianMoments"
			comp = 3
			value_scale = 1.0
		else:
			fail("vperp_sq is only available with BiMaxwellian files")

	# Parallel thermal velocity squared (T_par / m), the same way. Used with
	# vperp_sq and the third moments for the parallel heat flux.
	elif (args.gkyl_data_type == "vpar_sq"):
		if (args.gkyl_moment_file_type == "bimaxwellian"):
			data_dname = "BiMaxwellianMoments"
			comp = 2
			value_scale = 1.0
		else:
			fail("vpar_sq is only available with BiMaxwellian files")

	# Third moments, for the parallel heat flux. Gkeyll saves them when
	# GKYL_F_MOMENT_M3PAR and GKYL_F_MOMENT_M3PERP are in a species'
	# diag_moments. M3par = int v_par^3 f d^3v and M3perp = int v_par
	# v_perp^2 f d^3v (= 2 mu B / m, the same factor 2 as M2perp), in SI
	# units and divided by the Jacobian like the other moments.
	elif (args.gkyl_data_type == "m3par"):
		data_dname = "M3par"
		comp = 0
		value_scale = 1.0

	elif (args.gkyl_data_type == "m3perp"):
		data_dname = "M3perp"
		comp = 0
		value_scale = 1.0

	elif (args.gkyl_data_type == "par_flow"):
		if (args.gkyl_moment_file_type == "m0m1m2"):
		   data_dname = "Upar"
		elif (args.gkyl_moment_file_type == "maxwellian"):
			data_dname = "MaxwellianMoments"
		elif (args.gkyl_moment_file_type == "bimaxwellian"):
			data_dname = "BiMaxwellianMoments"
		comp = 1
		value_scale = 1.0

	# Plasma potential
	elif (args.gkyl_data_type == "potential"):
		data_dname = "field"
		comp = 0
		value_scale = 1.0

	# bcart is the components of the unit vector of the magentic 
	# field in each X, Y, Z direction.
	elif (args.gkyl_data_type in ["magnetic_unit_X", "magnetic_unit_Y", 
		"magnetic_unit_Z"]):
		data_dname = "bcart"

		# Magnetic field components
		if (args.gkyl_data_type == "magnetic_unit_X"):
			comp = 0
		elif (args.gkyl_data_type == "magnetic_unit_Y"):
			comp = 1
		elif (args.gkyl_data_type == "magnetic_unit_Z"):
			comp = 2
		value_scale = 1.0

	# bi is the components of the unit vector of the covariant magentic 
	# field in each x, y, z direction.
	elif (args.gkyl_data_type in ["covariant_comp_b_x", "covariant_comp_b_y", 
		"covariant_comp_b_z"]):
		data_dname = "b_i"

		# Magnetic field components
		if (args.gkyl_data_type == "covariant_comp_b_x"):
			comp = 0
		elif (args.gkyl_data_type == "covariant_comp_b_y"):
			comp = 1
		elif (args.gkyl_data_type == "covariant_comp_b_z"):
			comp = 2
		value_scale = 1.0

	# Jacobian
	elif (args.gkyl_data_type == "jacobian"):
		data_dname = "jacobgeo"
		comp = 0
		value_scale = 1.0

	# Magentic field strength
	elif (args.gkyl_data_type == "magnetic_magnitude"):
		data_dname = "bmag"
		comp = 0
		value_scale = 1.0

	# Metric coefficients
	elif (args.gkyl_data_type in ["metric_coeff00", "metric_coeff01", 
		"metric_coeff02", "metric_coeff11", "metric_coeff12", 
		"metric_coeff22"]):
		data_dname = "gij"

		# Assign correct component
		if args.gkyl_data_type == "metric_coeff00": comp = 0
		elif args.gkyl_data_type == "metric_coeff01": comp = 1
		elif args.gkyl_data_type == "metric_coeff02": comp = 2
		elif args.gkyl_data_type == "metric_coeff11": comp = 3
		elif args.gkyl_data_type == "metric_coeff12": comp = 4
		elif args.gkyl_data_type == "metric_coeff22": comp = 5

		value_scale = 1.0
	
	# Tangent basis vector components, (Xx = dX/dx, ...). Components in the
	# .gkyl file are organized as e_1, e_2, e_3, where each is printed out
	# ordered in X, Y, Z.
	elif (args.gkyl_data_type in ["tangent_basis_Xx", "tangent_basis_Yx", 
		"tangent_basis_Zx", "tangent_basis_Xy", "tangent_basis_Yy", 
		"tangent_basis_Zy", "tangent_basis_Xz", "tangent_basis_Yz", 
		"tangent_basis_Zz"]):
		data_dname = "dxdz"
		
		if args.gkyl_data_type == "tangent_basis_Xx": comp = 0
		elif args.gkyl_data_type == "tangent_basis_Yx": comp = 1
		elif args.gkyl_data_type == "tangent_basis_Zx": comp = 2
		elif args.gkyl_data_type == "tangent_basis_Xy": comp = 3
		elif args.gkyl_data_type == "tangent_basis_Yy": comp = 4
		elif args.gkyl_data_type == "tangent_basis_Zy": comp = 5
		elif args.gkyl_data_type == "tangent_basis_Xz": comp = 6
		elif args.gkyl_data_type == "tangent_basis_Yz": comp = 7
		elif args.gkyl_data_type == "tangent_basis_Zz": comp = 8

		value_scale = 1.0

	# Reciprocal basis vector components, (xX = dx/dX, ...). Components in the
	# .gkyl file are organized as e_1, e_2, e_3, where each is printed out
	# ordered in X, Y, Z.
	elif (args.gkyl_data_type in ["reciprocal_basis_xX", "reciprocal_basis_xY",
		"reciprocal_basis_xZ", "reciprocal_basis_yX", "reciprocal_basis_yY",
		"reciprocal_basis_yZ", "reciprocal_basis_zX", "reciprocal_basis_zY", 
		"reciprocal_basis_zZ"]): 
		data_dname = "dzdx"

		if args.gkyl_data_type == "reciprocal_basis_xX": comp = 0
		elif args.gkyl_data_type == "reciprocal_basis_xY": comp = 1
		elif args.gkyl_data_type == "reciprocal_basis_xZ": comp = 2
		elif args.gkyl_data_type == "reciprocal_basis_yX": comp = 3
		elif args.gkyl_data_type == "reciprocal_basis_yY": comp = 4
		elif args.gkyl_data_type == "reciprocal_basis_yZ": comp = 5
		elif args.gkyl_data_type == "reciprocal_basis_zX": comp = 6
		elif args.gkyl_data_type == "reciprocal_basis_zY": comp = 7
		elif args.gkyl_data_type == "reciprocal_basis_zZ": comp = 8

		value_scale = 1.0

	return data_dname, comp, value_scale

def load_binary_path(args, data_dname, frame):
	"""
	Get full path to binary (.gkyl) file so it can be loaded

	Parameters
	----------
	args : Whatever parser.parse_args() returns
		Contains all the arguments passed when calling read_gkyl.py

	data_dname : str
		The str used in constructing the path to the needed .gkyl file

	frame : int
		The frame number being loaded

	Returns
	-------
	path : str
		Full path to binary (.gkyl) file

	"""

	# Some different ways each file name is constructed
	if (args.gkyl_data_type in species_data):
		path = args.gkyl_dir + "/" + args.gkyl_case_name + "-" + \
			args.gkyl_species + "_" + data_dname + "_" + str(frame) \
			+ ".gkyl"
	elif (args.gkyl_data_type == "potential"):
		path = args.gkyl_dir + "/" + args.gkyl_case_name + \
			"-" + data_dname + "_" + str(frame) \
			+ ".gkyl"
	elif (args.gkyl_data_type in ["magnetic_unit_X", "magnetic_unit_Y", 
		"magnetic_unit_Z", "jacobian", "magnetic_magnitude", 
		"metric_coeff00", "metric_coeff01", "metric_coeff02", 
		"metric_coeff11", "metric_coeff12", "metric_coeff22",
		"tangent_basis_Xx", "tangent_basis_Yx", "tangent_basis_Zx", 
		"tangent_basis_Xy", "tangent_basis_Yy", "tangent_basis_Zy", 
		"tangent_basis_Xz", "tangent_basis_Yz", "tangent_basis_Zz",
		"reciprocal_basis_xX", "reciprocal_basis_xY", "reciprocal_basis_xZ",
		"reciprocal_basis_yX", "reciprocal_basis_yY", "reciprocal_basis_yZ",
		"reciprocal_basis_zX", "reciprocal_basis_zY", "reciprocal_basis_zZ",
		"covariant_comp_b_x", "covariant_comp_b_y", "covariant_comp_b_z"]):
		path = args.gkyl_dir + "/" + args.gkyl_case_name + \
			"-" + data_dname \
			+ ".gkyl"

		# It seems the bmag file does not include this info, so it needs to
		# be passed in. This conditional statement allows this.
		if(args.gkyl_basis_type != "serendipity" or not  args.gkyl_poly_order):
			fail("the interpolation basis type (gkyl_basis_type) and"
				" poly order (gkyl_poly_order) must be passed in for the"
				" geometry data. Only serendipity is supported so far.")

	return path

def load_binary(path, args, comp, value_scale=1.0):
	"""
	Load data from a binary (.gkyl) file

	Parameters
	----------
	path : str
		The full path to the .gkyl file

	args : Whatever parser.parse_args() returns
		Contains all the arguments passed when calling read_gkyl.py

	comp : int
		The component to load from the Gkeyll file (often 0)

	value_scale : float
		Multiplicative scale factor to convert loaded data to different
		units. Mainly used to convert the thermal velocity (vT^2) to eV for
		temperature.

	Returns
	-------
	time : float
		The time loaded

	grid : array
		3D (x,y,z) array of the grid coordinates

	values : array
		3D (x,y,z) array of the values loaded

	"""
	# Note: This accepts a comp argument but it is ignored for binary
	# filetypes. Very tricky. It is passed in below during interpolate. 
	if not os.path.isfile(path):
		fail(path + " not found")
	data = pgkyl.data.GData(path)

	# Set the basis_type and poly_order if not included. It's really on
	# the user to ensure this matches among files until this information
	# is included in the bmag file.
	if (data.ctx["basis_type"] is None):
		data.ctx["basis_type"] = args.gkyl_basis_type
	if (data.ctx["poly_order"] is None):
		data.ctx["poly_order"] = args.gkyl_poly_order

	# Assign the values in data to the args. They should match. This allows
	# them to be written out later since we're using args to carry
	# everything around.
	args.gkyl_basis_type = data.ctx["basis_type"]
	args.gkyl_poly_order = data.ctx["poly_order"]

	# Perform interpolation - I think serendipity will be the only option
	if (data.ctx["basis_type"] == "serendipity"):
		interp_data = pgkyl.data.GInterpModal(data, data.ctx["poly_order"],
			"ms")
	else:
		fail("basis_type = {:} not supported yet."
			.format(data.ctx["basis_type"]))

	# Only time-dependent data has time in it
	if (args.gkyl_data_type not in ["jacobian", "metric_coeff00", 
		"metric_coeff01", "metric_coeff02", "metric_coeff11", 
		"metric_coeff12", "metric_coeff22", 
		"tangent_basis_Xx", "tangent_basis_Yx", "tangent_basis_Zx", 
		"tangent_basis_Xy", "tangent_basis_Yy", "tangent_basis_Zy", 
		"tangent_basis_Xz", "tangent_basis_Yz", "tangent_basis_Zz",
		"reciprocal_basis_xX", "reciprocal_basis_xY", "reciprocal_basis_xZ", 
		"reciprocal_basis_yX", "reciprocal_basis_yY", "reciprocal_basis_yZ", 
		"reciprocal_basis_zX", "reciprocal_basis_zY", "reciprocal_basis_zZ"]): 
		time = data.ctx["time"]
	else:
		time = []

	# Get grid and values. For each dimension, grid is one element larger
	# than values because it is the edges of each grid. Later in Flan we
	# can calculate cell centers, if needed. Note: We specify the component
	# here in interpolate.
	grid, value = interp_data.interpolate(comp)

	# Option to multiply value by a scalar. This is useful when we need
	# to convert from velocity to temperature. 
	value *= value_scale

	return time, grid, value

def save_csv(args, times, grid, values, values_ftype="csv"):
	"""
	Creates three csv files for each array: times, grid, and the values at 
	each time. Parameters that do not depend on time skip the time step.

	Parameters
	----------
	args : Whatever parser.parse_args() return
		Contains all the arguments passed when calling read_gkyl.py

	times : list
		List of all the times loaded

	grid : array
		3D (x,y,z) array of the grid coordinates

	values : array
		4D (t,x,y,z) array of the values loaded

	Returns
	-------
	N/A
	"""
	
	# Use this as just a standard filename, no need to make it unique
	fname_base = "bkg_from_pgkyl_"

	# Add an informative header just for clarity's sake. The magnetic field
	# is just one array (electrostatic approximation for now), so there
	# are no times to write.
	if (args.gkyl_data_type not in time_independent_data):
		header = (
				 "# The times of each Gkeyll frame. The first line is an\n"
				 "# integer telling how many values follow.\n"
				 )
				 
		with open(fname_base + "times.csv", "w") as f:
			f.write(header)
			num_vals = "{:d}\n".format(len(times))
			f.write(num_vals)
			np.savetxt(f, times)

	# Add an informative header just for clarity's sake
	header = (
			 "# The grid loaded by postgkyl. These are the nodes of the grid,\n"
			 "# so there is one additional value in each direction relative to\n" 
			 "# the values array. There are three arrays here, one for each\n"
			 "# direction (x, y, z). The format of this file is a line with\n"
			 "# three integers telling how many values each array is, and then\n"
			 "# all the arrays.\n"
			 )			 

	# Save the grid file.
	with open(fname_base + "grid.csv", "w") as f:
		f.write(header)
		num_vals = "{:d} {:d} {:d}\n".format(len(grid[0]), len(grid[1]), len(grid[2]))
		f.write(num_vals)
		for i in range(0, 3):
			np.savetxt(f, grid[i])

	# Data like density and temperature could be ion or electron (or some other
	# species), so we need to add that extra qualifier.
	if args.gkyl_data_type in species_data:
		fname = fname_base + args.gkyl_species + "_" + \
			args.gkyl_data_type
	else:
		fname = fname_base + args.gkyl_data_type

	# Saving the values as a csv can take an enormous amount of I/O time since
	# there can be millions. So for optimization it'd be better to make this
	# binary, but we leave the old csv option since it's easy to inspect.
	if values_ftype == "csv":

		# Add an informative header just for clarity's sake
		header = ( 
				 "# The values for the specified type of data requested from\n"
				 "# Gkeyll. The first row are integers: the number of frames,\n"
				 "# and then the shape of each array (x, y, z dimensions).\n"
				 "# Then each array for each frame is printed out flattened\n"
				 "# using C-style indexing.\n"
				 ) 

		with open(fname + ".csv", "w") as f:
			f.write(header)
			num_vals = "{:d} {:d} {:d} {:d}\n".format(len(values), values[0].shape[0], 
					values[0].shape[1], values[0].shape[2]) 
			f.write(num_vals)
			for i in range(0, len(values)):
				np.savetxt(f, values[i].flatten())
	
	# Much more efficient to write in binary
	elif values_ftype == "binary":

		# Array dimensions
		tdim = len(values)
		xdim = values[0].shape[0] 
		ydim = values[0].shape[1] 
		zdim = values[0].shape[2]
		
		# File format is:
		# int32 tdim
		# int32 xdim
		# int32 ydim
		# int32 zdim
		# double values[tdim * xdim * ydim * zdim]
		with open(fname + ".bin", "wb") as f: 
		
			# Write header as 32-bit integers 
			np.array([tdim, xdim, ydim, zdim], dtype=np.int32).tofile(f) 

			# Write all values as doubles in binary 
			np.array(values).astype(np.float64).tofile(f)
	
	else:
		fail("unrecognized format for values: {}".format(values_ftype))

	# Save the interpolation settings
	header = (
			"# The DG interpolation options used. These should probably\n"
			"# be the same for each data type in a run, so in theory this\n"
			"# will be overwriting a file with the same data each time.\n"
			"# The first line is the basis type, second is the poly order.\n"
			)
	with open(fname_base + "interp_settings.csv", "w") as f:
		f.write(header)
		f.write(args.gkyl_basis_type + "\n")
		f.write(str(args.gkyl_poly_order) + "\n")


def save_nodes(args):
	"""
	Save the positions of the grid nodes (the cell corners) for Flan to
	build the geometry from.

	The nodes file holds (R, Z, phi) at each corner of Gkeyll's
	configuration-space grid for the tokamak and mirror geometries. The
	positions go to bkg_from_pgkyl_nodes.bin in the usual binary format,
	with the component (R, Z, phi) as the leading dimension, and the
	geometry type and the computational coordinates of the nodes to
	bkg_from_pgkyl_nodes_info.csv. The times and grid files of the other
	data are left alone, since the nodes are on their own grid.

	Parameters
	----------
	args : Whatever parser.parse_args() returns
		Contains all the arguments passed when calling read_gkyl.py
	"""
	path = args.gkyl_dir + "/" + args.gkyl_case_name + "-nodes.gkyl"
	if not os.path.isfile(path):
		fail(path + " not found")
	data = pgkyl.data.GData(path)
	values = np.asarray(data.get_values(), dtype=np.float64)
	if values.ndim != 4 or values.shape[-1] != 3:
		fail("{} should hold 3 components on a 3D grid, but has shape {}"
			.format(path, values.shape))

	# Gkeyll writes the nodes on a grid with the configuration-space
	# bounds and one cell per node, so postgkyl's grid isn't where the
	# nodes are: node i is at lower + i (upper - lower) / (n - 1), the
	# cell corners (and, for p = 2, the edge midpoints).
	lower, upper = data.get_bounds()
	grid = [np.linspace(lower[d], upper[d], values.shape[d])
		for d in range(3)]
	geometry_type = data.ctx.get("geometry_type")
	if geometry_type is None:
		fail(path + " has no geometry_type in its metadata")

	with open("bkg_from_pgkyl_nodes.bin", "wb") as f:
		np.array([3, *values.shape[:3]], dtype=np.int32).tofile(f)
		np.moveaxis(values, -1, 0).astype(np.float64).tofile(f)

	header = (
		"# The geometry type of the Gkeyll run (its gkyl_geometry_id) and\n"
		"# the computational coordinates of the nodes in x, y and z. The\n"
		"# first value line is the geometry type, the second the number\n"
		"# of nodes in each direction, then the coordinates.\n"
		)
	with open("bkg_from_pgkyl_nodes_info.csv", "w") as f:
		f.write(header)
		f.write("{:d}\n".format(int(geometry_type)))
		f.write("{:d} {:d} {:d}\n".format(*[len(g) for g in grid]))
		for g in grid:
			np.savetxt(f, np.asarray(g, dtype=np.float64))


def main():
	"""
	Command line utility to load data from Gkeyll using postgkyl and save the
	data in .csv files to be read in by Flan. Effectively the coupling between
	Gkeyll output and Flan input is here.
	"""

	# Valid options for gkyl_data_type
	gkyl_data_type_opts = ["density", "temperature", "potential", "magnetic_unit_X", 
		"magnetic_unit_Y", "magnetic_unit_Z", "jacobian", "magnetic_magnitude", 
		"metric_coeff00", "metric_coeff01", "metric_coeff02", "metric_coeff11",
		"metric_coeff12", "metric_coeff22", "par_flow", "vperp_sq",
		"vpar_sq", "m3par", "m3perp",
		"tangent_basis_Xx", "tangent_basis_Yx", "tangent_basis_Zx", 
		"tangent_basis_Xy", "tangent_basis_Yy", "tangent_basis_Zy", 
		"tangent_basis_Xz", "tangent_basis_Yz", "tangent_basis_Zz",
		"reciprocal_basis_xX", "reciprocal_basis_xY", "reciprocal_basis_xZ",
		"reciprocal_basis_yX", "reciprocal_basis_yY", "reciprocal_basis_yZ",
		"reciprocal_basis_zX", "reciprocal_basis_zY", "reciprocal_basis_zZ",
		"covariant_comp_b_x", "covariant_comp_b_y", "covariant_comp_b_z",
		"nodes"]

	# Parse command line arguments
	parser = argparse.ArgumentParser(
		description="Read Gkeyll data and save it for Flan to read in")

	# Command line arguments
	parser.add_argument("--gkyl_dir", type=str, 
		help="full path to the directory containing Gkyell simulation results")
	parser.add_argument("--gkyl_case_name", type=str, 
		help="name of Gkyell simulation to load")
	parser.add_argument("--gkyl_file_type", type=str, 
		help="type of file for the Gkyell data", 
		choices=["adios1", "adios2", "binary"])
	parser.add_argument("--gkyl_frame_start", type=int, 
		help="first Gkyell frame to read in")
	parser.add_argument("--gkyl_frame_end", type=int, 
		help="last Gkyell frame to read in")
	parser.add_argument("--gkyl_species", type=str, 
		help="name of the species to load")
	parser.add_argument("--gkyl_species_mass_amu", type=float, 
		help="mass of the species in amu")
	parser.add_argument("--gkyl_data_type", type=str, 
		help="name of the type of data file to load", 
		choices=gkyl_data_type_opts)
	parser.add_argument("--gkyl_basis_type", type=str, help="DG basis type", 
		choices=["serendipity"])
	parser.add_argument("--gkyl_poly_order", type=int, help="DG poly order")
	parser.add_argument("--gkyl_moment_file_type", type=str, 
		help="type of moment files containing density and temperature",
		choices=["m0m1m2", "maxwellian", "bimaxwellian"])

	# Parse arguments
	args = parser.parse_args()

	# The node positions have their own format (see save_nodes)
	if args.gkyl_data_type == "nodes":
		save_nodes(args)
		return

	# Load binary file, specifying which components in the binary file has
	# the data we're after.
	if (args.gkyl_file_type == "binary"):
		times, grid, values = load_binary_wrapper(args)
	else:
		fail("only binary Gkeyll files (.gkyl) are currently supported.")

	# Save to binary file with numpy.
	save_csv(args, times, grid, values, values_ftype="binary")


if __name__ == "__main__":
	main()

