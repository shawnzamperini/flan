"""
Reads OpenADAS ADF11 files (scd, acd) for the regression checkers, and
interpolates their rate coefficients as Flan does (OpenADAS::OpenADAS).
"""
import numpy as np

# ADF11 file names by atomic number (as OpenADAS::get_openadas_path)
SYMBOLS = {1: "h", 2: "he", 3: "li", 4: "be", 5: "b", 6: "c", 7: "n",
    8: "o", 9: "f", 10: "ne", 74: "w"}


def read_adf11(path):
    """
    Reads an OpenADAS ADF11 file (e.g., scd50_w.dat).

    Returns (ne, te, rates): ne (m^-3) and te (eV) of the table, and the
    rate coefficients (m^3/s) as an array (charge, te, ne), charge 0 being
    the first block (W0 -> W+ for scd).
    """
    with open(path) as f:
        lines = f.read().split("\n")
    head = lines[0].split()
    nd, nt, z1, z2 = int(head[1]), int(head[2]), int(head[3]), int(head[4])
    i = 2
    vals = []
    while len(vals) < nd + nt:
        vals += [float(x) for x in lines[i].split()]
        i += 1
    ne = 10.0 ** np.array(vals[:nd]) * 1e6
    te = 10.0 ** np.array(vals[nd:nd + nt])
    rates = []
    while len(rates) < z2 - z1 + 1:
        while "Z1=" not in lines[i]:
            i += 1
        i += 1
        block = []
        while len(block) < nd * nt:
            block += [float(x) for x in lines[i].split()]
            i += 1
        rates.append(10.0 ** np.array(block).reshape(nt, nd) * 1e-6)
    return ne, te, np.array(rates)


def rate_coeff(table, charge, ne, te):
    """
    A rate coefficient (m^3/s) at ne (m^-3) and te (eV), bilinear in ne and
    te and clamped at the table's edges, as OpenADAS::get_rate_coeff.
    """
    ne_t, te_t, rates = table

    def bracket(grid, v):
        v = min(max(v, grid[0]), grid[-1])
        k = int(np.searchsorted(grid, v, side="right")) - 1
        k = min(max(k, 0), len(grid) - 2)
        return k, (v - grid[k]) / (grid[k + 1] - grid[k])

    it, ft = bracket(te_t, te)
    idn, fn = bracket(ne_t, ne)
    r = rates[charge]
    return ((1 - ft) * (1 - fn) * r[it, idn] + ft * (1 - fn) * r[it + 1, idn]
        + (1 - ft) * fn * r[it, idn + 1] + ft * fn * r[it + 1, idn + 1])
