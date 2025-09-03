
import sys
import numpy as np
from amrfile import io as amrio

from scipy.interpolate import RectBivariateSpline

from ase_domain_tools import *
from bisicles_python_tools import *

#locs = np.loadtxt('../data/PaleoDataLocs.csv', delimiter=',', skiprows=1, usecols=(0,1))
locs = np.loadtxt('../data/MillerExfiltrationLocs.csv', delimiter=',', 
                    skiprows=1, usecols=(2,3))
#locs = np.loadtxt('../data/MillerClusterLocs.csv', delimiter=',', skiprows=1, usecols=(1,2))
#x_obs, y_obs = ant_proj(locs.T[1], locs.T[0])

locs = np.loadtxt('../data/region_cluster_coords.csv', delimiter=',', skiprows=1, usecols=(0,1))
x_obs, y_obs = ant_proj(locs.T[0], locs.T[1])

locs = np.loadtxt('../data/unique_sites_20250717.csv', delimiter=',', skiprows=1, usecols=(1,2))
x_obs, y_obs = ant_proj(locs.T[1], locs.T[0])

def interpolate_to_data_locs(outpath, variable='thickness', relative=False):
    ts = []
    loc_vars = []
    
    for fname in get_fnames(outpath):
        amrID = amrio.load(outpath+fname)
        lev = 2
        lo,hi = amrio.queryDomainCorners(amrID, lev)
        if variable=='vel':
            xh,yh,xVel = amrio.readBox2D(amrID, lev, lo, hi, 'xVel', 0)
            xh,yh,yVel = amrio.readBox2D(amrID, lev, lo, hi, 'yVel', 0)
            var_val = np.sqrt(xVel**2 + yVel**2)
        else:
            xh,yh,var_val = amrio.readBox2D(amrID, lev, lo, hi, variable, 0)
        t = amrio.queryTime(amrID)
        amrio.free(amrID)

        x,y = xy_ant(xh,yh)
        ts.append(20000-t)

        var_interp = RectBivariateSpline(x,y,var_val.T)

        loc_vars.append(var_interp.ev(x_obs, y_obs))
    
    loc_vars = np.array(loc_vars).squeeze()
    return ts, loc_vars

if __name__ == '__main__':
    outpath = sys.argv[1]
    variable = sys.argv[2]
    savename = sys.argv[3]

    ts, loc_vars = interpolate_to_data_locs(outpath, variable)
    np.savetxt('epsg3031.'+savename, np.vstack([x_obs,y_obs,loc_vars]).T, header='easting northing '+' '.join([str(i) for i in ts]))
    np.savetxt('lonlat.'+savename, np.vstack([locs.T[0],locs.T[1],loc_vars]).T, header='lon\tlat\t'+'\t'.join([str(i) for i in ts]))



