
"""
Main script for generating a BISICLES configuration file paleo ASE runs.

The script requires
    1. W12 Glimmer Ice thicknesses
    2. The W12 GIA grid
    3. a giapy run on the W12 GIA model for surface topography
    4. a netcdf file containing the relevant geometry (thickness and topography)
       (currently using a flattened version of
       bedmachine_v3_antarctica_MAR-1980-2021_post_relaxy_20y_1km.2d.hdf5,
       flattened using script bedmachine_ant_geometry_hdf5_2_nc.sh in this dir)

After processing, need to write back to hdf5, using bedmachine_paleogeometry_nc_2_hdf5.sh
"""

from __future__ import division
import numpy as np
from scipy.interpolate import RectBivariateSpline
import pyproj
import os
import netCDF4

x_lo, y_lo = -3072000, -3072000
p = pyproj.Proj(proj='stere', lat_0=-90, lat_ts=-71, ellps='WGS84', lon_0=0)

# Load the Glimmer ice thickness at 20 ka
lon_glim, lat_glim, thk_glim = np.loadtxt('../W12/Glimmer_output/ice.20_G.xyz').T
thk_glim = thk_glim.reshape((-1,280))[::-1]
x_glim = 2990000 - np.arange(290)*20000
y_glim = 2790000 - np.arange(280)*20000
# Create interpolator for interpolation to BISICLES grid
thk_interp = RectBivariateSpline(-x_glim, -y_glim, thk_glim)

# Load the W12 grid parameters
lon_w12, lat_w12, thk_w12 = np.loadtxt('../W12/For_GIA_files/W12_256_for_Sam_Kachuck/ice.20.xyz').T
lon_w12 = lon_w12.reshape((256,-1))
lat_w12 = lat_w12.reshape((256,-1))
# Load the GIAPY output for 20 ka
sstopo = np.loadtxt('../W12_256_modM3L70V01_sstopo.txt').reshape((57,256,512))
#shift Longitude from (0,360) to (-180, 180), keeping zero collocated
sstopo20 = np.roll(sstopo[27], lon_w12.shape[1]//2, axis=1)
lon_w12 = np.roll(lon_w12-360*(lon_w12//180), lon_w12.shape[1]//2, axis=1)
sstopo0 = np.roll(sstopo[-3], lon_w12.shape[1]//2, axis=1)
# Create interpolation for uplift at 20 ka, relative to present
upl_interper = RectBivariateSpline(lon_w12[0], lat_w12[::-1,0], (sstopo20[::-1,]-sstopo0[::-1,]).T)

# Load the Bedmachine_v3 bedrock topography
rootgrp = netCDF4.Dataset('../data/ISMIPconf/ant_bedmachine_geometry_1000m.nc', 'r', format="NETCDF4")
topo_bedmachine = rootgrp.variables['topg'][:].reshape(6144, 6144)
rootgrp.close()

# Load the coefficient of friction
c_third_jreg_50_sediment = np.loadtxt('../data/ISMIPconf/c_third_jreg_50_AntarcticBasins_EPSG3031_BISICLES1km.txt')

# Generate the BISICLES grid parameters
xh_1000m = x_lo + 1000*(0.5+np.arange(6144))
yh_1000m = y_lo + 1000*(0.5+np.arange(6144))
Xh_1000m, Yh_1000m = np.meshgrid(-xh_1000m, -yh_1000m)
Lon_1000m, Lat_1000m = p(Xh_1000m, Yh_1000m, inverse=True)


# Initialize the netCDF config file to populate
rootgrp = netCDF4.Dataset('../data/ISMIPconf/ant20ka_bedmachine_geometry_1000m.nc', 'w', format="NETCDF4")
rootgrp.createDimension('x_1000m', 6144)
rootgrp.createDimension('y_1000m', 6144)
# Create x,y variables for BISICLES' nctoamr utility
x_nc = rootgrp.createVariable('x', 'd', dimensions='x_1000m')
x_nc.units = 'm'
y_nc = rootgrp.createVariable('y', 'd', dimensions='y_1000m')
y_nc.units = 'm'
rootgrp.variables['x'][:] = 1000*np.arange(6144)
rootgrp.variables['y'][:] = 1000*np.arange(6144)
# Write the Glimmer thickness on BISICLES grid
rootgrp.createVariable('thk', 'f4', ('y_1000m', 'x_1000m'))
rootgrp.variables['thk'][:] = thk_interp.ev(Xh_1000m, Yh_1000m)
# Write the bedrock topography, corrected for uplift
rootgrp.createVariable('topg', 'f4', ('y_1000m', 'x_1000m'))
rootgrp.variables['topg'][:] = topo_bedmachine+upl_interper.ev(Lon_1000m, Lat_1000m)
# Write the coefficient of friction
rootgrp.createVariable('c_third_jreg_50_sediment', 'f4', ('y_1000m', 'x_1000m'))
rootgrp.variables['c_third_jreg_50_sediment'][:] = c_third_jreg_50_sediment
rootgrp.close()
