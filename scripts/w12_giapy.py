"""
w12_giapy.py
Author: Samuel B Kachuck
Date: 03 Mar 2024

Compute the GIA for the W12 model
"""
import numpy as np
from scipy.interpolate import RectBivariateSpline
import matplotlib.pyplot as plt
import giapy
import giapy.earth_tools.earthSphericalLap
from giapy.icehistory import IceHistory
from giapy.map_tools import GridObject
import cPickle as pickle


RES = 256
LIG_TOPO_ITER = 10

toponame = './data/ETOPO_2022_v1_W12-{}.txt'.format(RES)

icebase = './W12/For_GIA_files/W12_{}_for_Sam_Kachuck/w12_{}_giapy.p'
icename = icebase.format(RES, RES)


earth = giapy.earth_tools.earthSphericalLap.SphericalEarth()
earth.loadLoveNumbers('mod_M3-L70-V01', drctry=giapy.MODPATH+'/data/earth/')

etopo_lon, etopo_lat, etopo = np.loadtxt(toponame).reshape((256,-1,3)).transpose(2,0,1)

W12 = pickle.load(open(icename, 'r'))


grid = GridObject(mapparam={'projection':'cyl'}, shape=W12.shape)
grid.Lon = etopo_lon
grid.Lat = etopo_lat

out_times = [20,15,5,0.1,0,-0.1]

i=0
topo = etopo.copy()
while True:
    Aearth = (4*np.pi*6371**2)
    giapy_sim = giapy.sle.GiaSimGlobal(earth, W12, topo=topo,grid=grid)
    w12_gia = giapy_sim.performConvolution(out_times=out_times,
                        eliter=20, ntrunc=RES//2-1)

    dtopo = w12_gia.sstopo[-3] - etopo
    err = giapy_sim.grid.integrate(np.abs(dtopo))/Aearth
    print('Error at iter {}: {}'.format(i, err))
    if err < 1e-2 or i >= LIG_TOPO_ITER:
        break
    else:
        topo -= 0.9*dtopo
    i += 1

outtime_string = ','.join([str(s) for s in w12_gia.upl.outTimes])

w12_gia.upl.transform(giapy_sim.harmTrans, inverse=False)
np.savetxt('./W12_256_modM3L70V01_uplift.txt',
            w12_gia.upl.array.reshape((len(out_times),-1)),
            header='Output Times: '+outtime_string)
            
w12_gia.geo.transform(giapy_sim.harmTrans, inverse=False)
np.savetxt('./W12_256_modM3L70V01_geoid.txt',
            w12_gia.geo.array.reshape((len(out_times),-1)),
            header='Output Times: '+outtime_string)


outtime_string = ','.join([str(s) for s in w12_gia.sstopo.outTimes])
np.savetxt('./W12_256_modM3L70V01_sstopo.txt',
            w12_gia.sstopo.array.reshape((len(w12_gia.sstopo.outTimes),-1)),
            header='Output Times: '+outtime_string)
