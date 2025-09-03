FLATTEN=$BISICLES_HOME/bin/flatten2d.Linux.64.CC.ftn.DEBUG.ex 
HDF5TONC=$BISICLES_HOME/bin/amrtocf2d.Linux.64.CC.ftn.DEBUG.ex 
EXTRACT=$BISICLES_HOME/bin/extract2d.Linux.64.CC.ftn.DEBUG.ex 

LD_LIBRARY_PATH=${PYTHON_DIR}/lib:$LD_LIBRARY_PATH

$EXTRACT /global/cfs/cdirs/m1041/bisiclesData/newBedmachineAntarctica/data/bedmachine_v3_antarctica_MAR-1980-2021_post_relax_20y_1km.2d.hdf5 /global/homes/s/skachuck/202209_gia_paleo/data/ISMIPconf/ant_bedmachine_topg_1000m.flat0.2d.hdf5 topg
$FLATTEN /global/homes/s/skachuck/202209_gia_paleo/data/ISMIPconf/ant_bedmachine_topg_1000m.flat0.2d.hdf5 /global/homes/s/skachuck/202209_gia_paleo/data/ISMIPconf/ant_bedmachine_geometry_1000m.nc 0
