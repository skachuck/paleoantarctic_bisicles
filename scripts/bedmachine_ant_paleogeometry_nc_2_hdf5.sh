NCTOAMR=$BISICLES_HOME/bin/nctoamr2d.Linux.64.CC.ftn.DEBUG.ex 

LD_LIBRARY_PATH=${PYTHON_DIR}/lib:$LD_LIBRARY_PATH
$NCTOAMR /global/homes/s/skachuck/202209_gia_paleo/data/ISMIPconf/ant20ka_bedmachine_geometry_1000m.nc /global/homes/s/skachuck/202209_gia_paleo/data/ISMIPconf/ant20ka_bedmachine_geometry_1000m.2d.hdf5 thk topg c_third_jreg_50_sediment
