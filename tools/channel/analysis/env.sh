# source tools/channel/analysis/env.sh: the Python of the channel analysis on Levante.
# The python3 module has numpy 1.23, scipy, xarray, netCDF4, matplotlib; PYTHONNOUSERSITE=1 keeps a
# numpy 2.x in ~/.local from shadowing the module's numpy (it breaks xarray/netCDF4/matplotlib).
module load python3
export PYTHONNOUSERSITE=1
export PYTHONDONTWRITEBYTECODE=1
