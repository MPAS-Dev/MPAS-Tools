#!/bin/bash
#SBATCH  --job-name=map-ais
#SBATCH  --account=m4288
#SBATCH  --nodes=1
#SBATCH  --output=slurm.o%j
#SBATCH  --ntasks=12
#SBATCH  --time=01:00:00
#SBATCH  --qos=regular
#SBATCH  --constraint=cpu
#SBATCH  --mem=0

# Builds the MALI AIS 4km -> ISMIP7 AIS 4km conservative mapping file once, so
# the per-run jobs (sbatch_process_ismip7_ais.sh) can all reuse it.
SIMDIR=/pscratch/sd/h/hoffman2/ISMIP7/AIS4km_PRODUCTION_20261201_restorecalving/landice/ismip7_run/ismip7_ais
PPDIR=/global/cfs/cdirs/fanssie/users/hoffman2/ismip7/MPAS-Tools-for-ismip-postprocessing/landice/output_processing_li/ismip7_postprocessing
MESH=/global/cfs/cdirs/fanssie/MALI_projects/ISMIP7/AIS/4km/input_files/20261130_m1o4/AIS_4to20km_r03_20261130_m1o4_5yrRelax.nc
RES=04
MAPFILE=${PPDIR}/mapping_mali_to_ismip7.AIS.AIS_4to20km_r03_20261130_m1o4_5yrRelax.conserve.nc

date
source /global/cfs/cdirs/fanssie/users/hoffman2/compass/ismip7-ais-production/load_compass_pm-cpu_gnu_mpich.sh
WORKDIR=${SIMDIR}/postprocessing/work_mapping
mkdir -p $WORKDIR && cd $WORKDIR || exit 1

python - <<PY || exit 1
import sys
sys.path.insert(0, "${PPDIR}")
from grid_and_mapping import create_ismip7_grid_file, build_mapping_file
grid = "ismip7_grid_AIS_${RES}km.nc"
create_ismip7_grid_file("AIS", "${RES}", grid)
build_mapping_file("${MESH}", "${MAPFILE}", "${RES}", icesheet="AIS",
                   ismip7_grid_file=grid, method_remap="conserve")
PY
ls -l ${MAPFILE}
date
