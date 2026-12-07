#!/bin/bash
#SBATCH  --job-name=pp-gis
#SBATCH  --account=m4288
#SBATCH  --nodes=1
#SBATCH  --output=slurm.o%j
#SBATCH  --ntasks=1
#SBATCH  --cpus-per-task=1
#SBATCH  --time=00:60:00
#SBATCH  --qos=shared
#SBATCH  --constraint=cpu
#SBATCH  --mem 16GB

SIMDIR=/pscratch/sd/h/hoffman2/ISMIP7/GIS_PRODUCTION_20261122/landice/ismip7_run/ismip7_gris
# RUN is passed via: sbatch --export=ALL,RUN=<name> (or as first argument)
RUN=${RUN:-$1}
[ -z "$RUN" ] && { echo "RUN not set"; exit 1; }

date

source /global/cfs/cdirs/fanssie/users/hoffman2/compass/ismip7-gis-production/load_compass_pm-cpu_gnu_mpich.sh

# set counter (e.g. C011) for RUN, looked up in experiments.csv as the postprocessing script does
PPDIR=/global/cfs/cdirs/fanssie/users/hoffman2/ismip7/MPAS-Tools-for-ismip-postprocessing/landice/output_processing_li/ismip7_postprocessing
EXP=$(cd $PPDIR && python -c "import sys; from post_process_mali_to_ismip7 import find_experiment; print(find_experiment(sys.argv[1])['set_counter'].strip())" $RUN) || exit 1

# the postprocessing writes tmp_*.nc files to the cwd, so use a per-run work dir to keep concurrent jobs from colliding
WORKDIR=${SIMDIR}/postprocessing/work_${RUN}
mkdir -p $WORKDIR && cd $WORKDIR || exit 1

python ${PPDIR}/post_process_mali_to_ismip7.py -o ${SIMDIR}/postprocessing --icesheet GrIS --res 01 --group DOE -m /global/cfs/cdirs/fanssie/MALI_projects/ISMIP7/GIS/initial_condition/20261120/GIS_1to10km_r03_20261120_q1o3.nc --reuse_mapping_file /global/cfs/cdirs/fanssie/users/hoffman2/ismip7/MPAS-Tools-for-ismip-postprocessing/landice/output_processing_li/ismip7_postprocessing/mapping_mali_to_ismip7.GrIS.GIS_1to10km_r03_20260925_after_8yr-iter-relax_basicFields2.conserve.20261109T194907.nc   -i ${SIMDIR}/${RUN}/output || { echo "postprocessing failed for ${RUN}"; exit 1; }

source /global/cfs/cdirs/fanssie/users/hoffman2/mambaforge/etc/profile.d/conda.sh
conda activate isschecker

ismip7-compliance-checker --source-path ${SIMDIR}/postprocessing/${EXP} --variable-list ismip7

date
