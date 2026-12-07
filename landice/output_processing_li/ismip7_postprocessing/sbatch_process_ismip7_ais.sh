#!/bin/bash
#SBATCH  --job-name=pp-ais
#SBATCH  --account=m4288
#SBATCH  --nodes=1
#SBATCH  --output=slurm.o%j
#SBATCH  --ntasks=1
#SBATCH  --cpus-per-task=1
#SBATCH  --time=03:00:00
#SBATCH  --qos=regular
#SBATCH  --constraint=cpu
#SBATCH  --mem=0

SIMDIR=/pscratch/sd/h/hoffman2/ISMIP7/AIS4km_PRODUCTION_20261201_restorecalving/landice/ismip7_run/ismip7_ais
# RUN is passed via: sbatch --export=ALL,RUN=<name> (or as first argument)
RUN=${RUN:-$1}
[ -z "$RUN" ] && { echo "RUN not set"; exit 1; }

date

source /global/cfs/cdirs/fanssie/users/hoffman2/compass/ismip7-ais-production/load_compass_pm-cpu_gnu_mpich.sh

# set counter (e.g. C011) for RUN, looked up in experiments.csv as the postprocessing script does
PPDIR=/global/cfs/cdirs/fanssie/users/hoffman2/ismip7/MPAS-Tools-for-ismip-postprocessing/landice/output_processing_li/ismip7_postprocessing
EXP=$(cd $PPDIR && python -c "import sys; from post_process_mali_to_ismip7 import find_experiment; print(find_experiment(sys.argv[1])['set_counter'].strip())" $RUN) || exit 1

# the postprocessing writes tmp_*.nc files to the cwd, so use a per-run work dir to keep concurrent jobs from colliding
WORKDIR=${SIMDIR}/postprocessing/work_${RUN}
mkdir -p $WORKDIR && cd $WORKDIR || exit 1

python ${PPDIR}/post_process_mali_to_ismip7.py -o ${SIMDIR}/postprocessing --icesheet AIS --res 04 --group DOE -m /global/cfs/cdirs/fanssie/MALI_projects/ISMIP7/AIS/4km/input_files/20261130_m1o4/AIS_4to20km_r03_20261130_m1o4_5yrRelax.nc --reuse_mapping_file ${PPDIR}/mapping_mali_to_ismip7.AIS.AIS_4to20km_r03_20261130_m1o4_5yrRelax.conserve.nc -i ${SIMDIR}/${RUN}/output || { echo "postprocessing failed for ${RUN}"; exit 1; }

source /global/cfs/cdirs/fanssie/users/hoffman2/mambaforge/etc/profile.d/conda.sh
conda activate isschecker

ismip7-compliance-checker --source-path ${SIMDIR}/postprocessing/${EXP} --variable-list ismip7

date
