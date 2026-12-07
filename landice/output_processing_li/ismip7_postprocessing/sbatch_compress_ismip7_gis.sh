#!/bin/bash
#SBATCH  --job-name=compress-gis
#SBATCH  --account=m4288
#SBATCH  --nodes=1
#SBATCH  --output=slurm.o%j
#SBATCH  --ntasks=1
#SBATCH  --cpus-per-task=16
#SBATCH  --time=01:00:00
#SBATCH  --qos=regular
#SBATCH  --constraint=cpu

# Compress the postprocessed files of one run into a new directory, following
# the ISMIP7 guidance for reducing file size:
#   https://www.ismip.org/research/ismip7  ("Guidance for reducing the size of files")
# using nccopy -d1 -s (deflation level 1 + shuffle), and nccopy -d1 (no
# shuffle) for the masks, which the guidance says works better for them.
# The compressed files are then run through the compliance checker.
#
# Usage: sbatch sbatch_compress_ismip7_gis.sh <set counter dir, e.g. C007>
#   (or sbatch --export=ALL,CDIR=C007 sbatch_compress_ismip7_gis.sh)

SIMDIR=/pscratch/sd/h/hoffman2/ISMIP7/GIS_PRODUCTION_20261122/landice/ismip7_run/ismip7_gris
CDIR=${CDIR:-$1}
[ -z "$CDIR" ] && { echo "CDIR (e.g. C007) not set"; exit 1; }

IN=${SIMDIR}/postprocessing/${CDIR}
OUT=${SIMDIR}/postprocessing_compressed/${CDIR}
[ -d "$IN" ] || { echo "$IN does not exist"; exit 1; }
mkdir -p $OUT || exit 1

date

source /global/cfs/cdirs/fanssie/users/hoffman2/compass/ismip7-gis-production/load_compass_pm-cpu_gnu_mpich.sh
command -v nccopy >/dev/null || { echo "nccopy not found"; exit 1; }

compress_one() {
    f=$1; OUT=$2
    b=$(basename $f)
    var=${b%%_*}
    case $var in
        sftgif|sftgrf|sftflf) opts="-d1" ;;
        *) opts="-d1 -s" ;;
    esac
    [ -s $OUT/$b ] && { echo "skip (exists) $b"; return 0; }
    # write to a temporary name so an interrupted job never leaves a partial file
    if nccopy $opts $f $OUT/.$b.tmp; then
        mv $OUT/.$b.tmp $OUT/$b
        echo "done $b $(stat -c %s $f) -> $(stat -c %s $OUT/$b) bytes"
    else
        echo "FAILED $b"
        rm -f $OUT/.$b.tmp
        return 1
    fi
}
export -f compress_one

ls ${IN}/*.nc | xargs -P ${SLURM_CPUS_PER_TASK:-16} -I{} bash -c 'compress_one {} '$OUT \
    || { echo "compression failed for ${CDIR}"; exit 1; }

nin=$(ls ${IN}/*.nc | wc -l)
nout=$(ls ${OUT}/*.nc | wc -l)
[ "$nin" -eq "$nout" ] || { echo "file count mismatch: $nin in, $nout out"; exit 1; }
tot() { ls -l $1/*.nc | awk '{s+=$5} END {printf "%.2f GB", s/1e9}'; }
echo "size before: $(tot $IN)  after: $(tot $OUT)"

source /global/cfs/cdirs/fanssie/users/hoffman2/mambaforge/etc/profile.d/conda.sh
conda activate isschecker

ismip7-compliance-checker --source-path ${OUT} --variable-list ismip7

date
