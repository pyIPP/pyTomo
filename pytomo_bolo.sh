#!/bin/bash
module purge
# module load defaults
export MKL_NUM_THREADS=1
export openblas_get_num_threads=1
export OMP_NUM_THREADS=1
export NUM_THREADS=1
export C_INCLUDE_PATH=$C_INCLUDE_PATH:/fusion/projects/codes/pytomo/SuiteSparse/lib/ 
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/fusion/projects/codes/pytomo/SuiteSparse/CHOLMOD/Include/
export C_INCLUDE_PATH=$C_INCLUDE_PATH:/fusion/projects/codes/pytomo/SuiteSparse/include/
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/fusion/projects/codes/pytomo/SuiteSparse/lib/ 
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/fusion/projects/codes/pytomo/SuiteSparse/CHOLMOD/Lib/ 
export C_INCLUDE_PATH=$C_INCLUDE_PATH:/fusion/projects/codes/pytomo/SuiteSparse/CHOLMOD/Lib/ 
#export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/fusion/usc/opt/intel2018/compilers_and_libraries_2018.2.199/linux/compiler/lib/intel64_lin



export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/fusion/usc/opt/intel2020/intelpython3/lib/


module load omfit
module load intel 

echo "Start pyTOMO for bolometers as 'pytomo_bolo SHOT'"
cd /fusion/projects/codes/pytomo/
# bolometer defaults (lambda 0.2, -u 5 -d 5, no boundary, imgesson, 16 blocks) are in config.DIAGNOSTIC_DEFAULTS
python3 -m pytomo.pytomo -t D3D_BOLO -G "$@"
