#! /usr/bin/env bash
####  SBATCH preamble

#SBATCH -J bonsai_preprocess

#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=%x-%j.slurm.out

#SBATCH --nodes=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=123G
#SBATCH --time=8:00:00

#SBATCH --account=kykwan0
#SBATCH --partition=largemem
#SBATCH --qos=normal

####  End SBATCH preamble

module load python3.11-anaconda
source /nfs/turbo/umms-kykwan/projects/programs/Bonsai-data-representation/.venv-bonsai-scout/bin/activate

echo $PWD
# make a copy of the bonsai-provided config, and change the `data_folder` and `results_folder` to
# the Sanity and Bonsai results folders, respectively
# note absolute file paths. bonsai_scout_preprocess.py changes directory to the bonsai code location

# bigjob this because --take_all_genes will use a lot of memory
python /nfs/turbo/umms-kykwan/projects/programs/Bonsai-data-representation/bonsai_scout/bonsai_scout_preprocess.py \
    --results_folder /nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome/analysis/bonsai_clustering/bonsai_balanced/bonsai \
    --config_filepath /nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome/analysis/bonsai_clustering/bonsai_balanced/bonsai/local_bonsai_config.yaml \
    --take_all_genes True

deactivate