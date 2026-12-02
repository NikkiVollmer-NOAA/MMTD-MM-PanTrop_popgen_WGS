#!/bin/bash
#SBATCH --job-name=iqtree_mt
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --array=1-2          # 1 = coding (main tree), 2 = complete (control region as its own partition)
#SBATCH --output=/scratch2/nvollmer/analysis/mtDNA/tree/%x.%A.%a.out
#SBATCH --error=/scratch2/nvollmer/analysis/mtDNA/tree/%x.%A.%a.err

# Step 4: maximum-likelihood mitogenome trees (IQ-TREE), 179 sequences:
#   final 154 + 4 Pacific S. attenuata, 16 S. frontalis, 2 S. longirostris,
#   3 Stenoninae outgroups (Cunha et al. 2011: JF681038.1 Steno, JF681039.1 / JF681040.1 Sotalia).
# Settings:
#   -p             partitions with linked branch lengths, each partition its own rate
#   -m MFP+MERGE   ModelFinder (BIC) per partition, merging partitions that fit the same model
#   -B 1000 -bnni  ultrafast bootstrap, with NNI optimisation to reduce overconfident support
#   -alrt 1000     SH-aLRT test
#   -o             root on the three Stenoninae outgroups
#   --seed         reproducible run
# Inputs from mtDNA_07_add_outgroups.sh and mtDNA_06_tree_inputs.py. Requires the user conda env "iqtree".

DIR=/scratch2/nvollmer/analysis/mtDNA/tree
if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then SET=coding; else SET=complete; fi

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate iqtree
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
[ -n "$IQ" ] || { echo "ERROR: IQ-TREE not found in env iqtree"; exit 1; }
echo "IQ-TREE binary: $IQ"; $IQ --version | head -2

ALN=$DIR/tree179_${SET}.fasta
PART=$DIR/partitions_${SET}.nex
[ -s $ALN ] && [ -s $PART ] || { echo "ERROR: missing $ALN or $PART"; exit 1; }
echo "input: $(grep -c '>' $ALN) sequences; partitions: $(grep -c charset $PART)"

$IQ -s $ALN -p $PART -m MFP+MERGE \
    -B 1000 -bnni -alrt 1000 \
    -o JF681038.1,JF681039.1,JF681040.1 \
    -T AUTO --threads-max $SLURM_CPUS_PER_TASK \
    --seed 20261202 \
    --prefix $DIR/iqtree_${SET}
echo "exit status: $?"
conda deactivate
