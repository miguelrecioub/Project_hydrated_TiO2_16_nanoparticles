#!/bin/bash
#$ -N velo_autocorr_1600
#$ -q iqtc09.q
#$ -pe smp 16
#$ -S /bin/bash
#$ -cwd
#$ -o test.out
#$ -e test.err
##$ -M @gmail.com

# Load the modules needed
. /etc/profile
module load libra/5.4.0
source activate libra

./velo_autocorr CV00_300.xyz tio216_00_300 1 1000 700 0.001

