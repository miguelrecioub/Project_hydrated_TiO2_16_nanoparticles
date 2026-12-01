#!/bin/bash
#$ -N gulp_1616_100
#$ -q iqtc04.q
#$ -pe smp 12
#$ -S /bin/bash
#$ -cwd
#$ -o test.out
#$ -e test.err
##$ -M @gmail.com

# Load the modules needed
. /etc/profile
module load gulp/5.2_gcc_ompi

export PATH=$PATH:/home/g4asola/TFG_Alex_Sola/ff_database
module load /home/g4asola/TFG_Alex_Sola/ff_database

# Copy inputs and files needed to the directory where the jobs will run
export DIR=$PWD
cd $TMPDIR/
cp $DIR/* .

# Run the job
export OMP_NUM_THREADS=1
ulimit -l unlimited

mpirun -np 12 gulp < 16_16_100.gin > 16_16_100.gout

# Copy the results to our home directory

cp -r *  $DIR/

