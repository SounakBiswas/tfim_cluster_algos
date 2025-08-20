#! /bin/bash

for t in 0.1000 0.2000 0.3000 0.4000 0.5000 0.6000
do
for h in 0.2000 0.4000 0.6000 0.8000
#for h in 1.0000
do
for size in 2
#for size in 60 72
do
for j in 1.0000
do
for i in `seq 1`
do


cat <<END_OF_PROGRAM > L${size}j${j}t${t}h${h}s${i}.pbs
#!/bin/sh
# The following line specifies the maximum cpu utilization
#PBS -l walltime=72:00:00
# The following line merges the stdout and stderr together
#PBS -j oe
#PBS -l mem=2gb
# The following line specifies the name of the job
#PBS -N k${size}${t}${h}
    job=L${size}j${j}t${t}h${h}s${i}
cd \${PBS_O_WORKDIR}
#########################################################################

echo \`hostname\` \`date\` >> ./trial\$job
(time ./\$job.out) >> ./trial\$job
echo \`date\` >> ./trial\$job

cd \${PBS_O_WORKDIR}
date >> ./trial\$job
echo Chain ended at \`date\` >> ./trial\$job
rm ./\$job.out
exit 0

END_OF_PROGRAM


done
done
done
done
done
