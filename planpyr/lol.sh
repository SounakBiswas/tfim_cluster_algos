#! /bin/sh
SEED=17
RANDOM=$SEED

#for t in 0.0100 0.0200 0.0300 0.0400
for i in `seq 10`
do
for t in 0.0400 0.0800
do
for h in 0.5000
#for h in 1.0000
do
for size in 16 20 24 28 32
#for size in 60 72
do
for j in 1.0000
do


#chmod 777 compile.sh
#./compile.sh

#nohup ./L${size}j${j}t${t}h${h}.out &
#qsub L${size}j${j}t${t}h${h}s${i}.pbs

awk '{print $1,$6,$7}' ./outfiles_new/s${i}binopL${size}j${j}t${t}h${h}>> ./outfiles_new/bindatL${size}j${j}t${t}h${h}


done
done
done
done
done

