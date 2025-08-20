#! /bin/sh
SEED=17
RANDOM=$SEED

#for t in 0.0100 0.0200 0.0300 0.0400
#for t in 0.0050
for i in `seq 1`
do
for t in  0.1000 0.2000 0.3000 0.4000 0.5000 0.6000
#for t in 0.0050
do
for h in 0.2000 0.4000 0.6000 0.8000
#for h in 0.4000 0.4400 0.4800 0.5200 0.5400 0.5600 0.6000 0.6400 0.6600 0.7200
do
for size in 2
#for size in 16 
#for size in 60 72
do
for j in 1.0000
do


sed -e "s/#LX#/${size}/g" gen_global.h > foo1.h 
sed -e "s/#J#/${j}/g" foo1.h > foo2.h
sed -e "s/#T#/${t}/g" foo2.h > foo3.h
sed -e "s/#H#/${h}/g" foo3.h > foo4.h
sed -e "s/#SEED#/${RANDOM}/g" foo4.h > foo5.h
sed -e "s/#NUM#/${i}/g" foo5.h > global.h
rm foo1.h foo2.h foo3.h foo4.h foo5.h

sed -e "s/#LX#/${size}/g" gen_compile.sh > foo1.h 
sed -e "s/#J#/${j}/g" foo1.h > foo2.h
sed -e "s/#T#/${t}/g" foo2.h > foo3.h
sed -e "s/#H#/${h}/g" foo3.h > foo4.h
sed -e "s/#SEED#/${i}/g" foo4.h > compile.sh
rm foo1.h foo2.h foo3.h foo4.h

chmod 777 compile.sh
./compile.sh

#nohup ./L${size}j${j}t${t}h${h}.out &
qsub L${size}j${j}t${t}h${h}s${i}.pbs


done
done
done
done
done

