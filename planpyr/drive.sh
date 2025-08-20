#! /bin/sh
SEED=17
RANDOM=$SEED
for t in 0.0400 0.2000
do
for h in 0.5000 0.3000
#for h in 1.0000
do
for size in 16 24 
do


sed -e "s/#LX#/${size}/g" cmerge.c > foo1.c 
sed -e "s/#T#/${t}/g" foo1.c > foo2.c
sed -e "s/#H#/${h}/g" foo2.c > run.c
rm foo1.c foo2.c
gcc run.c -lm
./a.out


done
done
done
