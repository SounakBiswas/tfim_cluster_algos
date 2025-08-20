#! /bin/sh
SEED=17
RANDOM=$SEED
for t in 0.1
do
for h in 0.3000 
#for h in 1.0000
do
for size in 6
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
