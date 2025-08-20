#! /bin/bash

#for t in 0.1000 0.1500 0.2000 0.3000 0.4000
#for t in 0.0100 0.0200 0.0300 0.0400
for t in 0.0050
do
#for h in 0.5000 
for h in 0.4000 0.4400 0.4800 0.5200 0.5400 0.5600 0.6000 0.6400 0.6600 0.7200
#for h in 1.0000
do
for size in 16 
#for size in 60 72
do
for i in `seq 10`
do
cat  ./outfiles2/s${i}binopL${size}j1.0000t${t}h${h} >>./binmerge/binopL${size}j1.0000t${t}h${h}
done 
done
done
done
