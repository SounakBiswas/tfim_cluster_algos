#! /bin/sh
#ulimit -s unlimited
####### energy using column 4 of file 1
./op_maxerr_l1.sh 6 1 
cp op_maxerr.dat l_opcalc1.dat

<<COMM1
####### sigmax_q_int using column 5 of file 1

./op_maxerr_l1.sh 5 1
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### sigmaz_q_int

./op_maxerr_l1.sh 6 1
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### sigmaz_q_eq

./op_maxerr_l1.sh 7 1
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### sigmaz_0_int

./op_maxerr_l1.sh 8 1
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### sigmaz_0_eq

./op_maxerr_l1.sh 9 1
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat
####### 

./op_maxerr_l1.sh 10 1
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 11 1
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 
./op_maxerr_l1.sh 4 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 5 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 6 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 7 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 8 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 9 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 10 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 11 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 12 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 13 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 14 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat

####### 

./op_maxerr_l1.sh 15 2
awk '{print $4,$5}' op_maxerr.dat > temp.dat
paste -d' ' l_opcalc1.dat temp.dat > temp2.dat 
mv temp2.dat l_opcalc1.dat
rm temp.dat
COMM1
########## the end
rm op_maxerr.dat
rm binder_jackerr.dat
