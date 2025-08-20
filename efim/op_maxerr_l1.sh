#! /bin/sh
>op_temp.dat
>op_temp1.dat
>op_maxerr.dat
>op_in.dat


op=$1 #op is the column of the op for which binder is desired.
f_no=$2 #f_no is the file which contains the desired colunm


f1=binop
f2=binlocal

###################################################


for h in 0.8000
do

for lat in 36 48 60 72 84 
do

#for t in  0.0500 0.1000 0.1500 0.1850 0.1900 0.1950 0.2000 0.2050 0.2100 0.2150 0.0.4150 0.4200 0.4250 0.4500 0.5000 0.5500 0.6000

#for t in 0.4150 0.4151 0.4152 0.4152 0.4153 0.4154 0.4155 0.4156 0.4157 0.4158 0.4160 0.4162 0.4163 0.4165 0.4166 0.4169 0.4172 0.4175 0.4180 0.4185 0.4190 0.4195 0.4200 0.4210 0.4220 0.4230 0.4240 0.4250 0.4260 0.4280 0.4300 0.4350 0.4400 0.4450 0.4500 0.4550 0.4600 0.4700 0.4800 0.4900 0.5000 0.5100 0.5200 0.5300 0.5400 0.5500 0.5600 0.5700 0.5800 0.5900 0.6000
for t in 0.0500
do


awk -v var1=$op '{print $var1}' $(eval "echo \$f"$f_no)L${lat}j1.0000t${t}h${h}  > op_in.dat

length=$(eval "wc -l < op_in.dat")

nbins=$((length))

sed -e "s/#NBINS#/$nbins/g" op_maxerr_gen.c > op_maxerr.c
##sed -e "s/#BINSIZE#/$binsize/g" temp.c > opcalc.c

#rm temp.c

gcc op_maxerr.c -lm

./a.out

rm op_maxerr.c

cat op_out.dat >> op_temp.dat

awk -v var1=$lat -v var2=$t -v var3=$h '{print var1,var2,var3,$1,$2}' op_temp.dat >> op_temp1.dat

rm op_in.dat
rm op_out.dat
rm op_temp.dat
done

cat op_temp1.dat >> op_temp2.dat
echo "" >> op_temp2.dat
echo "" >> op_temp2.dat
rm op_temp1.dat
done

cat op_temp2.dat >> op_maxerr.dat
#echo "" >> op_maxerr.dat
#echo "" >> op_maxerr.dat
rm op_temp2.dat
done




#cat << END_OF_PROGRAM > pl.p
#set terminal postscript eps size 3.5,2.62 enhanced color font 'Helvetica,20' linewidth 2
#set key title "binder_cumulant"
#set xlabel "no of bins"
#set ylabel "binder_c2dotc2"
#set output "binder.eps"
#pl "binder.dat" u 0:1:2 w errorlines title "L32", "binder.dat" u 0:3:4 w errorlines title "L48","binder.dat" u 0:5:6 w errorlines title "L64"
#END_OF_PROGRAM
#gnuplot pl.p
#convert -flatten -density 500 binder.eps binder.png
#rm foo.dat pl.p a.out

rm a.out

#echo 'done'


