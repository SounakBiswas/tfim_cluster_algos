    job=L6
##################################################################
n=0
while [ "$n" -eq "0" ] 
do 
echo `hostname` `date` >> ./trial$job
./$job.out >> trial$job
echo `date` >> ./trial$job

if test -e stopfile$job
then
   date >> ./trial$job
   echo Chain ended at `date` >> ./trial$job
   rm ./$job.out
   n=1
fi
done

echo "done"
exit 0

