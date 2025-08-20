#include "global.h"
#include<stdio.h>
#include "stdlib.h"

void bin_alt()


{
  FILE *binaf, *cumaf;
  int i;
  static long num_call_bin=0;
  static double dtet1_bin=0.0; 
  static double dtet2_bin=0.0; 
  static double dgamma_bin=0.0; 
  static double dmtet1_bin=0.0; 
  static double dmtet2_bin=0.0; 
  static double dmgamma_bin=0.0; 
  static double flips_bin=0.0; 
  static double mflips_bin=0.0;



  if(!(num_call_bin % binsize))
  {
   dtet1_bin=0.0; 
   dtet2_bin=0.0; 
   dgamma_bin=0.0; 
   dmtet1_bin=0.0; 
   dmtet2_bin=0.0; 
   dmgamma_bin=0.0; 
   flips_bin=0.0; 
   mflips_bin=0.0;

}





  

  num_call_bin++;	
  dmtet1=abs(dtet1);
  dmtet2=abs(dtet2);
  dmgamma=abs(dgamma);

  //incrementing bin variables
   dtet1_bin  +=   dtet1;  
   dtet2_bin  +=   dtet2;  
   dgamma_bin +=  dgamma; 
   dmtet1_bin +=  dmtet1; 
   dmtet2_bin +=  dmtet2; 
   dmgamma_bin+= dmgamma;
   flips_bin  +=   flips;  
   mflips_bin +=  mflips; 

  //incrementing av variables
   dtet1_av  +=   dtet1;  
   dtet2_av  +=   dtet2;  
   dgamma_av +=  dgamma; 
   dmtet1_av +=  dmtet1; 
   dmtet2_av +=  dmtet2; 
   dmgamma_av+= dmgamma;
   flips_av  +=   flips;  
   mflips_av +=  mflips; 

  if(n_measure%5000==0)
  {
    cumaf=fopen(cuma_op_fname,"a");
    fprintf(cumaf,"%li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le " ,
        n_measure,
       dtet1_av  /((double)n_measure),  
       dtet2_av  /((double)n_measure),  
       dgamma_av /((double)n_measure), 
       dmtet1_av /((double)n_measure), 
       dmtet2_av /((double)n_measure), 
       dmgamma_av/((double)n_measure),
       flips_av  /((double)n_measure),  
       mflips_av /((double)n_measure));
    fprintf(cumaf,"\n");
    fclose(cumaf);


  }//n_measure%5000==0

  if(num_call_bin % binsize == 0)
  {
    completed_bins++;
    binaf=fopen(bina_op_fname,"a");
    fprintf(binaf,"%li %li %li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le " ,
        completed_bins,
        n_measure,
        num_call_bin,
        dtet1_bin  /((double)binsize),  
        dtet2_bin  /((double)binsize),  
        dgamma_bin /((double)binsize), 
        dmtet1_bin /((double)binsize), 
        dmtet2_bin /((double)binsize), 
        dmgamma_bin/((double)binsize),
        flips_bin  /((double)binsize),  
        mflips_bin /((double)binsize));
    fprintf(binaf,"\n");
    fclose(binaf);



  }



}
