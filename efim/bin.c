#include<stdio.h>
#include"global.h"

void bin(double energy, double energy2, double sigmax, double psipsi_stat,  double psipsi_lby2_stat,   double psipsi_eq,  double psipsi_lby2_eq,double sxx_stat,double sxxlby2_stat,double cos4phi,double s00_stat, double s00lby2_stat, double spp_stat, double spplby2_stat, double s00_eq, double s00lby2_eq, double spp_eq, double spplby2_eq )


{
  FILE *binf, *cumf, *histf,*clustf,*histinitf;
  int i;

  static long num_call_bin=0;

  static double  energy_bin;
  static double  energy2_bin;
  static double psipsi_stat_bin;
  static double psipsi_lby2_stat_bin;
  static double psipsi_eq_bin  ;
  static double psipsi_lby2_eq_bin  ;
  static double cos4phi_bin  ;
  static double s00_stat_bin;
  static double s00lby2_stat_bin;
  static double spp_stat_bin;
  static double spplby2_stat_bin;
  static double s00_eq_bin  ;
  static double s00lby2_eq_bin  ;
  static double spp_eq_bin  ;
  static double spplby2_eq_bin  ;
  static double sxxlby2_stat_bin;
  static double sxx_stat_bin;
  static double sigmax_bin;
  //printf("bin %f %f %f\n",energy,energy2,psipsi_stat);


  if(!(num_call_bin % binsize))
  {
    energy_bin=0.0;
    energy2_bin=0.0;
psipsi_stat_bin=0;
psipsi_lby2_stat_bin=0;
psipsi_eq_bin=9;
psipsi_lby2_eq_bin=0;
cos4phi_bin=0;
s00_stat_bin=0;
s00lby2_stat_bin=0;
spp_stat_bin=0;
spplby2_stat_bin=0;
s00_eq_bin=9;
s00lby2_eq_bin=0;
spp_eq_bin=0;
spplby2_eq_bin=0;
  sxxlby2_stat_bin=0;
  sxx_stat_bin=0;
  sigmax_bin=0;




  }

  num_call_bin++;	

  //incrementing bin variables
  energy_bin += energy;
  energy2_bin += energy2;
  sigmax_bin +=sigmax;

  psipsi_stat_bin += psipsi_stat;
  psipsi_lby2_stat_bin += psipsi_lby2_stat;

  psipsi_eq_bin += psipsi_eq;
  psipsi_lby2_eq_bin += psipsi_lby2_eq;
  sxxlby2_stat_bin+=sxxlby2_stat;
  sxx_stat_bin+=sxx_stat;

  cos4phi_bin += cos4phi;

  s00_stat_bin += s00_stat;
  s00lby2_stat_bin += s00lby2_stat;
  spp_stat_bin += spp_stat;
  spplby2_stat_bin += spplby2_stat;

  s00_eq_bin += s00_eq;
  s00lby2_eq_bin += s00lby2_eq;
  spp_eq_bin += spp_eq;

  //incrementing av variables
  energy_av += energy;
  energy2_av += energy2;
  sigmax_av += sigmax;
  psipsi_stat_av += psipsi_stat;
  psipsi_lby2_stat_av += psipsi_lby2_stat;

  psipsi_eq_av += psipsi_eq;
  psipsi_lby2_eq_av += psipsi_lby2_eq;
  cos4phi_av += cos4phi;
  sxxlby2_stat_av+=sxxlby2_stat;
  sxx_stat_av+=sxx_stat;


  s00_stat_av += s00_stat;
  s00lby2_stat_av += s00lby2_stat;
  spp_stat_av += spp_stat;
  spplby2_stat_av += spplby2_stat;

  s00_eq_av += s00_eq;
  s00lby2_eq_av += s00lby2_eq;
  spp_eq_av += spp_eq;
  spplby2_eq_av += spplby2_eq;

  if(n_measure%5000==0)
  {
    cumf=fopen(cum_op_fname,"a");
    fprintf(cumf,"%li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le " ,
        n_measure,
        energy_av/((double)n_measure),
        energy2_av/((double)n_measure),
        sigmax_av/((double)n_measure),
        psipsi_stat_av/((double)n_measure),
        psipsi_lby2_stat_av/((double)n_measure),        
        psipsi_eq_av/((double)n_measure),
        psipsi_lby2_eq_av/((double)n_measure),
        sxx_stat_av/((double)n_measure),
        sxxlby2_stat_av/((double)n_measure),
        s00_stat_av/((double)n_measure),
        spp_stat_av/((double)n_measure),        
        s00_eq_av/((double)n_measure),
        spp_eq_av/((double)n_measure),
        s00lby2_stat_av/((double)n_measure),      
        spplby2_stat_av/((double)n_measure),        
        s00lby2_eq_av/((double)n_measure),
        spplby2_eq_av/((double)n_measure),
        cos4phi_av/((double)n_measure));
    fprintf(cumf,"\n");
    fclose(cumf);


  }//n_measure%5000==0

  if(n_measure%(max_mc_step/6)==0){


    clustf=fopen(clusterst_fname,"w"); 
    hist_clust_size[N_CLUST_HIST_BINS-1]+=hist_clust_size[N_CLUST_HIST_BINS]; 
    hist_clust_size[N_CLUST_HIST_BINS]=0;
    for(i=0;i<(N_CLUST_HIST_BINS);i++) 
      if(hist_clust_size[i]!=0){ 
	fprintf(clustf,"%d\t%.15e\n",i,(((double)hist_clust_size[i])/((double)num_cluster))); 
      }
    fclose(clustf); 
  histinitf=fopen(histinit_fname,"w");
   for(i=0;i<2000;i+=1)
     fprintf(histinitf,"%d\t%.16e\n",i,histinit[i]);
  fclose(histinitf);
  }

  if(num_call_bin % binsize == 0)
  {
    completed_bins++;
    binf=fopen(bin_op_fname,"a");
    fprintf(binf,"%li %li %li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le " ,
        completed_bins,
        n_measure,
        num_call_bin,
        energy_bin/((double)binsize),
        energy2_bin/((double)binsize),
        sigmax_bin/((double)binsize),
        psipsi_stat_bin/((double)binsize),
        psipsi_lby2_stat_bin/((double)binsize),        
        psipsi_eq_bin/((double)binsize),
        psipsi_lby2_eq_bin/((double)binsize),
        sxx_stat_bin/((double)binsize),
        sxxlby2_stat_bin/((double)binsize),
        s00_stat_bin/((double)binsize),
        spp_stat_bin/((double)binsize),        
        s00_eq_bin/((double)binsize),
        spp_eq_bin/((double)binsize),
        s00lby2_stat_bin/((double)binsize),      
        spplby2_stat_bin/((double)binsize),        
        s00lby2_eq_bin/((double)binsize),
        spplby2_eq_bin/((double)binsize),
        cos4phi_bin/((double)binsize));
    fprintf(binf,"\n");
    fclose(binf);



  }


  if(n_measure%(max_mc_step/6)==0){
    
   histf=fopen(hist_fname,"w");
   for(i=0;i<189;i++)
     fprintf(histf,"%i %le\n",i,(double)hist_phase[i]/((double)n_measure));

   fclose(histf);


    clustf=fopen(clusterst_fname,"w"); 
    hist_clust_size[N_CLUST_HIST_BINS-1]+=hist_clust_size[N_CLUST_HIST_BINS]; 
    hist_clust_size[N_CLUST_HIST_BINS]=0;
    for(i=0;i<(N_CLUST_HIST_BINS);i++) 
	fprintf(clustf,"%d\t%.15e\n",i,(((double)hist_clust_size[i])/((double)num_cluster))); 
      
    fclose(clustf); 
  histinitf=fopen(histinit_fname,"w");
   for(i=0;i<2000;i+=1)
     fprintf(histinitf,"%d\t%.16e\n",i,histinit[i]);
  fclose(histinitf);
  }

}
