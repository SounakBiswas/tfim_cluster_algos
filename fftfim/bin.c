#include<stdio.h>
#include"global.h"

void bin(double energy, double energy2, double sigmax, double struc_stat, double s1100_stat, double s11pp_stat, double s2200_stat, double s22pp_stat, double s110p_stat, double s220p_stat, double s1200_stat, double s120p_stat, double s12pp_stat, double struc_et, double s1100_et, double s11pp_et, double s2200_et, double s22pp_et, double s110p_et, double s220p_et, double s1200_et, double s120p_et, double s12pp_et, double psipsi_et, double psipsi_stat)


{
  FILE *binf, *cumf, *histf,*clustf,*histinitf;
  int i;

  static long num_call_bin=0;

  static double energy_bin    ;
  static double energy2_bin   ;
  static double sigmax_bin;
  static double s1100_stat_bin;
  static double s11pp_stat_bin;
  static double s2200_stat_bin;
  static double s22pp_stat_bin;
  static double s110p_stat_bin;
  static double s220p_stat_bin;
  static double s1200_stat_bin;
  static double s12pp_stat_bin;
  static double s120p_stat_bin;
  static double struc_stat_bin;
  static double s1100_et_bin  ;
  static double s11pp_et_bin  ;
  static double s2200_et_bin  ;
  static double s22pp_et_bin  ;
  static double s110p_et_bin  ;
  static double s220p_et_bin  ;
  static double s1200_et_bin  ;
  static double s12pp_et_bin  ;
  static double s120p_et_bin  ;
  static double struc_et_bin  ;
  static double psipsi_et_bin;
  static double psipsi_stat_bin;
  

  if(!(num_call_bin % binsize))
  {
  energy_bin    =0.0;
  energy2_bin   =0.0;
  sigmax_bin    =0.0;
  s1100_stat_bin=0.0;
  s11pp_stat_bin=0.0;
  s2200_stat_bin=0.0;
  s22pp_stat_bin=0.0;
  s110p_stat_bin=0.0;
  s220p_stat_bin=0.0;
  s1200_stat_bin=0.0;
  s12pp_stat_bin=0.0;
  s120p_stat_bin=0.0;
  struc_stat_bin=0.0;
  psipsi_stat_bin=0.0;
  s1100_et_bin  =0.0;
  s11pp_et_bin  =0.0;
  s2200_et_bin  =0.0;
  s22pp_et_bin  =0.0;
  s110p_et_bin  =0.0;
  s220p_et_bin  =0.0;
  s1200_et_bin  =0.0;
  s12pp_et_bin  =0.0;
  s120p_et_bin  =0.0;
  struc_et_bin  =0.0;
  psipsi_et_bin  =0.0;

  }

  num_call_bin++;	

  //incrementing bin variables
  energy_bin+=energy;
  energy2_bin+=energy2;
  sigmax_bin+=sigmax;
  s1100_stat_bin+=s1100_stat;
  s11pp_stat_bin+=s11pp_stat;
  s2200_stat_bin+=s2200_stat;
  s22pp_stat_bin+=s22pp_stat;
  s110p_stat_bin+=s110p_stat;
  s220p_stat_bin+=s220p_stat;
  s1200_stat_bin+=s1200_stat;
  s12pp_stat_bin+=s12pp_stat;
  s120p_stat_bin+=s120p_stat;
  struc_stat_bin+=struc_stat;
  psipsi_stat_bin+=psipsi_stat;
  s1100_et_bin+=s1100_et;
  s11pp_et_bin+=s11pp_et;
  s2200_et_bin+=s2200_et;
  s22pp_et_bin+=s22pp_et;
  s110p_et_bin+=s110p_et;
  s220p_et_bin+=s220p_et;
  s1200_et_bin+=s1200_et;
  s12pp_et_bin+=s12pp_et;
  s120p_et_bin+=s120p_et;
  struc_et_bin+=struc_et;
  psipsi_et_bin+=psipsi_et;



  //incrementing av variables
  energy_av+=energy;
  energy2_av+=energy2;
  sigmax_av+=sigmax;
  s1100_stat_av+=s1100_stat;
  s11pp_stat_av+=s11pp_stat;
  s2200_stat_av+=s2200_stat;
  s22pp_stat_av+=s22pp_stat;
  s110p_stat_av+=s110p_stat;
  s220p_stat_av+=s220p_stat;
  s1200_stat_av+=s1200_stat;
  s12pp_stat_av+=s12pp_stat;
  s120p_stat_av+=s120p_stat;
  struc_stat_av+=struc_stat;
  psipsi_stat_av+=psipsi_stat;
  s1100_et_av+=s1100_et;
  s11pp_et_av+=s11pp_et;
  s2200_et_av+=s2200_et;
  s22pp_et_av+=s22pp_et;
  s110p_et_av+=s110p_et;
  s220p_et_av+=s220p_et;
  s1200_et_av+=s1200_et;
  s12pp_et_av+=s12pp_et;
  s120p_et_av+=s120p_et;
  struc_et_av+=struc_et;
  psipsi_et_av+=psipsi_et;

  if(n_measure%5000==0)
  {
    cumf=fopen(cum_op_fname,"a");
    fprintf(cumf,"%li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le " ,
        n_measure,
  energy_av/((double)n_measure),
  energy2_av/((double)n_measure),
  sigmax_av/((double)n_measure),
  struc_stat_av/((double)n_measure),
  psipsi_stat_av/((double)n_measure),
  s1100_stat_av/((double)n_measure),
  s11pp_stat_av/((double)n_measure),
  s2200_stat_av/((double)n_measure),
  s22pp_stat_av/((double)n_measure),
  s110p_stat_av/((double)n_measure),
  s220p_stat_av/((double)n_measure),
  s1200_stat_av/((double)n_measure),
  s12pp_stat_av/((double)n_measure),
  s120p_stat_av/((double)n_measure),
  struc_et_av/((double)n_measure),
  psipsi_et_av/((double)n_measure),
  s1100_et_av/((double)n_measure),
  s11pp_et_av/((double)n_measure),
  s2200_et_av/((double)n_measure),
  s22pp_et_av/((double)n_measure),
  s110p_et_av/((double)n_measure),
  s220p_et_av/((double)n_measure),
  s1200_et_av/((double)n_measure),
  s12pp_et_av/((double)n_measure),
  s120p_et_av/((double)n_measure));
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
    fprintf(binf,"%li %li %li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le" ,
        completed_bins,
        n_measure,
        num_call_bin,
        energy_bin/((double)binsize),
        energy2_bin/((double)binsize),
        sigmax_bin/((double)binsize),
        struc_stat_bin/((double)binsize),
        psipsi_stat_bin/((double)binsize),
        s1100_stat_bin/((double)binsize),
        s11pp_stat_bin/((double)binsize),
        s2200_stat_bin/((double)binsize),
        s22pp_stat_bin/((double)binsize),
        s110p_stat_bin/((double)binsize),
        s220p_stat_bin/((double)binsize),
        s1200_stat_bin/((double)binsize),
        s12pp_stat_bin/((double)binsize),
        s120p_stat_bin/((double)binsize),
        struc_et_bin/((double)binsize),
        psipsi_et_bin/((double)binsize),
        s1100_et_bin/((double)binsize),
        s11pp_et_bin/((double)binsize),
        s2200_et_bin/((double)binsize),
        s22pp_et_bin/((double)binsize),
        s110p_et_bin/((double)binsize),
        s220p_et_bin/((double)binsize),
        s1200_et_bin/((double)binsize),
        s12pp_et_bin/((double)binsize),
        s120p_et_bin/((double)binsize));
    fprintf(binf,"\n");
    fclose(binf);



  }


  if(n_measure%(50000)==0){
    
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
     fprintf(histinitf,"%d\t%.16e\t%.16e\n",i,histinit[i],(double)histinit[i]/((double)num_cluster));
  fclose(histinitf);
  }

}
