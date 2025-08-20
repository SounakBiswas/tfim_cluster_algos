#include<stdio.h>
#include"global.h"

void bin(double energy, double energy2, double sx, double tet1, double tet2, double sz_stat, double *szl_stat, double sz_et, double *szl_et)


{
  FILE *binf, *cumf, *histf,*clustf,*histinitf;
  int i;

  static long num_call_bin=0;

  static double  energy_bin;
  static double  energy2_bin;
  static double sz_stat_bin;
  static double sz_et_bin;
  static double sx_bin;
  static double szl_stat_bin[4];
  static double szl_et_bin[4]  ;
  static double tet1_bin;
  static double tet2_bin;



  if(!(num_call_bin % binsize))
  {
    energy_bin=0.0;
    energy2_bin=0.0;
sz_stat_bin=0;
sz_et_bin=0;
sx_bin=0.0;
tet1_bin=0.0;
tet2_bin=0.0;
for(i=0;i<4;i++){
szl_stat_bin[i]=0;
szl_et_bin[i]=0;

}





  }

  num_call_bin++;	

  //incrementing bin variables
  energy_bin += energy;
  energy2_bin += energy2;
  tet1_bin+=tet1;
  tet2_bin+=tet2;

  sz_stat_bin += sz_stat;

  sz_et_bin += sz_et;
sx_bin+=sx;
for(i=0;i<4;i++){
szl_stat_bin[i]+=szl_stat[i];
szl_et_bin[i]+=szl_et[i];
}



  //incrementing av variables
  energy_av += energy;
  energy2_av += energy2;
  sz_stat_av += sz_stat;
  sz_et_av += sz_et;
  tet1_av+=tet1;
  tet2_av+=tet2;
sx_av+=sx;
for(i=0;i<4;i++){
szl_stat_av[i]+=szl_stat[i];
szl_et_av[i]+=szl_et[i];
}

  if(n_measure%5000==0)
  {
    cumf=fopen(cum_op_fname,"a");
    fprintf(cumf,"%li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le " ,
        n_measure,
        energy_av/((double)n_measure),
        energy2_av/((double)n_measure),
        sx_av/((double)n_measure),
        tet1_av/((double)n_measure),
        tet2_av/((double)n_measure),
        sz_stat_av/((double)n_measure),
        sz_et_av/((double)n_measure),
        szl_stat_av[0]/((double)n_measure),      
        szl_stat_av[1]/((double)n_measure),      
        szl_stat_av[2]/((double)n_measure),      
        szl_stat_av[3]/((double)n_measure),      
        szl_et_av[0]/((double)n_measure),      
        szl_et_av[1]/((double)n_measure),      
        szl_et_av[2]/((double)n_measure),      
        szl_et_av[3]/((double)n_measure));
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
    fprintf(binf,"%li %li %li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le " ,
        completed_bins,
        n_measure,
        num_call_bin,
        energy_bin/((double)binsize),
        energy2_bin/((double)binsize),
        sx_bin/((double)binsize),
        tet1_bin/((double)binsize),
        tet2_bin/((double)binsize),
        sz_stat_bin/((double)binsize),
        sz_et_bin/((double)binsize),
        szl_stat_bin[0]/((double)binsize),      
        szl_stat_bin[1]/((double)binsize),      
        szl_stat_bin[2]/((double)binsize),      
        szl_stat_bin[3]/((double)binsize),      
        szl_et_bin[0]/((double)binsize),      
        szl_et_bin[1]/((double)binsize),      
        szl_et_bin[2]/((double)binsize),      
        szl_et_bin[3]/((double)binsize));
    fprintf(binf,"\n");
    fclose(binf);



  }


  if(n_measure%(max_mc_step/6)==0){


    clustf=fopen(clusterst_fname,"w"); 
    hist_clust_size[N_CLUST_HIST_BINS-1]+=hist_clust_size[N_CLUST_HIST_BINS]; 
    hist_clust_size[N_CLUST_HIST_BINS]=0;
    for(i=0;i<(N_CLUST_HIST_BINS);i++) 
	fprintf(clustf,"%d\t%.15e\n",i,(((double)hist_clust_size[i])/((double)num_cluster))); 
      
    fclose(clustf); 
  histinitf=fopen(histinit_fname,"w");
   for(i=0;i<4000;i+=1)
     fprintf(histinitf,"%d\t%.16e\n",i,histinit[i]);
  fclose(histinitf);
  }

}
