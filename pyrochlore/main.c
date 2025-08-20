#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"global.h"
#include<unistd.h>
#include"mt19937ar.h"
#include "time.h"
void makelinks();
void make_splits();
void can();
void wolff();
void do_diag(void);
void do_diag_withadjust(void);
void do_clust(void);
void make_lattice(void);
void set_const_val(void);
void do_initialisation(void);
void do_metropolis_ising(void);
void measure(void);
void canonical();
void bin_alt();
int main(){
  double t,t1,t2; t=0; // for time measurements
  unsigned long mc_step;
  char stoppingname[256];
  char histfilename[256];
  FILE *stop;
  int i,k,counter;
  set_const_val();
  make_lattice();
  sprintf(stoppingname,"stopfileL%ij%.4lft%.4lfh%.4lf",lx,jp,temp,H);
  /* Function below from unistd.h checks if file with name saved in save_fname exists. If it exists, then it is read to get all initialization information. Else it is assumed that the run is begining and all variables are initialized. So delete sav files from directory outfiles before running unless the run is a continuation of a previous monte-carlo chain. */

  do_initialisation();
  mc_step=0;


  if(mc_step > 0) 
    printf("run restarted after %lu steps\n",mc_step);

  for(;mc_step<(totalmcsteps);mc_step++)
  {
     for(i=0;i<nsites;i++)
       update[i]=(int)(genrand_real2()*3);
    if(mc_step < max_w_step){
      for(k=0;k<2;k++){
	ti=clock();
        do_diag_withadjust();
	tf=clock();
	t1+=(double)((tf-ti)/(1.0*CLOCKS_PER_SEC));
        wolfsteps=n_niop-n_siteop;
        makelinks();
	ti=clock();
        canonical();
	tf=clock();
	t2+=(double)((tf-ti)/(1.0*CLOCKS_PER_SEC));
	ti=clock();
        wolff();
	tf=clock();
	t3+=(double)((tf-ti)/(1.0*CLOCKS_PER_SEC));
        temp_gcount+=(wolfsteps)/(2.0*max_w_step);
      }
       max_wolffmove=(int)(wolffctr/frac_wolff);
    }

    else{
      for(k=0;k<2;k++){
	ti=clock();
        do_diag();
	tf=clock();
	t1+=(double)((tf-ti)/(1.0*CLOCKS_PER_SEC));
        wolfsteps=n_niop-n_siteop;
        makelinks();
	ti=clock();
        canonical();
	tf=clock();
	t2+=(double)((tf-ti)/(1.0*CLOCKS_PER_SEC));
	ti=clock();
        wolff();
	tf=clock();
	t3+=(double)((tf-ti)/(1.0*CLOCKS_PER_SEC));
      }
    }
    //printf("%d\n",mc_step);

    if(mc_step==(max_w_step-1)){
      printf("warmup completed with %lu steps\n",mc_step+1);
      hist_clust_size=(unsigned long long int*)malloc((N_CLUST_HIST_BINS+1)*sizeof(unsigned long long int));
      wolfsteps=(int)temp_gcount;
      max_wolffmove=(int)(wolffctr/frac_wolff);
      for(i=0;i<=N_CLUST_HIST_BINS;i++)
        hist_clust_size[i]=0;
      take_stat_bool=1;
    }



    if(mc_step > (max_w_step-1))
    {
      //	  checker();
      if((mc_step - max_w_step+1)%2 == 0)
        measure();

    }
    if(mc_step%20000==0)
    {
 FILE* tn;
  tn=fopen(param_fname,"w");
  fprintf(tn,"%d %d %d %f\n",num_cluster,wolfsteps,max_wolffmove,frac_wolff/wolffctr);
  fprintf(tn,"%e %e %e\n",t1,t2,t3);
  fclose(tn);

    }


  }	

  printf("done %li steps\n",totalmcsteps);

  free(opstr);
  free(divider);
  free(minority);
  free(hist_clust_size);
  
  /*  ******************* */

  return 0;
}



