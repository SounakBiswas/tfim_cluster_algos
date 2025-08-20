#include<stdio.h>
#include<math.h>
#include"global.h"

void set_const_val(void)
{
  char file_path[120];
  int ext;
  //parameters
  max_wolffmove=1;
  frac_wolff=0;

 root3by2=sqrt(3)*0.5;
  pi=M_PI;
  piby2=pi/2;
 
  //*************************
  max_mc_step = MAX_MC_STEP;
  max_w_step = MAX_W_STEP;
  numberofbins = NUMBEROFBINS;
  totalmcsteps = TOTALMCSTEPS;
  binsize = BINSIZE;

  tau_max = TAU_MAX;
  //***************************

  nsites=NSITES;
  nbonds=NBONDS;
  ndiagops=NDIAGOPS;
  lx=LX;ly=LY;
  initialstate=INITIALSTATE;
  temp=TEMP;
  beta=1.0/temp;
  h=H;
  jp=JP;


  //filenames
  ext=45;
  sprintf(file_path,"./outfiles_new/s%d",NUM);

  sprintf(bin_op_fname,"%sbinopL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  sprintf(cum_op_fname,"%scumopL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  sprintf(bin_op_local_fname,"%sbinlocalL%ij%.4lft%.4lfh%.lf",file_path,lx,jp,temp,H);

  sprintf(cum_op_local_fname,"%scumlocalL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  sprintf(auto_fname,"%sautocorrL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  sprintf(clusterst_fname,"%sclusterstL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  sprintf(histinit_fname,"%sinitL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  sprintf(save_fname,"%ssavL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  sprintf(param_fname,"%sparamL%ij%.4lft%.4lfh%.4lf",file_path,lx,jp,temp,H);

  return;
}

