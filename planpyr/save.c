#include <stdio.h>
#include "global.h"
#include<stdlib.h>
#include "mt19937ar.h"
void read_saved_file(unsigned long *mc_step_l)
{
  FILE *inf;
  int i;
  inf=fopen(save_fname,"r");
  fscanf(inf,"%lu %lu %li %li %llu ",&totalmcsteps,mc_step_l,&n_measure,&completed_bins,&opstr_l);
  fscanf(inf,"\n");
  //read state of system
  opstr=(int *)malloc(opstr_l*sizeof(int));
  divider=(int *)malloc(opstr_l*sizeof(int));
  for(i=0;i<opstr_l;i++)fscanf(inf,"%i ",(opstr+i));{
  fscanf(inf,"\n");
  printf("%d",i);
  }
  for(i=0;i<nsites;i++)fscanf(inf,"%i ",&sigma[i]);
  fscanf(inf,"\n");
  fscanf(inf,"%llu ",&n_niop); 
  fscanf(inf,"\n");
  fscanf(inf,"%llu ",&n_triagop); 
  fscanf(inf,"\n");
  //read variable buffers
  fscanf(inf,"%le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le ",&energy_av,&energy2_av,&sigmax_q_stat_av,&sigmaz_q_stat_av,&sigmaz_q_stat2_av,&sigmaz_q_et_av,&sigmaz_0_stat_av,&sigmaz_0_et_av,&kai_q_class_av,&kai_q_class2_av,&psistarpsi_et_lby2_av,&psistarpsi_et_lby3_av,&psistarpsi_et_lby6_av,&psistarpsi_stat_lby2_av,&psistarpsi_stat_lby3_av,&psistarpsi_stat_lby6_av,&tautau_et_lby2_av,&tautau_et_lby3_av,&tautau_et_lby6_av,&tautau_stat_lby2_av,&tautau_stat_lby3_av,&tautau_stat_lby6_av,&psistarpsi_est_lby2_av,&psistarpsi_est_lby3_av,&psistarpsi_est_lby6_av,&psi2starpsi2_est_lby2_av,&psi2starpsi2_est_lby3_av,&psi2starpsi2_est_lby6_av,&psi3starpsi3_est_lby2_av,&psi3starpsi3_est_lby3_av,&psi3starpsi3_est_lby6_av,&tautau_est_lby2_av,&tautau_est_lby3_av,&tautau_est_lby6_av,&psi3tau_est_lby2_av,&psi3tau_est_lby3_av,&psi3tau_est_lby6_av,&phase_psi_av,&repsi_av,&impsi_av);
  fscanf(inf,"\n");

  if(totalmcsteps>=MAX_W_STEP){
    take_stat_bool=1;
    hist_clust_size=(unsigned long long int *)malloc((N_CLUST_HIST_BINS+1)*sizeof(unsigned long long int));
    for(i=0;i<=N_CLUST_HIST_BINS;i++) fscanf(inf,"%llu ",&hist_clust_size[i]);
  }
  fscanf(inf,"\n");
  fscanf(inf,"%llu ",&num_cluster);
  fscanf(inf,"\n");
  //read internal state of random number "mersenne twister"
  for(i=N;i;i--)fscanf(inf,"%lu ",&mt[i-1]);
  fscanf(inf,"\n");
  fscanf(inf,"%i ",&mti);
  fscanf(inf,"\n");

  fclose(inf);
  return;
}

void write_saved_file(unsigned long mc_step)
{
  FILE *outf;
  int i;
  outf=fopen(save_fname,"w");
  fprintf(outf,"%lu %lu %li %li %llu ",totalmcsteps,mc_step,n_measure,completed_bins,opstr_l);
  fprintf(outf,"\n");
  //write state of site
  for(i=0;i<opstr_l;i++)fprintf(outf,"%i ",opstr[i]);
  fprintf(outf,"\n");
  for(i=0;i<nsites;i++)fprintf(outf,"%i ",sigma[i]);
  fprintf(outf,"\n");
  fprintf(outf,"%llu ",n_niop);
  fprintf(outf,"\n"); 
  fprintf(outf,"%llu ",n_triagop); 
  fprintf(outf,"\n"); 

  //write variable buffers
  fprintf(outf,"%le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le %le ",energy_av,energy2_av,sigmax_q_stat_av,sigmaz_q_stat_av,sigmaz_q_stat2_av,sigmaz_q_et_av,sigmaz_0_stat_av,sigmaz_0_et_av,kai_q_class_av,kai_q_class2_av,psistarpsi_et_lby2_av,psistarpsi_et_lby3_av,psistarpsi_et_lby6_av,psistarpsi_stat_lby2_av,psistarpsi_stat_lby3_av,psistarpsi_stat_lby6_av,tautau_et_lby2_av,tautau_et_lby3_av,tautau_et_lby6_av,tautau_stat_lby2_av,tautau_stat_lby3_av,tautau_stat_lby6_av,psistarpsi_est_lby2_av,psistarpsi_est_lby3_av,psistarpsi_est_lby6_av,psi2starpsi2_est_lby2_av,psi2starpsi2_est_lby3_av,psi2starpsi2_est_lby6_av,psi3starpsi3_est_lby2_av,psi3starpsi3_est_lby3_av,psi3starpsi3_est_lby6_av,tautau_est_lby2_av,tautau_est_lby3_av,tautau_est_lby6_av,psi3tau_est_lby2_av,psi3tau_est_lby3_av,psi3tau_est_lby6_av,phase_psi_av,repsi_av,impsi_av);
  fprintf(outf,"\n");
  if(totalmcsteps>=MAX_W_STEP)
    for(i=0;i<=N_CLUST_HIST_BINS;i++) fprintf(outf,"%llu ",hist_clust_size[i]);
  fprintf(outf,"\n");
  fprintf(outf,"%llu ",num_cluster);
  fprintf(outf,"\n");
  //write internal state of random number "mersenne twister""
  for(i=N;i;i--)fprintf(outf,"%lu ",mt[i-1]); 
  fprintf(outf,"\n");
  fprintf(outf,"%i ",mti);
  fprintf(outf,"\n");

  fclose(outf);
  return;
}

