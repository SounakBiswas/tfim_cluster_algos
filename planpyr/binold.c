#include<stdio.h>
#include"global.h"

void bin(double energy,double sigmax_q_int,double sigmaz_q_int,double sigmaz_q_eq, double sigmaz_0_int, double sigmaz_0_eq, double psistarpsi_et_lby2, double psistarpsi_et_lby3, double psistarpsi_et_lby6, double psistarpsi_stat_lby2, double psistarpsi_stat_lby3, double psistarpsi_stat_lby6, double psi2starpsi2_et_lby2, double psi2starpsi2_et_lby3, double psi2starpsi2_et_lby6, double psi2starpsi2_stat_lby2, double psi2starpsi2_stat_lby3, double psi2starpsi2_stat_lby6, double psi3starpsi3_et_lby2, double psi3starpsi3_et_lby3, double psi3starpsi3_et_lby6, double psi3starpsi3_stat_lby2, double psi3starpsi3_stat_lby3, double psi3starpsi3_stat_lby6, double psistarpsi_est_lby2, double psistarpsi_est_lby3, double psistarpsi_est_lby6, double psistarpsi_est2_lby2, double psistarpsi_est2_lby3, double psistarpsi_est2_lby6, double psistarpsi_est3_lby2, double psistarpsi_est3_lby3, double psistarpsi_est3_lby6, double phase_psi)


{
  FILE *binf, *cumf;

  static long num_call_bin=0;

  static double  energy_bin;
  static double sigmax_q_int_bin;
  static double sigmaz_q_int_bin;
  static double sigmaz_q_eq_bin;
  static double sigmaz_0_int_bin;
  static double sigmaz_0_eq_bin;


  static double psistarpsi_et_lby2_bin,psistarpsi_et_lby3_bin,psistarpsi_et_lby6_bin;
  static double psistarpsi_stat_lby2_bin,psistarpsi_stat_lby3_bin,psistarpsi_stat_lby6_bin;
  static double psi2starpsi2_et_lby2_bin,psi2starpsi2_et_lby3_bin,psi2starpsi2_et_lby6_bin;
  static double psi2starpsi2_stat_lby2_bin,psi2starpsi2_stat_lby3_bin,psi2starpsi2_stat_lby6_bin;
  static double psi3starpsi3_et_lby2_bin,psi3starpsi3_et_lby3_bin,psi3starpsi3_et_lby6_bin;
  static double psi3starpsi3_stat_lby2_bin,psi3starpsi3_stat_lby3_bin,psi3starpsi3_stat_lby6_bin;
  static double psistarpsi_est_lby2_bin,psistarpsi_est_lby3_bin,psistarpsi_est_lby6_bin;
  static double psistarpsi_est2_lby2_bin,psistarpsi_est2_lby3_bin,psistarpsi_est2_lby6_bin;
  static double psistarpsi_est3_lby2_bin,psistarpsi_est3_lby3_bin,psistarpsi_est3_lby6_bin;
  static double phase_psi_bin;



  //initialise bin variables

  if(!(num_call_bin % binsize))
  {
    energy_bin=0.0;
    sigmax_q_int_bin=0.0;
    sigmaz_q_int_bin=0.0;
    sigmaz_q_eq_bin=0.0;
    sigmaz_0_int_bin=0.0;
    sigmaz_0_eq_bin=0.0;

    psistarpsi_et_lby2_bin=0.0; psistarpsi_et_lby3_bin=0.0; psistarpsi_et_lby6_bin=0.0;
    psistarpsi_stat_lby2_bin=0.0; psistarpsi_stat_lby3_bin=0.0; psistarpsi_stat_lby6_bin=0.0;
    psi2starpsi2_et_lby2_bin=0.0; psi2starpsi2_et_lby3_bin=0.0; psi2starpsi2_et_lby6_bin=0.0;
    psi2starpsi2_stat_lby2_bin=0.0; psi2starpsi2_stat_lby3_bin=0.0; psi2starpsi2_stat_lby6_bin=0.0;
    psi3starpsi3_et_lby2_bin=0.0; psi3starpsi3_et_lby3_bin=0.0; psi3starpsi3_et_lby6_bin=0.0;
    psi3starpsi3_stat_lby2_bin=0.0; psi3starpsi3_stat_lby3_bin=0.0; psi3starpsi3_stat_lby6_bin=0.0;
    psistarpsi_est_lby2_bin=0.0; psistarpsi_est_lby3_bin=0.0; psistarpsi_est_lby6_bin=0.0;
    psistarpsi_est2_lby2_bin=0.0; psistarpsi_est2_lby3_bin=0.0; psistarpsi_est2_lby6_bin=0.0;
    psistarpsi_est3_lby2_bin=0.0; psistarpsi_est3_lby3_bin=0.0; psistarpsi_est3_lby6_bin=0.0;

    phase_psi_bin=0.0;

  }

  num_call_bin++;	

  //incrementing bin variables
  energy_bin += energy;
  sigmax_q_int_bin+=sigmax_q_int;
  sigmaz_q_int_bin+=sigmaz_q_int;
  sigmaz_q_eq_bin+=sigmaz_q_eq;
  sigmaz_0_int_bin+=sigmaz_0_int;
  sigmaz_0_eq_bin+=sigmaz_0_eq;

  psistarpsi_et_lby2_bin += psistarpsi_et_lby2;
  psistarpsi_et_lby3_bin += psistarpsi_et_lby3;
  psistarpsi_et_lby6_bin += psistarpsi_et_lby6;
  psistarpsi_stat_lby2_bin += psistarpsi_stat_lby2;
  psistarpsi_stat_lby3_bin += psistarpsi_stat_lby3;
  psistarpsi_stat_lby6_bin += psistarpsi_stat_lby6;
  psi2starpsi2_et_lby2_bin += psi2starpsi2_et_lby2;
  psi2starpsi2_et_lby3_bin += psi2starpsi2_et_lby3;
  psi2starpsi2_et_lby6_bin += psi2starpsi2_et_lby6;
  psi2starpsi2_stat_lby2_bin += psi2starpsi2_stat_lby2;
  psi2starpsi2_stat_lby3_bin += psi2starpsi2_stat_lby3;
  psi2starpsi2_stat_lby6_bin += psi2starpsi2_stat_lby6;
  psi3starpsi3_et_lby2_bin += psi3starpsi3_et_lby2;
  psi3starpsi3_et_lby3_bin += psi3starpsi3_et_lby3;
  psi3starpsi3_et_lby6_bin += psi3starpsi3_et_lby6;
  psi3starpsi3_stat_lby2_bin += psi3starpsi3_stat_lby2;
  psi3starpsi3_stat_lby3_bin += psi3starpsi3_stat_lby3;
  psi3starpsi3_stat_lby6_bin += psi3starpsi3_stat_lby6;
  psistarpsi_est_lby2_bin += psistarpsi_est_lby2;
  psistarpsi_est_lby3_bin += psistarpsi_est_lby3;
  psistarpsi_est_lby6_bin += psistarpsi_est_lby6;
  psistarpsi_est2_lby2_bin += psistarpsi_est2_lby2;
  psistarpsi_est2_lby3_bin += psistarpsi_est2_lby3;
  psistarpsi_est2_lby6_bin += psistarpsi_est2_lby6;
  psistarpsi_est3_lby2_bin += psistarpsi_est3_lby2;
  psistarpsi_est3_lby3_bin += psistarpsi_est3_lby3;
  psistarpsi_est3_lby6_bin += psistarpsi_est3_lby6;
  phase_psi_bin += phase_psi;




  //incrementing av variables
  energy_av += energy;
  sigmax_q_int_av+=sigmax_q_int;
  sigmaz_q_int_av+=sigmaz_q_int;
  sigmaz_q_eq_av+=sigmaz_q_eq;
  sigmaz_0_int_av+=sigmaz_0_int;
  sigmaz_0_eq_av+=sigmaz_0_eq;

  psistarpsi_et_lby2_av += psistarpsi_et_lby2;
  psistarpsi_et_lby3_av += psistarpsi_et_lby3;
  psistarpsi_et_lby6_av += psistarpsi_et_lby6;
  psistarpsi_stat_lby2_av += psistarpsi_stat_lby2;
  psistarpsi_stat_lby3_av += psistarpsi_stat_lby3;
  psistarpsi_stat_lby6_av += psistarpsi_stat_lby6;
  psi2starpsi2_et_lby2_av += psi2starpsi2_et_lby2;
  psi2starpsi2_et_lby3_av += psi2starpsi2_et_lby3;
  psi2starpsi2_et_lby6_av += psi2starpsi2_et_lby6;
  psi2starpsi2_stat_lby2_av += psi2starpsi2_stat_lby2;
  psi2starpsi2_stat_lby3_av += psi2starpsi2_stat_lby3;
  psi2starpsi2_stat_lby6_av += psi2starpsi2_stat_lby6;
  psi3starpsi3_et_lby2_av += psi3starpsi3_et_lby2;
  psi3starpsi3_et_lby3_av += psi3starpsi3_et_lby3;
  psi3starpsi3_et_lby6_av += psi3starpsi3_et_lby6;
  psi3starpsi3_stat_lby2_av += psi3starpsi3_stat_lby2;
  psi3starpsi3_stat_lby3_av += psi3starpsi3_stat_lby3;
  psi3starpsi3_stat_lby6_av += psi3starpsi3_stat_lby6;
  psistarpsi_est_lby2_av += psistarpsi_est_lby2;
  psistarpsi_est_lby3_av += psistarpsi_est_lby3;
  psistarpsi_est_lby6_av += psistarpsi_est_lby6;
  psistarpsi_est2_lby2_av += psistarpsi_est2_lby2;
  psistarpsi_est2_lby3_av += psistarpsi_est2_lby3;
  psistarpsi_est2_lby6_av += psistarpsi_est2_lby6;
  psistarpsi_est3_lby2_av += psistarpsi_est3_lby2;
  psistarpsi_est3_lby3_av += psistarpsi_est3_lby3;
  psistarpsi_est3_lby6_av += psistarpsi_est3_lby6;
  phase_psi_av += phase_psi;


  if(n_measure%5000==0)
  {
    cumf=fopen(cum_op_fname,"a");
    fprintf(cumf,"%li %.16le %.16le %.16le %.16le %.16le %.16le " ,
        n_measure,
        energy_av/((double)n_measure),
        sigmax_q_int_av/((double)n_measure),
        sigmaz_q_int_av/((double)n_measure),
        sigmaz_q_eq_av/((double)n_measure),
        sigmaz_0_int_av/((double)n_measure),
        sigmaz_0_eq_av/((double)n_measure));
    fprintf(cumf,"\n");
    fclose(cumf);
    
    cumf=fopen(cum_op_local_fname,"a");
    fprintf(cumf,"%li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le ",
       n_measure,
       psistarpsi_et_lby2_av/((double)n_measure),
       psistarpsi_et_lby3_av/((double)n_measure),
       psistarpsi_et_lby6_av/((double)n_measure),
       psistarpsi_stat_lby2_av/((double)n_measure),
       psistarpsi_stat_lby3_av/((double)n_measure),
       psistarpsi_stat_lby6_av/((double)n_measure),
       psi2starpsi2_et_lby2_av/((double)n_measure),
       psi2starpsi2_et_lby3_av/((double)n_measure),
       psi2starpsi2_et_lby6_av/((double)n_measure),
       psi2starpsi2_stat_lby2_av/((double)n_measure),
       psi2starpsi2_stat_lby3_av/((double)n_measure),
       psi2starpsi2_stat_lby6_av/((double)n_measure),
       psi3starpsi3_et_lby2_av/((double)n_measure),
       psi3starpsi3_et_lby3_av/((double)n_measure),
       psi3starpsi3_et_lby6_av/((double)n_measure),
       psi3starpsi3_stat_lby2_av/((double)n_measure),
       psi3starpsi3_stat_lby3_av/((double)n_measure),
       psi3starpsi3_stat_lby6_av/((double)n_measure),
       psistarpsi_est_lby2_av/((double)n_measure),
       psistarpsi_est_lby3_av/((double)n_measure),
       psistarpsi_est_lby6_av/((double)n_measure),
       psistarpsi_est2_lby2_av/((double)n_measure),
       psistarpsi_est2_lby3_av/((double)n_measure),
       psistarpsi_est2_lby6_av/((double)n_measure),
       psistarpsi_est3_lby2_av/((double)n_measure),
       psistarpsi_est3_lby3_av/((double)n_measure),
       psistarpsi_est3_lby6_av/((double)n_measure),
       phase_psi_av/((double)n_measure));
   fprintf(cumf,"\n");
   fclose(cumf);

       



  }//n_measure%5000==0


  if(num_call_bin % binsize == 0)
  {
    completed_bins++;
    binf=fopen(bin_op_fname,"a");
    fprintf(binf,"%li %li %li %.16le %.16le %.16le %.16le %.16le %.16le " ,
        completed_bins,
        n_measure,
        num_call_bin,
        energy_bin/((double)binsize),
        sigmax_q_int_bin/((double)binsize),
        sigmaz_q_int_bin/((double)binsize),
        sigmaz_q_eq_bin/((double)binsize),
        sigmaz_0_int_bin/((double)binsize),
        sigmaz_0_eq_bin/((double)binsize));
    fprintf(binf,"\n");
    fclose(binf);

    binf=fopen(bin_op_local_fname,"a");
    fprintf(binf,"%li %li %li %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le %.16le ",
       completed_bins,
       n_measure,
       num_call_bin,
       psistarpsi_et_lby2_bin/((double)binsize),
       psistarpsi_et_lby3_bin/((double)binsize),
       psistarpsi_et_lby6_bin/((double)binsize),
       psistarpsi_stat_lby2_bin/((double)binsize),
       psistarpsi_stat_lby3_bin/((double)binsize),
       psistarpsi_stat_lby6_bin/((double)binsize),
       psi2starpsi2_et_lby2_bin/((double)binsize),
       psi2starpsi2_et_lby3_bin/((double)binsize),
       psi2starpsi2_et_lby6_bin/((double)binsize),
       psi2starpsi2_stat_lby2_bin/((double)binsize),
       psi2starpsi2_stat_lby3_bin/((double)binsize),
       psi2starpsi2_stat_lby6_bin/((double)binsize),
       psi3starpsi3_et_lby2_bin/((double)binsize),
       psi3starpsi3_et_lby3_bin/((double)binsize),
       psi3starpsi3_et_lby6_bin/((double)binsize),
       psi3starpsi3_stat_lby2_bin/((double)binsize),
       psi3starpsi3_stat_lby3_bin/((double)binsize),
       psi3starpsi3_stat_lby6_bin/((double)binsize),
       psistarpsi_est_lby2_bin/((double)binsize),
       psistarpsi_est_lby3_bin/((double)binsize),
       psistarpsi_est_lby6_bin/((double)binsize),
       psistarpsi_est2_lby2_bin/((double)binsize),
       psistarpsi_est2_lby3_bin/((double)binsize),
       psistarpsi_est2_lby6_bin/((double)binsize),
       psistarpsi_est3_lby2_bin/((double)binsize),
       psistarpsi_est3_lby3_bin/((double)binsize),
       psistarpsi_est3_lby6_bin/((double)binsize),
       phase_psi_bin/((double)binsize));
   fprintf(binf,"\n");
   fclose(binf);


  }

}
