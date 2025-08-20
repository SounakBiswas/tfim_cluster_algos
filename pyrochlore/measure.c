#include"global.h"
#include<math.h>
#include<stdio.h>
#include<stdlib.h>

//void bin(double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double);
void bin(double);


void measure()
{
  double energy;


  //double *resigmaz_q[NSITES];double *imsigmaz_q[NSITES];double *sigmaz_0[NSITES];double resigmax_q[NSITES];double imsigmax_q[NSITES],n_flip[NSITES];   /// allocate as pointers 

  //double repsi_stat[NSITES], impsi_stat[NSITES], repsi2_stat[NSITES], impsi2_stat[NSITES], repsi3_stat[NSITES], impsi3_stat[NSITES];

  //double resigmaz_q_eq,imsigmaz_q_eq,resigmaz_q_int,imsigmaz_q_int,resigmax_q_int,imsigmax_q_int,modsigmaz_q_int,modsigmaz_q_eq,modsigmaz_0_eq,modsigmaz_0_int,n_flip_tot,modsigmax_q_int,sigmaz_0_int,sigmaz_0_eq;

  //double psistarpsi_et_lby2,psistarpsi_et_lby4,psistarpsi_et_lby6;
  //double psistarpsi_stat_lby2,psistarpsi_stat_lby4,psistarpsi_stat_lby6;
  //double psi2starpsi2_et_lby2,psi2starpsi2_et_lby4,psi2starpsi2_et_lby6;
  //double psi2starpsi2_stat_lby2,psi2starpsi2_stat_lby4,psi2starpsi2_stat_lby6;
  //double psi3starpsi3_et_lby2,psi3starpsi3_et_lby4,psi3starpsi3_et_lby6;
  //double psi3starpsi3_stat_lby2,psi3starpsi3_stat_lby4,psi3starpsi3_stat_lby6;
  //double psistarpsi_est_lby2,psistarpsi_est_lby4,psistarpsi_est_lby6;
  //double psistarpsi_est2_lby2,psistarpsi_est2_lby4,psistarpsi_est2_lby6;
  //double psistarpsi_est3_lby2,psistarpsi_est3_lby4,psistarpsi_est3_lby6;
  //double phase_psi; 

  //double repsi_static, impsi_static;

  double fac,fac2;

  int i,j,p,site;
  int temp;


  n_measure++;

  energy=0.0; 

  //finding energy

  energy=-(double)n_niop/beta;



bin(energy);


return;


}


