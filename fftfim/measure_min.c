#include"global.h"
#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#define  next_nbr(ii,jj,xx,yy)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx)
  void auto_corr(double,double, double, double, double);

void  bin( double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double, double); 


void measure()
{
  double energy_conf;
  double energy2_conf;
  double fac=beta/(((double)n_niop*(double)(n_niop+1.0)));
  double fac1=beta/((double)(n_niop));
  double beta2=beta*beta;
  int p_counter; //index of current niop
  int last_flip;
  int n_flip[nsites];
  int last_nio;
  int nflips=0;
  double onebynsites=1.0/nsites;


  double phase_psi_conf;

double s1100_stat_conf;
double s11pp_stat_conf;
double s2200_stat_conf;
double s22pp_stat_conf;

double s110p_stat_conf;
double s220p_stat_conf;
double s1200_stat_conf;
double s120p_stat_conf;
double s12pp_stat_conf;

double struc_stat_conf;

double s1100_et_conf;
double s11pp_et_conf;
double s2200_et_conf;
double s22pp_et_conf;

double s110p_et_conf;
double s220p_et_conf;
double s1200_et_conf;
double s120p_et_conf;
double s12pp_et_conf;
double struc_et_conf;
double psipsi_et_conf;
double psipsi_stat_conf;

double repsi_p,impsi_p;
double repsi_sumrp,impsi_sumrp;

double sigmax_conf;

  /* Variables/Buffers to be sent to bin*****/



  /***Other Buffers,for static guys*******/
  double s10_sumrp,s20_sumrp,s1p_sumrp,s2p_sumrp;// summed over r, at a particular time slice
  /*************************/
  double s10_p,s20_p,s1p_p,s2p_p;// summed over r, at a particular time slice
  int i,j,k,p; 
  p_counter=last_flip=0;
  /*Initialization of Buffers*****/
  n_measure++;
  energy_conf=-(double)n_niop/beta;
  /******/
  energy2_conf=0;
  double repsi,impsi;
  if(n_niop>1)
    energy2_conf=(double)n_niop*(n_niop-1.0)/(beta2);
  int site,sign;
  /*Initialization of Feeders*/
  s10_p=s20_p=s1p_p=s2p_p=0;
  s10_sumrp=s20_sumrp=s1p_sumrp=s2p_sumrp=0;
  repsi_p=impsi_p=0;
  repsi_sumrp=impsi_sumrp=0;
  
  int sitex,sitey;
  int signx,signy;

  
  double struc_sumrp=0;
  for (j=0;j<ly;j++){
    if(j%2)
      sign=-1;
    else
      sign=1;
    for (i=0;i<lx;i++){
      site=i+j*lx;
      sitex=next_nbr(i,j,1,0);
      sitey=next_nbr(i,j,0,1);
      signx=(i%2==0)?1:-1;
      signy=(j%2==0)?1:-1;
      repsi_p+=sigma[site]*costheta[sublat[site]];
      impsi_p+=sigma[site]*sintheta[sublat[site]];
      if (i%2) {
        s20_p+=sigma[site];
        s2p_p+=sigma[site]*sign;

      }
      else{
        s10_p+=sigma[site];
        s1p_p+=sigma[site]*sign;

      }

      last_flip=n_flip[site]=0;
    }
  }

  /**Pass through the operator  string to add to buffers*/
  double change;
  s1100_et_conf=0.0;
  s11pp_et_conf=0.0;
  s2200_et_conf=0.0;
  s22pp_et_conf=0.0;
  
  s110p_et_conf=0.0;
  s220p_et_conf=0.0;
  s1200_et_conf=0.0;
  s120p_et_conf=0.0;
  s12pp_et_conf=0.0;
psipsi_et_conf=0.0;
  int old,new;
  n_flipop=0;
  for(p=0;p<opstr_l;p++){
    if(opstr[p]!=-1){
      p_counter++;
      last_nio=p; }
    if(opstr[p]>=nplaqsandsites){
      nflips++;

      s1100_et_conf+=(p_counter-last_flip)*(s10_p*s10_p);
      s11pp_et_conf+=(p_counter-last_flip)*(s1p_p*s1p_p);
      s2200_et_conf+=(p_counter-last_flip)*(s20_p*s20_p);
      s22pp_et_conf+=(p_counter-last_flip)*(s2p_p*s2p_p);
      
      s110p_et_conf+=(p_counter-last_flip)*(s10_p*s1p_p);
      s220p_et_conf+=(p_counter-last_flip)*(s20_p*s2p_p);
      s1200_et_conf+=(p_counter-last_flip)*(s10_p*s20_p);
      s12pp_et_conf+=(p_counter-last_flip)*(s1p_p*s2p_p);
      s120p_et_conf+=(p_counter-last_flip)*(s10_p*s2p_p+s1p_p*s20_p);

      struc_et_conf+=(p_counter-last_flip)*(s1p_p+s2p_p)*(s1p_p+s2p_p);
      psipsi_et_conf+=(p_counter-last_flip)*(repsi_p*repsi_p+impsi_p*impsi_p);



      s10_sumrp+=(p_counter-last_flip)*s10_p;   
      s1p_sumrp+=(p_counter-last_flip)*s1p_p;   
      s20_sumrp+=(p_counter-last_flip)*s20_p;   
      s2p_sumrp+=(p_counter-last_flip)*s2p_p;   
      repsi_sumrp+=(p_counter-last_flip)*repsi_p;   
      impsi_sumrp+=(p_counter-last_flip)*impsi_p;   
 
      struc_sumrp+=(p_counter-last_flip)*(s1p_p+s2p_p);
      /*******************/ 
      last_flip=p_counter;
      n_flipop++;
      site=(opstr[p]-nplaqs)%nsites;
      n_flip[site]++;
      /* Editing the feeders*/
      i=site%lx;
      j=site/lx;
      signx=(i%2==0)?1:-1;
      signy=(j%2==0)?1:-1;
      sitex=next_nbr(i,j,1,0);
      sitey=next_nbr(i,j,0,1);
      sitex=next_nbr(i,j,-1,0);
      sitey=next_nbr(i,j,0,-1);
      repsi_p+=-2*sigma[site]*costheta[sublat[site]];
      impsi_p+=-2*sigma[site]*sintheta[sublat[site]];
      
      if(j%2)
        sign=-1;
      else
        sign=1;
      if (i%2){
        s20_p+= -2*sigma[site];
        s2p_p+= -2*sigma[site]*sign;

      }
      else{
        s10_p+= -2*sigma[site];
        s1p_p+= -2*sigma[site]*sign;
      }



      //feeders for global qtys
      //propagate the spin state
      sigma[site]*=-1;



    }

  }
  /***Addition to the buffer at the end of opstring*******/
  if(opstr[last_nio]<nplaqsandsites){

    s1100_et_conf+=(p_counter-last_flip)*(s10_p*s10_p);
    s11pp_et_conf+=(p_counter-last_flip)*(s1p_p*s1p_p);
    s2200_et_conf+=(p_counter-last_flip)*(s20_p*s20_p);
    s22pp_et_conf+=(p_counter-last_flip)*(s2p_p*s2p_p);
    psipsi_et_conf+=(p_counter-last_flip)*(repsi_p*repsi_p+impsi_p*impsi_p);

    struc_et_conf+=(p_counter-last_flip)*(s1p_p+s2p_p)*(s1p_p+s2p_p);
    
    s110p_et_conf+=(p_counter-last_flip)*(s10_p*s1p_p);
    s220p_et_conf+=(p_counter-last_flip)*(s20_p*s2p_p);
    s1200_et_conf+=(p_counter-last_flip)*(s10_p*s20_p);
    s12pp_et_conf+=(p_counter-last_flip)*(s1p_p*s2p_p);
    s120p_et_conf+=(p_counter-last_flip)*(s10_p*s2p_p+s1p_p*s20_p);

    s10_sumrp+=(p_counter-last_flip)*s10_p;   
    s1p_sumrp+=(p_counter-last_flip)*s1p_p;   
    s20_sumrp+=(p_counter-last_flip)*s20_p;   
    s2p_sumrp+=(p_counter-last_flip)*s2p_p;   
    repsi_sumrp+=(p_counter-last_flip)*repsi_p;   
    impsi_sumrp+=(p_counter-last_flip)*impsi_p;   
    struc_sumrp+=(p_counter-last_flip)*(s1p_p+s2p_p);

  }
  /*Final loop over sites to get the equaltime operators,the fake quantities, and also do the work for sigmax correlator*/
  

  if(fabs(repsi_sumrp)>0.00000001)
    phase_psi_conf=atan2(impsi_sumrp,repsi_sumrp);
  else
   phase_psi_conf=copysign(piby2,impsi_sumrp)*copysign(1.0,repsi_sumrp);
  //getchar();
  hist_phase[(int)((phase_psi_conf+pi)*30.0)]++;

  s1100_stat_conf=s1100_et_conf+(s10_sumrp*s10_sumrp);
  s11pp_stat_conf=s11pp_et_conf+(s1p_sumrp*s1p_sumrp);
  s2200_stat_conf=s2200_et_conf+(s20_sumrp*s20_sumrp);
  s22pp_stat_conf=s22pp_et_conf+(s2p_sumrp*s2p_sumrp);
  s110p_stat_conf=s110p_et_conf+(s10_sumrp*s1p_sumrp);
  s220p_stat_conf=s220p_et_conf+(s20_sumrp*s2p_sumrp);
  s1200_stat_conf=s1200_et_conf+(s10_sumrp*s20_sumrp);
  s12pp_stat_conf=s12pp_et_conf+(s1p_sumrp*s2p_sumrp);
  s120p_stat_conf=s120p_et_conf+(s10_sumrp*s2p_sumrp+s1p_sumrp*s20_sumrp);
  struc_stat_conf=struc_et_conf+(struc_sumrp*struc_sumrp);
  psipsi_stat_conf=psipsi_et_conf+(repsi_sumrp*repsi_sumrp+impsi_sumrp*impsi_sumrp);
  
  



  s1100_stat_conf=s1100_stat_conf*onebynsites*onebynsites*fac;
  s11pp_stat_conf=s11pp_stat_conf*onebynsites*onebynsites*fac;
  s2200_stat_conf=s2200_stat_conf*onebynsites*onebynsites*fac;
  s22pp_stat_conf=s22pp_stat_conf*onebynsites*onebynsites*fac;
  s110p_stat_conf=s110p_stat_conf*onebynsites*onebynsites*fac;
  s220p_stat_conf=s220p_stat_conf*onebynsites*onebynsites*fac;
  s1200_stat_conf=s1200_stat_conf*onebynsites*onebynsites*fac;
  s12pp_stat_conf=s12pp_stat_conf*onebynsites*onebynsites*fac;
  s120p_stat_conf=s120p_stat_conf*onebynsites*onebynsites*fac;
  struc_stat_conf=struc_stat_conf*onebynsites*onebynsites*fac;
  psipsi_stat_conf=psipsi_stat_conf*onebynsites*onebynsites*fac;



  s1100_et_conf=s1100_et_conf*onebynsites*onebynsites*fac1;
  s11pp_et_conf=s11pp_et_conf*onebynsites*onebynsites*fac1;
  s2200_et_conf=s2200_et_conf*onebynsites*onebynsites*fac1;
  s22pp_et_conf=s22pp_et_conf*onebynsites*onebynsites*fac1;
  s110p_et_conf=s110p_et_conf*onebynsites*onebynsites*fac1;
  s220p_et_conf=s220p_et_conf*onebynsites*onebynsites*fac1;
  s1200_et_conf=s1200_et_conf*onebynsites*onebynsites*fac1;
  s12pp_et_conf=s12pp_et_conf*onebynsites*onebynsites*fac1;
  s120p_et_conf=s120p_et_conf*onebynsites*onebynsites*fac1;
  struc_et_conf=struc_et_conf*onebynsites*onebynsites*fac1;
  psipsi_et_conf=psipsi_et_conf*onebynsites*onebynsites*fac1;
  sigmax_conf=(double)nflips/(1.0*h*nsites);


  auto_corr(sigmax_conf,psipsi_et_conf,psipsi_stat_conf, s1200_stat_conf, s120p_stat_conf);
bin(energy_conf,energy2_conf,sigmax_conf,struc_stat_conf,s1100_stat_conf, s11pp_stat_conf, s2200_stat_conf, s22pp_stat_conf, s110p_stat_conf, s220p_stat_conf, s1200_stat_conf, s120p_stat_conf, s12pp_stat_conf, struc_et_conf,s1100_et_conf, s11pp_et_conf, s2200_et_conf, s22pp_et_conf, s110p_et_conf, s220p_et_conf, s1200_et_conf, s120p_et_conf, s12pp_et_conf,psipsi_et_conf,psipsi_stat_conf);

  return;


}


