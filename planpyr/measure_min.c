#include"global.h"
#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#define  next_nbr(ii,jj,xx,yy)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx)

void  bin( double, double, double, double, double, double, double, double, double, double, double); 
void auto_corr(double,double, double, double, double);


void measure()
{
  double energy_conf;
  double energy2_conf;
  double fac=beta/((double)n_niop*(double)(n_niop+1.0));
  double fac1=1.0/((double)(n_niop));
  double beta2=beta*beta;
  double sx_conf;
  int p_counter; //index of current niop
  int last_flip;
  int n_flip[NBONDS];
  int last_nio;
  double onebynsites=1.0/nsites;

  double s00_stat_conf;
  double s00_et_conf;

  double spp_stat_conf;
  double spp_et_conf;

  double s00lby2_stat_conf;
  double s00lby2_et_conf;


  double spplby2_stat_conf;
  double spplby2_et_conf;

  double psi_stat_conf;
  double psi_et_conf;
  int bond;

  double phase_psi_conf;
  int a=0;
  int b=0;

  /* Variables/Buffers to be sent to bin*****/



  /***Other Buffers,for static guys*******/
  double s00_sumrp,spp_sumrp,s00lby2_sumrp,spplby2_sumrp;// summed over r, at a particular time slice
  /*************************/
  double s00_p,spp_p,s00lby2_p,spplby2_p;// summed over r, at a particular time slice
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
  int site,sitelby2,sitemlby2,sign,sign1;
  /*Initialization of Feeders*/
  s00_p=spp_p=s00lby2_p=spplby2_p=0;
  s00_sumrp=spp_sumrp=s00lby2_sumrp=spplby2_sumrp=0;
  int x,y;
  double s00_sump[NSITES];
  double spp_sump[NSITES];
  int last_change[NSITES];
  for (i=0;i<nsites;i++){
    x=i%lx;
    y=i/lx;
    site=next_nbr(x,y,lx/2,ly/2);
    sign=(x+y)%2==0?1:-1;
    spp_p+=sign*(sigma[2*i]-sigma[2*i+1]);
    s00_p+=0.5*(sigma[2*i]-sigma[2*i+1]);

    s00_sump[i]=0;
    spp_sump[i]=0;
    last_change[i]=0;


    spplby2_p+=(sigma[2*i]-sigma[2*i+1])*(sigma[2*site]-sigma[2*site+1]); // signs cancel
    s00lby2_p+=0.5*0.5*(sigma[2*i]-sigma[2*i+1])*(sigma[2*site]-sigma[2*site+1]);


    last_flip=n_flip[2*i]=n_flip[2*i+1]=0;
  }

  /**Pass through the operator  string to add to buffers*/
  double change;
  s00_et_conf=spp_et_conf=s00lby2_et_conf=spplby2_et_conf=0.0;
  s00_stat_conf=spp_stat_conf=s00lby2_stat_conf=spplby2_stat_conf=0.0;
  psi_et_conf=0.0;
  n_flipop=0;
  last_nio=-1;
  for(p=0;p<opstr_l;p++){
    if(opstr[p]!=-1){
      p_counter++;
      last_nio=p; }
    if(opstr[p]>=ndiagops){
      s00_et_conf+=(p_counter-last_flip)*(s00_p*s00_p);
      spp_et_conf+=(p_counter-last_flip)*(spp_p*spp_p);




      s00_sumrp+=(p_counter-last_flip)*s00_p;   
      spp_sumrp+=(p_counter-last_flip)*spp_p;   

      s00lby2_sumrp+=(p_counter-last_flip)*s00lby2_p;   
      spplby2_sumrp+=(p_counter-last_flip)*spplby2_p;   
      /*******************/ 
      last_flip=p_counter;
      n_flipop++;
      bond=(opstr[p]-ndiagops)%nbonds;
      site=bond/2;
      y=site/lx;
      x=site%lx;
      n_flip[bond]++;
      /* Editing the feeders*/
      if((x+y)%2==0)
        sign=+1;
      else
        sign=-1;

      if(bond%2==0)
        sign1=+1;
      else
        sign1=-1;

      s00_p+= -0.5*2*sigma[bond]*sign1;
      spp_p+= -2*sigma[bond]*sign*sign1;

      s00_sump[site]+=(p_counter-last_change[site])*0.5*(sigma[2*site]-sigma[2*site+1]);
      spp_sump[site]+=(p_counter-last_change[site])*sign*(sigma[2*site]-sigma[2*site+1]);

      sitelby2=next_nbr(x,y,lx/2,ly/2);
      sitemlby2=next_nbr(x,y,-lx/2,-ly/2);


      spplby2_p+=-(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitelby2]-sigma[2*sitelby2+1]);
      spplby2_p+=-(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitemlby2]-sigma[2*sitemlby2+1]);
      s00lby2_p+=-0.5*0.5*(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitelby2]-sigma[2*sitelby2+1]);
      s00lby2_p+=-0.5*0.5*(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitemlby2]-sigma[2*sitemlby2+1]);

      //feeders for global qtys
      //propagate the spin state
      sigma[bond]*=-1;
      last_change[site]=p_counter;

      spplby2_p+=(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitelby2]-sigma[2*sitelby2+1]);
      spplby2_p+=(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitemlby2]-sigma[2*sitemlby2+1]);
      s00lby2_p+=0.5*0.5*(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitelby2]-sigma[2*sitelby2+1]);
      s00lby2_p+=0.5*0.5*(sigma[2*site]-sigma[2*site+1])*(sigma[2*sitemlby2]-sigma[2*sitemlby2+1]);



    }

  }
  /***Addition to the buffer at the end of opstring*******/

  s00_et_conf+=(p_counter-last_flip)*(s00_p*s00_p);
  spp_et_conf+=(p_counter-last_flip)*(spp_p*spp_p);


  s00_sumrp+=(p_counter-last_flip)*s00_p;   
  spp_sumrp+=(p_counter-last_flip)*spp_p;   

  s00lby2_sumrp+=(p_counter-last_flip)*s00lby2_p;   
  spplby2_sumrp+=(p_counter-last_flip)*spplby2_p;   
  s00lby2_et_conf=s00lby2_sumrp;
  spplby2_et_conf=spplby2_sumrp;
  for(i=0;i<nsites;i++){
    site=i;
    y=site/lx;
    x=site%lx;
    if((x+y)%2==0)
      sign=+1;
    else
      sign=-1;
    s00_sump[site]+=(p_counter-last_change[site])*0.5*(sigma[2*site]-sigma[2*site+1]);
    //spp_sump[site]+=(p_counter-last_change[site])*0.5*(sigma[2*site]-sigma[2*site+1]);
    spp_sump[site]+=(p_counter-last_change[site])*sign*(sigma[2*site]-sigma[2*site+1]);
  }


  /*Final loop over sites to get the equaltime operators,the fake quantities, and also do the work for sigmax correlator*/
  for(i=0;i<nsites;i++){
    y=i/lx;
    x=i%lx;
    s00lby2_stat_conf+=s00_sump[i]*s00_sump[next_nbr(x,y,lx/2,ly/2)];
    spplby2_stat_conf+=spp_sump[i]*spp_sump[next_nbr(x,y,lx/2,ly/2)];


  }

  repsi=s00_sumrp*a-b*spp_sumrp;
  impsi=s00lby2_sumrp*b-spplby2_sumrp*a;

  repsi=s00_p*a+b*spp_p;
  impsi=s00lby2_p*b+spplby2_p*a;
  if(fabs(repsi)>0.00000001)
    phase_psi_conf=atan2(impsi,repsi);
  else
    phase_psi_conf=copysign(piby2,impsi)*copysign(1.0,repsi);
  hist_phase[(int)((phase_psi_conf+pi)*10.0)]++;



  sx_conf=n_flipop*beta/(h*nbonds);

  s00_stat_conf=s00_et_conf+(s00_sumrp*s00_sumrp);
  spp_stat_conf=spp_et_conf+(spp_sumrp*spp_sumrp);

  s00lby2_stat_conf=s00lby2_et_conf+s00lby2_stat_conf;
  spplby2_stat_conf=spplby2_et_conf+spplby2_stat_conf;

  psi_stat_conf= psi_et_conf+(repsi*repsi+impsi*impsi);
  /// Normalization
  s00_stat_conf = s00_stat_conf*fac*onebynsites*onebynsites;
  spp_stat_conf = spp_stat_conf*fac*onebynsites*onebynsites;
  s00lby2_stat_conf = s00lby2_stat_conf*fac*onebynsites;
  spplby2_stat_conf = spplby2_stat_conf*fac*onebynsites;
  psi_stat_conf = psi_stat_conf*fac*onebynsites*onebynsites;

  s00_et_conf = s00_et_conf*fac1*onebynsites*onebynsites;
  s00lby2_et_conf = s00lby2_et_conf*fac1*onebynsites;
  spp_et_conf = spp_et_conf*fac1*onebynsites*onebynsites;
  spplby2_et_conf = spplby2_et_conf*fac1*onebynsites;
  psi_et_conf = psi_et_conf*fac1*onebynsites*onebynsites;
  //printf("%f %f\n",s00lby2_stat_conf,spplby2_stat_conf);
  //printf("et %f %f\n",s00lby2_et_conf,spplby2_et_conf);
  //getchar();

  auto_corr(sx_conf,s00_stat_conf, s00lby2_stat_conf, spp_stat_conf, spplby2_stat_conf);
  bin (energy_conf, energy2_conf, sx_conf, s00_stat_conf, s00lby2_stat_conf, spp_stat_conf, spplby2_stat_conf, s00_et_conf, s00lby2_et_conf, spp_et_conf, spplby2_et_conf );


  return;


}


