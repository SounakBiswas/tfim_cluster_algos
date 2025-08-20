#include"global.h"
#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#define  next_nbr(ii,jj,xx,yy)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx)

  void auto_corr(double,double, double, double,double);
void  bin( double, double,double,double, double, double, double, double, double, double, double, double, double, double, double, double, double, double);


void measure()
{
  double fac=beta/((double)(n_niop*(n_niop+1)));
  double fac1=1.0/((double)(n_niop));
  double beta2=beta*beta;
  int p_counter; //index of current niop
  int last_flip;
  int n_flip[nsites];
  int nflips=0;;
  int last_nio;
  double onebynsites=1.0/nsites;

  double energy_conf;
  double energy2_conf;

  double psipsi_stat_conf;
  double psipsi_et_conf;
  double psipsi_lby2_stat_conf;
  double psipsi_lby2_et_conf;

  double repsipsi_stat_conf;
  double repsipsi_et_conf;
  double repsipsi_lby2_stat_conf;
  double repsipsi_lby2_et_conf;


  double impsipsi_stat_conf;
  double impsipsi_et_conf;
  double impsipsi_lby2_stat_conf;
  double impsipsi_lby2_et_conf;

  double phase_psi_conf;
  double cos4phi_conf;

  double s00_stat_conf;
  double s00_et_conf;
  double spp_stat_conf;
  double spp_et_conf;
  double s00lby2_stat_conf;
  double s00lby2_et_conf;
  double spplby2_stat_conf;
  double spplby2_et_conf;
  double sxxlby2_stat_conf;
  double sxx_stat_conf;
  int last_change[NSITES];
  int last_change2[NSITES];
  int nflip[NSITES];
  double s00_sump[NSITES];
  double spp_sump[NSITES];
  double sigmax_conf;

  /* Variables/Buffers to be sent to bin*****/



  /***Other Buffers,for static guys*******/
  /*************************/
  double repsi_p,impsi_p,psipsi_lby2_p;// summed over r, at a particular time slice
  double repsipsi_lby2_p,impsipsi_lby2_p;
  double repsi_sump[NSITES],impsi_sump[NSITES];
  double s00_sumrp,spp_sumrp,s00lby2_sumrp,spplby2_sumrp;
  double s00_p,spp_p,s00lby2_p,spplby2_p;

  s00_p=spp_p=s00lby2_p=spplby2_p=0;
  s00_sumrp=spp_sumrp=s00lby2_sumrp=spplby2_sumrp=0;
  repsi_p=impsi_p=psipsi_lby2_p=0;
  repsipsi_lby2_p=impsipsi_lby2_p=0;
  repsi_p=impsi_p=0;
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
  int site,site1,site2,site3,sign;
  int site4,site5;
  /*Initialization of Feeders*/


  int sign1,sign2,sign3,sign4,sign5,sign6;
  int sepx,sepy;
  sepx=lx/2;
  sepy=lx/2;
  last_flip=0;
  for (j=0;j<ly;j++){
    for (i=0;i<lx;i++){
      site=i+j*lx;
      nflip[site]=0;
      if(i%2==0)
        sign1=1;
      else
        sign1=-1;
      if(j%2==0)
        sign2=1;
      else
        sign2=-1;

      site1=next_nbr(i,j,sepx,sepy);
      site2=next_nbr(i,j,-1,0);
      site3=next_nbr(i,j,0,-1);
      site4=next_nbr(i,j,sepx-1,sepy);
      site5=next_nbr(i,j,sepx,sepy-1);

      if((site1%lx)%2==0)
        sign3=1;
      else
        sign3=-1;
      if((site1/lx)%2==0)
        sign4=1;
      else
        sign4=-1;

      if((i+j)%2)
        sign5=1;
      else
        sign5=-1;

      repsi_p+=sign1*sigma[site];
      impsi_p+=sign2*sigma[site];
      psipsi_lby2_p+=sign1*sign3*sigma[site]*sigma[site1]+sign2*sign4*sigma[site]*sigma[site1];
      repsipsi_lby2_p+=sign1*sign3*sigma[site]*sigma[site1];
      impsipsi_lby2_p+=sign2*sign4*sigma[site]*sigma[site1];

      spp_p+=0.5*sign5*(sigma[site3]-sigma[site2]);
      s00_p+=0.5*(sigma[site3]-sigma[site2]);

      spplby2_p+=0.5*0.5*(sigma[site3]-sigma[site2])*(sigma[site5]-sigma[site4]); // signs cancel
      s00lby2_p+=0.5*0.5*(sigma[site3]-sigma[site2])*(sigma[site5]-sigma[site4]); // signs cancel

      last_change[site]=last_change2[site]=n_flip[site]=0;
      repsi_sump[site]=impsi_sump[site]=0;
      s00_sump[site]=spp_sump[site]=0;
    }
  }
  //printf("start %f %f %f\n",psipsi_lby2_p,repsipsi_lby2_p,impsipsi_lby2_p);

  /**Pass through the operator  string to add to buffers*/
  double change;
  double repsi_sumrp;
  double impsi_sumrp;
  repsi_sumrp=impsi_sumrp=0;
  psipsi_et_conf=psipsi_lby2_et_conf=0.0;
  repsipsi_et_conf=repsipsi_lby2_et_conf=0.0;
  impsipsi_et_conf=impsipsi_lby2_et_conf=0.0;
  psipsi_stat_conf=psipsi_lby2_stat_conf=0.0;
  repsipsi_stat_conf=repsipsi_lby2_stat_conf=0.0;
  impsipsi_stat_conf=impsipsi_lby2_stat_conf=0.0;
  sxx_stat_conf=sxxlby2_stat_conf=0.0;

  int old,new;
  n_flipop=0;
  for(p=0;p<opstr_l;p++){
    if(opstr[p]!=-1){
      p_counter++;
      last_nio=p; }
    if(opstr[p]>=nplaqsandsites){
      nflips++;
      psipsi_et_conf+=(p_counter-last_flip)*(repsi_p*repsi_p+impsi_p*impsi_p);
      repsipsi_et_conf+=(p_counter-last_flip)*(repsi_p*repsi_p);
      impsipsi_et_conf+=(p_counter-last_flip)*(impsi_p*impsi_p);

      repsi_sumrp+=(p_counter-last_flip)*repsi_p;
      impsi_sumrp+=(p_counter-last_flip)*impsi_p;
      psipsi_lby2_et_conf+=(p_counter-last_flip)*(psipsi_lby2_p);
      repsipsi_lby2_et_conf+=(p_counter-last_flip)*(repsipsi_lby2_p);
      impsipsi_lby2_et_conf+=(p_counter-last_flip)*(impsipsi_lby2_p);
      //printf("%f %f %f\n",psipsi_lby2_et_conf,impsipsi_lby2_et_conf,repsipsi_lby2_et_conf);

      s00lby2_sumrp+=(p_counter-last_flip)*s00lby2_p;   
      spplby2_sumrp+=(p_counter-last_flip)*spplby2_p;   

      /*******************/ 
      site=(opstr[p])%nsites;
      n_flip[site]++;
      /* Editing the feeders*/
      i=site%lx;
      j=site/lx;
      if(i%2==0)
        sign1=1;
      else
        sign1=-1;
      if(j%2==0)
        sign2=1;
      else
        sign2=-1;

      site1=next_nbr(i,j,sepx,sepy);

      if((site1%lx)%2==0)
        sign3=1;
      else
        sign3=-1;
      if((site1/lx)%2==0)
        sign4=1;
      else
        sign4=-1;

      site2=next_nbr(i,j,-sepx,-sepy);

      if((site2%lx)%2==0)
        sign5=1;
      else
        sign5=-1;
      if((site2/lx)%2==0)
        sign6=1;
      else
        sign6=-1;



      repsi_p+=-2*sigma[site]*sign1;
      impsi_p+=-2*sigma[site]*sign2;
      psipsi_lby2_p+= -2*(sign1*sign3*sigma[site]*sigma[site1]+sign2*sign4*sigma[site]*sigma[site1]);
      psipsi_lby2_p+= -2*(sign1*sign5*sigma[site]*sigma[site2]+sign2*sign6*sigma[site]*sigma[site2]);

      repsipsi_lby2_p+= -2*(sign1*sign3*sigma[site]*sigma[site1]);
      repsipsi_lby2_p+= -2*(sign1*sign5*sigma[site]*sigma[site2]);

      impsipsi_lby2_p+= -2*(sign2*sign4*sigma[site]*sigma[site1]);
      impsipsi_lby2_p+= -2*(sign2*sign6*sigma[site]*sigma[site2]);


      repsi_sump[site]+=(p_counter-last_change[site])*sign1*sigma[site];
      impsi_sump[site]+=(p_counter-last_change[site])*sign2*sigma[site];

      site1=next_nbr(i,j,1,-1);
      site2=next_nbr(i,j,-1,1);
      site3=next_nbr(i,j,1,0);
      site4=next_nbr(i,j,0,1);

      if((i+j)%2==0)
        sign1=1;
      else
        sign1=-1;

      s00_sump[site3]+=(p_counter-last_change2[site3])*0.5*(sigma[site1]-sigma[site]);
      s00_sump[site4]+=(p_counter-last_change2[site4])*0.5*(sigma[site]-sigma[site2]);
      spp_sump[site3]+=(p_counter-last_change2[site3])*0.5*(-sign1)*(sigma[site1]-sigma[site]);
      spp_sump[site4]+=(p_counter-last_change2[site4])*0.5*(-sign1)*(sigma[site]-sigma[site2]);


      spp_p=-(-sign1)*0.5*(sigma[site1]-sigma[site]);
      spp_p=-(-sign1)*0.5*(sigma[site]-sigma[site2]);
      s00_p=-0.5*(sigma[site1]-sigma[site]);
      s00_p=-0.5*(sigma[site]-sigma[site2]);

      spplby2_p+=-0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,sepx+1,sepy-1)]-sigma[next_nbr(i,j,sepx,sepy)]);
      spplby2_p+=-0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,-sepx+1,-sepy-1)]-sigma[next_nbr(i,j,-sepx,-sepy)]);
      spplby2_p+=-0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,sepx,sepy)]-sigma[next_nbr(i,j,sepx-1,sepy+1)]);
      spplby2_p+=-0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,-sepx,-sepy)]-sigma[next_nbr(i,j,-sepx-1,-sepy+1)]);

      s00lby2_p+=-0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,sepx+1,sepy-1)]-sigma[next_nbr(i,j,sepx,sepy)]);
      s00lby2_p+=-0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,-sepx+1,-sepy-1)]-sigma[next_nbr(i,j,-sepx,-sepy)]);
      s00lby2_p+=-0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,sepx,sepy)]-sigma[next_nbr(i,j,sepx-1,sepy+1)]);
      s00lby2_p+=-0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,-sepx,-sepy)]-sigma[next_nbr(i,j,-sepx-1,-sepy+1)]);

      //feeders for global qtys
      //propagate the spin state
      sigma[site]*=-1;
      nflip[site]++;
      last_flip=p_counter;
      n_flipop++;
      last_change[site]=p_counter;
      last_change2[site3]=p_counter;
      last_change2[site4]=p_counter;


      spp_p=+(-sign1)*0.5*(sigma[site1]-sigma[site]);
      spp_p=+(-sign1)*0.5*(sigma[site]-sigma[site2]);
      s00_p=+0.5*(sigma[site1]-sigma[site]);
      s00_p=+0.5*(sigma[site]-sigma[site2]);

      spplby2_p+=+0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,sepx+1,sepy-1)]-sigma[next_nbr(i,j,sepx,sepy)]);
      spplby2_p+=+0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,-sepx+1,-sepy-1)]-sigma[next_nbr(i,j,-sepx,-sepy)]);
      spplby2_p+=+0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,sepx,sepy)]-sigma[next_nbr(i,j,sepx-1,sepy+1)]);
      spplby2_p+=+0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,-sepx,-sepy)]-sigma[next_nbr(i,j,-sepx-1,-sepy+1)]);

      s00lby2_p+=-0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,sepx+1,sepy-1)]-sigma[next_nbr(i,j,sepx,sepy)]);
      s00lby2_p+=-0.5*0.5*(sigma[site1]-sigma[site])*(sigma[next_nbr(i,j,-sepx+1,-sepy-1)]-sigma[next_nbr(i,j,-sepx,-sepy)]);
      s00lby2_p+=-0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,sepx,sepy)]-sigma[next_nbr(i,j,sepx-1,sepy+1)]);
      s00lby2_p+=-0.5*0.5*(sigma[site]-sigma[site2])*(sigma[next_nbr(i,j,-sepx,-sepy)]-sigma[next_nbr(i,j,-sepx-1,-sepy+1)]);


    }

  }
  /***Addition to the buffer at the end of opstring*******/
  psipsi_et_conf+=(p_counter-last_flip)*(repsi_p*repsi_p+impsi_p*impsi_p);
  repsipsi_et_conf+=(p_counter-last_flip)*(repsi_p*repsi_p);
  impsipsi_et_conf+=(p_counter-last_flip)*(impsi_p*impsi_p);

  repsi_sumrp+=(p_counter-last_flip)*repsi_p;
  impsi_sumrp+=(p_counter-last_flip)*impsi_p;
  psipsi_lby2_et_conf+=(p_counter-last_flip)*(psipsi_lby2_p);
  repsipsi_lby2_et_conf+=(p_counter-last_flip)*(repsipsi_lby2_p);
  impsipsi_lby2_et_conf+=(p_counter-last_flip)*(impsipsi_lby2_p);

  s00_et_conf+=(p_counter-last_flip)*(s00_p*s00_p);
  spp_et_conf+=(p_counter-last_flip)*(spp_p*spp_p);


  s00_sumrp+=(p_counter-last_flip)*s00_p;   
  spp_sumrp+=(p_counter-last_flip)*spp_p;   

  s00lby2_sumrp+=(p_counter-last_flip)*s00lby2_p;   
  spplby2_sumrp+=(p_counter-last_flip)*spplby2_p;   
  s00lby2_et_conf=s00lby2_sumrp;
  spplby2_et_conf=spplby2_sumrp;

  for(site=0;site<nsites;site++){
    i=site%lx;
    j=site/lx;
    if(i%2==0)
      sign1=1;
    else
      sign1=-1;
    if(j%2==0)
      sign2=1;
    else
      sign2=-1;

   repsi_sump[site]+=(p_counter-last_change[site])*sign1*sigma[site];
   impsi_sump[site]+=(p_counter-last_change[site])*sign2*sigma[site];


   site2=next_nbr(i,j,-1,0);
   site3=next_nbr(i,j,0,-1);


   s00_sump[site]+= (p_counter-last_change[site])*0.5*(sigma[site3]-sigma[site2]);
   spp_sump[site]+= (p_counter-last_change[site])*0.5*sign1*sign2*(sigma[site3]-sigma[site2]);

  }
  double sxpp_sump=0;
  

  for(site=0;site<nsites;site++){
    i=site%lx;
    j=site/lx;
    if(i%2==0)
      sign1=1;
    else
      sign1=-1;
    if(j%2==0)
      sign2=1;
    else
      sign2=-1;
    site1=next_nbr(i,j,sepx,sepy);

    if((sepx+sepy)%2==0)
      sign3=1;
    else
      sign3=-1;
    if((i+j)%2==0)
      sign4=1;
    else
      sign4=-1;
   site2=next_nbr(i,j,-1,0);
   site3=next_nbr(i,j,0,-1);

  psipsi_lby2_stat_conf+=repsi_sump[site]*repsi_sump[site1]+impsi_sump[site]*impsi_sump[site1];
  repsipsi_lby2_stat_conf+=repsi_sump[site]*repsi_sump[site1];
  impsipsi_lby2_stat_conf+=impsi_sump[site]*impsi_sump[site1];
  s00lby2_stat_conf+=s00_sump[site]*s00_sump[site1];
  spplby2_stat_conf+=spp_sump[site]*spp_sump[site1];
  sxxlby2_stat_conf+=sign3*nflip[site]*nflip[site1];
  sxpp_sump+=sign4*nflip[site];

  }
  sxx_stat_conf=(sxpp_sump*sxpp_sump-nflips)*onebynsites*(1.0/(beta*h*h));




  /*Final loop over sites to get the equaltime operators,the fake quantities, and also do the work for sigmax correlator*/


  if(fabs(repsi)>0.00000001)
    phase_psi_conf=atan2(impsi_sumrp,repsi_sumrp);
  else
    phase_psi_conf=copysign(piby2,impsi_sumrp)*copysign(1.0,repsi_sumrp);
  //getchar();
  hist_phase[(int)((phase_psi_conf+pi)*30.0)]++;
  cos4phi_conf=cos(4*phase_psi_conf);


  s00_stat_conf=s00_et_conf+(s00_sumrp*s00_sumrp);
  spp_stat_conf=spp_et_conf+(spp_sumrp*spp_sumrp);
  s00lby2_stat_conf=s00lby2_et_conf+s00lby2_stat_conf;
  spplby2_stat_conf=spplby2_et_conf+spplby2_stat_conf;


  psipsi_stat_conf=psipsi_et_conf+(repsi_sumrp*repsi_sumrp+impsi_sumrp*impsi_sumrp);
  psipsi_lby2_stat_conf=psipsi_lby2_et_conf+psipsi_lby2_stat_conf;
  repsipsi_stat_conf=repsipsi_et_conf+(repsi_sumrp*repsi_sumrp);
  repsipsi_lby2_stat_conf=repsipsi_lby2_et_conf+repsipsi_lby2_stat_conf;
  impsipsi_stat_conf=psipsi_et_conf+(impsi_sumrp*impsi_sumrp);
  impsipsi_lby2_stat_conf=impsipsi_lby2_et_conf+impsipsi_lby2_stat_conf;

  psipsi_stat_conf = psipsi_stat_conf*fac*onebynsites*onebynsites;
  psipsi_lby2_stat_conf = psipsi_lby2_stat_conf*fac*onebynsites;

  repsipsi_stat_conf = repsipsi_stat_conf*fac*onebynsites*onebynsites;
  repsipsi_lby2_stat_conf = repsipsi_lby2_stat_conf*fac*onebynsites;

  impsipsi_stat_conf = impsipsi_stat_conf*fac*onebynsites*onebynsites;
  impsipsi_lby2_stat_conf = impsipsi_lby2_stat_conf*fac*onebynsites;

  psipsi_et_conf = psipsi_et_conf*fac1*onebynsites*onebynsites;
  psipsi_lby2_et_conf = psipsi_lby2_et_conf*fac1*onebynsites;

  repsipsi_et_conf = repsipsi_et_conf*fac1*onebynsites*onebynsites;
  repsipsi_lby2_et_conf = repsipsi_lby2_et_conf*fac1*onebynsites;

  impsipsi_et_conf = impsipsi_et_conf*fac1*onebynsites*onebynsites;
  impsipsi_lby2_et_conf = impsipsi_lby2_et_conf*fac1*onebynsites;

  //printf("%f %f %f",psipsi_lby2_et_conf,impsipsi_lby2_et_conf,repsipsi_lby2_et_conf);
  //getchar();



  s00_stat_conf = s00_stat_conf*fac*onebynsites*onebynsites;
  spp_stat_conf = spp_stat_conf*fac*onebynsites*onebynsites;
  s00lby2_stat_conf = s00lby2_stat_conf*fac*onebynsites;
  spplby2_stat_conf = spplby2_stat_conf*fac*onebynsites;


  s00_et_conf = s00_et_conf*fac1*onebynsites*onebynsites;
  s00lby2_et_conf = s00lby2_et_conf*fac1*onebynsites;
  spp_et_conf = spp_et_conf*fac1*onebynsites*onebynsites;
  spplby2_et_conf = spplby2_et_conf*fac1*onebynsites;
  sigmax_conf=(double)nflips/(1.0*h*nsites);

  auto_corr(energy_conf,psipsi_stat_conf, psipsi_et_conf, sigmax_conf,sxx_stat_conf);
  bin (energy_conf, energy2_conf, sigmax_conf, psipsi_stat_conf,  psipsi_lby2_stat_conf,  psipsi_et_conf,  psipsi_lby2_et_conf, sxx_stat_conf,sxxlby2_stat_conf,cos4phi_conf,s00_stat_conf, s00lby2_stat_conf, spp_stat_conf, spplby2_stat_conf, s00_et_conf, s00lby2_et_conf, spp_et_conf, spplby2_et_conf);


  return;


}


