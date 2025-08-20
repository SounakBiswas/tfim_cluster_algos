#include"global.h"
#include<math.h>
#include<stdio.h>
#include<stdlib.h>
void bin(double,double ,double,double,double,double);

void measure()
{
  double energy;
  double fac=beta/((double)(opstr_l*(opstr_l+1)));
 

  double *resigmaz_q[NSITES];double *imsigmaz_q[NSITES];double *sigmaz_0[NSITES];double resigmax_q[NSITES];double imsigmax_q[NSITES],n_flip[NSITES];   /// allocate as pointers 
  

  int i,j,p,site;
 

  n_measure++;

  energy=0.0;
  double resigmaz_q_eq,imsigmaz_q_eq,resigmaz_q_int,imsigmaz_q_int,resigmax_q_int,imsigmax_q_int,modsigmaz_q_int,modsigmaz_q_eq,modsigmaz_0_eq,modsigmaz_0_int,n_flip_tot,modsigmax_q_int,sigmaz_0_int,sigmaz_0_eq;
 resigmaz_q_eq=imsigmaz_q_eq=resigmaz_q_int=imsigmaz_q_int=resigmax_q_int=imsigmax_q_int=modsigmaz_q_int=modsigmaz_q_eq=modsigmaz_0_eq=modsigmaz_0_int=n_flip_tot=modsigmax_q_int=sigmaz_0_int=sigmaz_0_eq=0.0;
 for (i=0;i<nsites;i++){
  resigmax_q[i]=imsigmax_q[i]=n_flip[i]=0.0;
  imsigmaz_q[i]=(double *)malloc(sizeof(double)*opstr_l);
  resigmaz_q[i]=(double *)malloc(sizeof(double)*opstr_l);
  sigmaz_0[i]=(double *)malloc(sizeof(double)*opstr_l);
  for(j=0;j<opstr_l;j++)
    resigmaz_q[i][j]=imsigmaz_q[i][j]=sigmaz_0[i][j]=0.0;
 }
  //finding energy

  energy=-(double)n_niop/beta;



  //	energy=energy/((double)nsites);

  for (p=0;p<opstr_l;p++) {

    if (opstr[p]>=4*nsites) {
      n_flip[opstr[p]-4*nsites]++ ;
    }
  } 



  i=0;
  while(i<lx)
  {
    j=0;
    while(j<ly) 
    { 
      // A sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(4*n_flip[site]-2*n_flip[nbrplusd[site]]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*0.25;
      imsigmax_q[site]=(double)(-2*n_flip[nbrplusd[site]]+n_flip[nbrplusx[site]]+n_flip[nbrplusy[site]])*root3by2*0.5;
      for (p=0;p<opstr_l;p++) {  
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(4*sigma[site]-2*sigma[nbrplusd[site]]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*0.25;
        imsigmaz_q[site][p]=(double)(-2*sigma[nbrplusd[site]]+sigma[nbrplusx[site]]+sigma[nbrplusy[site]])*root3by2*0.5;    
      }
     j+=3;
    }
    j=1;
    while(j<ly)
    {
      // B sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(-2*n_flip[site]+4*n_flip[nbrplusd[site]]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*0.25;
      imsigmax_q[site]=(double)(2*n_flip[site]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*root3by2*0.5;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(-2*sigma[site]+4*sigma[nbrplusd[site]]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*0.25;
        imsigmaz_q[site][p]=(double)(2*sigma[site]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*root3by2*0.5;
      }
    j+=3;
    }
    j=2;
    while(j<ly)
    {
      // C sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(-n_flip[site]-n_flip[nbrplusd[site]]+n_flip[nbrplusx[site]]+n_flip[nbrplusy[site]])*0.5;
      imsigmax_q[site]=(double)(-n_flip[site]+n_flip[nbrplusd[site]])*root3by2;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(-sigma[site]-sigma[nbrplusd[site]]+sigma[nbrplusx[site]]+sigma[nbrplusy[site]])*0.5;
        imsigmaz_q[site][p]=(double)(-sigma[site]+sigma[nbrplusd[site]])*root3by2;
      }
     j+=3;
    }
    i+=3;
  } 
  i=1;
  while(i<lx)
  {
    j=0;
    while(j<ly)
    { 
      // B sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(-2*n_flip[site]+4*n_flip[nbrplusd[site]]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*0.25;
      imsigmax_q[site]=(double)(2*n_flip[site]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*root3by2*0.5;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(-2*sigma[site]+4*sigma[nbrplusd[site]]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*0.25;
        imsigmaz_q[site][p]=(double)(2*sigma[site]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*root3by2*0.5;
      }
     j+=3;
    }
    j=1;
    while(j<ly)
    {
      // C sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(-n_flip[site]-n_flip[nbrplusd[site]]+n_flip[nbrplusx[site]]+n_flip[nbrplusy[site]])*0.5;
      imsigmax_q[site]=(double)(-n_flip[site]+n_flip[nbrplusd[site]])*root3by2;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(-sigma[site]-sigma[nbrplusd[site]]+sigma[nbrplusx[site]]+sigma[nbrplusy[site]])*0.5;
        imsigmaz_q[site][p]=(double)(-sigma[site]+sigma[nbrplusd[site]])*root3by2;
      }
     j+=3;
    }
    j=2;
    while(j<ly)
    {
      // A sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(4*n_flip[site]-2*n_flip[nbrplusd[site]]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*0.25;
      imsigmax_q[site]=(double)(-2*n_flip[nbrplusd[site]]+n_flip[nbrplusx[site]]+n_flip[nbrplusy[site]])*root3by2*0.5;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(4*sigma[site]-2*sigma[nbrplusd[site]]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*0.25;
        imsigmaz_q[site][p]=(double)(-2*sigma[nbrplusd[site]]+sigma[nbrplusx[site]]+sigma[nbrplusy[site]])*root3by2*0.5;
      }
     j+=3;
    }
    i+=3;
  }
  i=2;
  while(i<lx)
  {
    j=0;
    while(j<ly)
    { 
      // C sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(-n_flip[site]-n_flip[nbrplusd[site]]+n_flip[nbrplusx[site]]+n_flip[nbrplusy[site]])*0.5;
      imsigmax_q[site]=(double)(-n_flip[site]+n_flip[nbrplusd[site]])*root3by2;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(-sigma[site]-sigma[nbrplusd[site]]+sigma[nbrplusx[site]]+sigma[nbrplusy[site]])*0.5;
        imsigmaz_q[site][p]=(double)(-sigma[site]+sigma[nbrplusd[site]])*root3by2;
      }
     j+=3;
    }
    j=1;
    while(j<ly)
    {
      // A sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(4*n_flip[site]-2*n_flip[nbrplusd[site]]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*0.25;
      imsigmax_q[site]=(double)(-2*n_flip[nbrplusd[site]]+n_flip[nbrplusx[site]]+n_flip[nbrplusy[site]])*root3by2*0.5;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(4*sigma[site]-2*sigma[nbrplusd[site]]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*0.25;
        imsigmaz_q[site][p]=(double)(-2*sigma[nbrplusd[site]]+sigma[nbrplusx[site]]+sigma[nbrplusy[site]])*root3by2*0.5;
      }
     j+=3;
    }
    j=2;
    while(j<ly)
    {
      // B sublattice site
      site=i+lx*j;
      resigmax_q[site]=(double)(-2*n_flip[site]+4*n_flip[nbrplusd[site]]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*0.25;
      imsigmax_q[site]=(double)(2*n_flip[site]-n_flip[nbrplusx[site]]-n_flip[nbrplusy[site]])*root3by2*0.5;
      for (p=0;p<opstr_l;p++) {
        if(opstr[p]>=4*nsites) 
          sigma[opstr[p]-4*nsites] *= -1;   
        sigmaz_0[site][p]=sigma[site];   
        resigmaz_q[site][p]=(double)(-2*sigma[site]+4*sigma[nbrplusd[site]]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*0.25;
        imsigmaz_q[site][p]=(double)(2*sigma[site]-sigma[nbrplusx[site]]-sigma[nbrplusy[site]])*root3by2*0.5;
      }
     j+=3;
    }
    i+=3;
  }

  for(p=0;p<opstr_l;p++){
  resigmaz_q_eq=imsigmaz_q_eq=0; 
  sigmaz_0_eq=0;
  for(i=0;i<nsites;i++){
   resigmaz_q_eq+=resigmaz_q[i][p];
   imsigmaz_q_eq+=imsigmaz_q[i][p];
   sigmaz_0_eq+=sigmaz_0[i][p];   
   }
  modsigmaz_q_eq+=resigmaz_q_eq*resigmaz_q_eq+imsigmaz_q_eq*imsigmaz_q_eq;
  modsigmaz_0_eq+=sigmaz_0_eq*sigmaz_0_eq;
  resigmaz_q_int+=resigmaz_q_eq;
  imsigmaz_q_int+=imsigmaz_q_eq;
  sigmaz_0_int+=sigmaz_0_eq;
  }
  modsigmaz_q_int=resigmaz_q_int*resigmaz_q_int+imsigmaz_q_int*imsigmaz_q_int+modsigmaz_q_eq;
  modsigmaz_0_int=sigmaz_0_int*sigmaz_0_int+modsigmaz_0_eq;
  n_flip_tot=0;
  for(i=0;i<nsites;i++) {
  resigmax_q_int+=resigmax_q[i];
  imsigmax_q_int+=imsigmax_q[i];
  n_flip_tot+=n_flip[i];
  }
  modsigmax_q_int=resigmax_q_int*resigmax_q_int+imsigmax_q_int*imsigmax_q_int-n_flip_tot;


  bin(energy,(1.0/beta)*modsigmax_q_int,fac*modsigmaz_q_int,(1.0/((double)opstr_l))*modsigmaz_q_eq,fac*modsigmaz_0_int,(1.0/((double)opstr_l))*modsigmaz_0_eq);

  return;
}


