#include"global.h"
#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#define  next_nbr(ii,jj,kk,xx,yy,zz)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx+((zz+kk+lz)%lz)*lx*ly)

void  bin( double,double, double, double,double,double, double*, double, double*); 
void  auto_corr(double, double, double, double,double);


void measure()
{
  double energy_conf;
  double energy2_conf;
  double fac=beta/((double)(n_niop*(n_niop+1)));
  double fac1=1.0/((double)(n_niop));
  double beta2=beta*beta;
  double tet1_conf,tet2_conf;
  int p_counter; //index of current niop
  int last_flip;
  int n_flip[npyrosites];
  int last_nio;
  double onebyncells=1.0/ncells;

  double sz_stat_conf;
  double sz_et_conf;

  double sx_conf;

  double szl_stat_conf[4];
  double szl_et_conf[4];
  double szl_p[4];
  int i,j,k,p; 
  for(i=0;i<4;i++)
    szl_stat_conf[i]=szl_et_conf[i]=szl_p[i]=0;


  /* Variables/Buffers to be sent to bin*****/



  /***Other Buffers,for static guys*******/
  double sz_sumrp;// summed over r, at a particular time slice
  /*************************/
  double sz_p;// summed over r, at a particular time slice
  int sepx,sepy,sepz,typ1,typ2;
  sepx=lx/2;sepy=ly/2;sepz=lz/2;
  typ1=0;typ2=0;
  int sigma_sump[NPYROSITES];
  int last_change[NPYROSITES];
  p_counter=last_flip=0;
  /*Initialization of Buffers*****/
  n_measure++;
  energy_conf=-(double)n_niop/beta;
  /******/
  energy2_conf=0;
  if(n_niop>1)
    energy2_conf=(double)n_niop*(n_niop-1.0)/(beta2);
  int site,sign;
  int flips=0;
  /*Initialization of Feeders*/
  int cell,cell2,cell3,pyrosite,pyrobond;
  sz_sumrp=sz_p=0;

  for (k=0;k<lz;k++){
    for (j=0;j<ly;j++){
      for (i=0;i<lx;i++){
        cell=i+j*lx+k*lx*ly;
        for(p=0;p<4;p++){
          sz_p+=sigma[4*cell+p];
          last_flip=n_flip[4*cell+p]=last_change[4*cell+p]=0;
          sigma_sump[4*cell+p]=0;
        }
        for(sepx=1;sepx<=4;sepx++){
        cell2=next_nbr(i,j,k,sepx,sepx,sepx);
        szl_p[sepx-1]+=sigma[4*cell+typ1]*sigma[4*cell2+typ2];
        }
      }
    }
  }

  /**Pass through the operator  string to add to buffers*/
  double change;
  sz_et_conf=0;
  int old,new;
  n_flipop=0;
  int pn;
  for(p=0;p<opstr_l;p++){
    if(opstr[p]!=-1){
      p_counter++;
      last_nio=p;
    }
    if(opstr[p]>=ndiagops){
      pyrosite=(opstr[p]-ndiagops)%npyrosites;
      sz_et_conf+=(p_counter-last_flip)*(sz_p*sz_p);
      for(sepx=1;sepx<=4;sepx++)
      szl_et_conf[sepx-1]+=(p_counter-last_flip)*(szl_p[sepx-1]);

      sz_sumrp+=(p_counter-last_flip)*sz_p;   
      sigma_sump[pyrosite]+=(p_counter-last_change[pyrosite])*sigma[pyrosite];
      /*******************/ 
      last_flip=p_counter;
      n_flipop++;
      n_flip[pyrosite]++;
      /* Editing the feeders*/
      cell=pyrosite/4; 
      pn=pyrosite%4;
      k=cell/(lx*ly);
      j=(cell%(lx*ly))/lx;
      i=(cell%(lx*ly))%lx;
      sz_p+= -2*sigma[4*cell+pn];
      for(sepx=1;sepx<=4;sepx++){
      cell2=next_nbr(i,j,k,sepx,sepx,sepx);
      cell3=next_nbr(i,j,k,-sepx,-sepx,-sepx);

      if(pn==typ1)
        szl_p[sepx-1]+= -2*sigma[4*cell+typ1]*sigma[4*cell2+typ2];
      else if(pn==typ2)
        szl_p[sepx-1]+= -2*sigma[4*cell+typ2]*sigma[4*cell3+typ1];
    }



      //feeders for global qtys
      //propagate the spin state
      sigma[pyrosite]*=-1;

      last_change[pyrosite]=p_counter;



    }

  }
  /***Addition to the buffer at the end of opstring*******/
    sz_et_conf+=(p_counter-last_flip)*(sz_p*sz_p);
      for(sepx=1;sepx<=4;sepx++)
      szl_et_conf[sepx-1]+=(p_counter-last_flip)*(szl_p[sepx-1]);

    sz_sumrp+=(p_counter-last_flip)*sz_p;   
  for(i=0;i<npyrosites;i++)
    sigma_sump[i]+=(p_counter-last_change[i])*sigma[i];


  

  for(cell=0;cell<ncells;cell++){
    k=cell/(lx*ly);
    j=(cell%(lx*ly))/lx;
    i=(cell%(lx*ly))%lx;
    for(sepx=1;sepx<=4;sepx++){
    cell2=next_nbr(i,j,k,sepx,sepx,sepx);
    szl_stat_conf[sepx-1]+=sigma_sump[4*cell+typ1]*sigma_sump[4*cell2+typ2];
  }
}

  
  
  /*Final loop over sites to get the equaltime operators,the fake quantities, and also do the work for sigmax correlator*/


  sz_stat_conf=sz_et_conf+(sz_sumrp*sz_sumrp);
  for(sepx=1;sepx<=4;sepx++){
    szl_stat_conf[sepx-1]=szl_stat_conf[sepx-1]+szl_et_conf[sepx-1];
    szl_stat_conf[sepx-1] = szl_stat_conf[sepx-1]*fac*onebyncells;
    szl_et_conf[sepx-1] = szl_et_conf[sepx-1]*fac1*onebyncells;
  }
  /// Normalization
  sz_stat_conf = sz_stat_conf*fac*onebyncells*onebyncells;

  sz_et_conf = sz_et_conf*fac1*onebyncells*onebyncells;
  
  sx_conf=(double)n_flipop/(beta*npyrosites);
  tet1_conf=(double)n_tet1/(beta*nsites);
  tet2_conf=(double)n_tet2/(beta*nsites);


  auto_corr(sx_conf,szl_stat_conf[0], szl_stat_conf[1], szl_stat_conf[2], szl_stat_conf[3]);
  bin (energy_conf, energy2_conf, sx_conf,tet1_conf,tet2_conf,sz_stat_conf, szl_stat_conf, sz_et_conf, szl_et_conf);


  return;


}


