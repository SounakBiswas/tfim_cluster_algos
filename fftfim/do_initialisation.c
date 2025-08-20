#include <stdlib.h>
#include <stdio.h>
#include "global.h"
#define  next_nbr(ii,jj,kk,xx,yy,zz)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx + ((zz+lz+kk)%lz)*lx*ly)
void do_initialisation(void)
{
  double genrand_real2(void);
  //void init_by_array( unsigned long *init_key, unsigned long key_length);
  void init_genrand(unsigned long s);
  double choice;
  unsigned int i,j,k,site,nextsite;
  //unsigned long init[4]=  {0x772, 0x456, 0x110, 0x864}  /* {0x446,0x322,0x768,0x420}*/ , length2=4;
  unsigned long seed;
  opstr_l=INIT_OPSTR_L;
  opstr=(int*)malloc(opstr_l*sizeof(int));
  divider=(int*)malloc(opstr_l*sizeof(int));
  //init_by_array(init, length2);
  for(i=0;i<opstr_l;i++)
  opstr[i]=divider[i]=-1;
  n_niop=0;
  n_plaqop=0;
  n_flipop=0;
  seed=398;
  init_genrand(seed);
  take_stat_bool=0;
  num_cluster=0;
  int sden[4];
  sden[0]=1;
  sden[2]=-1;
  sden[1]=1;
  sden[3]=-1;
  int sl;
  if(initialstate==0){ //infinite temperature initialization
    for(i=0;i<lx;i++){
      for(j=0;j<ly;j++){
        site=i+lx*j;
        choice=genrand_real2();
        if(choice < 0.5){
          sigma[site]=-1;
        } else{ sigma[site]=1;}
      }
    }


  }//initialstate=0

  if(initialstate==1){ //zero-temp initialization. (lx,ly mult. of 3)
    for(i=0;i<lx;i++){
      for(j=0;j<ly;j++){
        site=i+lx*j;
        sl=(i%2)+(j%2)*2;
        sigma[site]=sden[sl];
      }
    }


  }//initialstate=1

  if(initialstate==2){ //zero temp (lx,ly even)
    for(i=0;i<lx;i++){
      for(j=0;j<ly;j++){
        site=i+lx*j;
        if((j%2) ==0 ){
          sigma[site]=+1;  
        } else{
          sigma[site]=-1;
        }
      }
    }


  }//initialstate=2


  if(initialstate==4){ //zero temp (lx,ly even)
    for(i=0;i<lx;i++){
      for(j=0;j<ly;j++){
        site=i+lx*j;
        if((i%2) ==0 ){
          sigma[site]=+1;  
        } else{
          sigma[site]=-1;
        }
      }
    }


  }//initialstate=4

  if(initialstate==6){ //zero temp (lx,ly even)
    for(i=0;i<lx;i++){
      for(j=0;j<ly;j++){
        site=i+lx*j;
        if(((i-j+ly)%2) ==0 ){
          sigma[site]=+1;  
        } else{
          sigma[site]=-1;
        }
      }
    }


  }//initialstate=4
//global measurements
  energy_av=energy2_av=0.0;
s1100_stat_av=0.0;
s11pp_stat_av=0.0;
s2200_stat_av=0.0;
s22pp_stat_av=0.0;

s110p_stat_av=0.0;
s220p_stat_av=0.0;
s1200_stat_av=0.0;
s120p_stat_av=0.0;
s12pp_stat_av=0.0;

s1100_et_av=0.0;
s11pp_et_av=0.0;
s2200_et_av=0.0;
s22pp_et_av=0.0;

s110p_et_av=0.0;
s220p_et_av=0.0;
s1200_et_av=0.0;
s120p_et_av=0.0;
s12pp_et_av=0.0;
psipsi_et_av=psipsi_stat_av=0;
struc_et_av=0;
struc_stat_av=0;


sigmax_av=0.0;


for(i=0;i<4000;i++)
   histinit[i]=0;
for(i=0;i<189;i++)
   hist_phase[i]=0;
  return;
}
