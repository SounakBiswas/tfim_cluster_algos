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
  minority=(int*)malloc(opstr_l*sizeof(int));
  //init_by_array(init, length2);
  for(i=0;i<opstr_l;i++)
  opstr[i]=divider[i]=-1;
  n_niop=0;
  n_siteop=0;
  n_flipop=0;
  seed=SEED;
  init_genrand(seed);
  take_stat_bool=0;
  num_cluster=0;
  int sden[4];
  sden[0]=1;
  sden[2]=1;
  sden[3]=1;
  sden[1]=1;
  int sl;
  if(initialstate==0){ //infinite temperature initialization
    for(i=0;i<nbonds;i++){
        choice=genrand_real2();
        if(choice < 0.5){
          sigma[i]=-1;
        } else{ sigma[i]=1;}
      }
    


  }//initialstate=0


 for(i=0;i<nsites;i++){
   update[i]=(int)(genrand_real2()*3);
 
 
 }

 s00_stat_av=0.0;
 s00lby2_stat_av=0.0;
 spp_stat_av=0.0;
 spplby2_stat_av=0.0;
 s00_eq_av=0.0;
 s00lby2_eq_av=0.0;
 spp_eq_av=0.0;
 spplby2_eq_av=0.0;
 sx_av=0.0;
//global measurements
  energy_av=energy2_av=0.0;
temp_gcount=0;
wolffctr=0;

for(i=0;i<4000;i++)
   histinit[i]=0;
for(i=0;i<63;i++)
   hist_phase[i]=0;
  return;
}
