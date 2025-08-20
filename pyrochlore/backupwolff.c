#include<stdio.h>
#include<stdlib.h>
#include<assert.h>
#include<math.h>
#include"global.h"
#include"mt19937ar.h"
#define max(a,b) ((a>b)?a:b)

void wolff(){
  int start_leg;

  start_leg=(int)(genrand_real2()*legs);
  int pocket_ctr;
  int cluster_ctr;
  int minbond_pos,pairl;
  int current_leg;
  int next_leg;
  pocket_ctr=cluster_ctr=-1;
  int *pocket;
  int *cluster;
  int *burn_flag;
  int add_leg,pos,op,legno,i;
  pocket=(int *)malloc(legs*sizeof(int));
  cluster=(int*)malloc(legs*sizeof(int));
  burn_flag=(int*)calloc(legs,sizeof(int));
  //I want local_wolf_ctr++;
  wolffctr++;
  pocket_ctr++;
  pocket[pocket_ctr]=start_leg;
  while(pocket_ctr>-1){
    cluster_ctr++;
    current_leg=pocket[pocket_ctr];
    pocket_ctr--;
    if(burn_flag[current_leg]!=wolffctr){
      cluster[cluster_ctr]=current_leg;
      burn_flag[current_leg]=wolffctr;
      pos=op_pos[current_leg];
      op=opstr[pos];
      legno=leg_pos[current_leg];
      if(op>=(2*nsites)){  // Gamma operator
        next_leg=link_list[current_leg];
        if(burn_flag[next_leg]!=wolffctr){
          pocket_ctr++;
          burn_flag[next_leg]=wolffctr;
          pocket[pocket_ctr]=next_leg;
        }
      }
      else{// Tetra operator
        site=op%nsites;
        if(op<nsites){// 3 in 1 out Plaquette
          minbond_pos=minority[pos]%4;
          if(wolffflag[site]!=wolffctr){
            wolffdiv[site]=(int)(genrand_real2()*3.0);
            wolffflag[site]=wolffctr;
          }
          //mod math for fixing minority
          y=minbond_pos/2;
          x=(minbond_pos%2+y)%2;
          if(wolffdiv[site]==0)
            x=(x+1)%2;
          else if(wolffdiv[site]==1)
            y=(y+1)%2;
          else{
            assert(wolffdiv[site]==2);
            x=(x+1)%2;
            y=(y+1)%2;
          }
          minority[pos]=minority[pos]/4+(x+y)%2+2*y;
        }
        else{  //2 in-2 out plaquette
          if(wolffflag[site]!=wolffctr){
            temp=abs(minority[i])-2;
            wolffdiv[site]=(temp+(int)(genrand_real2()*2.0+1))%3;
            wolffflag[site]=wolffctr;
          }
          minority[pos]=-(3-(wolffdiv[site]+temp))-2;
        }
        leg=current_leg

      }


    }
  }


}







}











}
