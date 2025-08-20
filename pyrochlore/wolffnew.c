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
  int minbond_pos,paired_bond,bond_pos,y,x;
  int current_leg;
  int next_leg;
  pocket_ctr=cluster_ctr=-1;
  int *pocket;
  int *cluster;
  int *burn_flag;
  int add_leg,pos,op,legno,i;
  int sign,site;
  int temp_var;
  pocket=(int *)malloc(legs*sizeof(int));
  cluster=(int*)malloc(legs*sizeof(int));
  burn_flag=(int*)calloc(legs,sizeof(int));
  //I want local_wolf_ctr++;
  wolffctr++;
  current_leg=start_leg;
  //BLOCK REPEATED FROM  WHILE LOOP
  pos=op_pos[current_leg];
  op=opstr[pos];
  legno=leg_pos[current_leg]; // From 0-7 or 0-1
  //  // flip sigma array if applicable
  //  if(op>=2*nsites){
  //    sign=1-2*(legno);
  //    if((sign==1)&&(current_leg<link_list[current_leg])){
  //      sigma[(op-2*nsites)%nbonds]*=-1;
  //    }
  //    if((sign==-1)&&(current_leg>link_list[current_leg])){
  //      sigma[(op-2*nsites)%nbonds]*=-1;
  //    }
  //  }
  //  else{
  //    sign=1-2*(legno/4);
  //    site=op%nsites;
  //    if((sign==1)&&(current_leg<link_list[current_leg]))
  //      sigma[sitebond[site][legno%4]]*=-1;
  //    if((sign==-1)&&(current_leg>link_list[current_leg]))
  //      sigma[sitebond[site][legno%4]]*=-1;
  //
  //  }
  if(op>=(2*nsites)){  // Gamma operator
    pocket_ctr++;
    pocket[pocket_ctr]=current_leg;
    cluster_ctr++;
    cluster[cluster_ctr]=current_leg;
    burn_flag[current_leg]=wolffctr;
    if(op>=(2*nsites+nbonds))
      op-=nbonds;
    else
      op+=nbonds;
  }
  else{// Tetra operator
    site=op%nsites;
    if(op<nsites){// 3 in 1 out Plaquette
      if(wolffflag[site]!=wolffctr){
        wolffdiv[site]=(int)(genrand_real2()*3.0);
        wolffflag[site]=wolffctr;
      }
      //mod math for fixing minority
      minbond_pos=minority[pos]%4;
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
      minority[pos]=minority[pos]-(minority[pos]%4)+(x+y)%2+2*y;
    }
    else{  //2 in-2 out plaquette
      if(wolffflag[site]!=wolffctr){
        temp_var=abs(minority[pos])-2;
        wolffdiv[site]=(temp_var+(int)(genrand_real2()*2.0+1))%3;
        wolffflag[site]=wolffctr;
      }
      minority[pos]=-(3-(wolffdiv[site]+temp_var))-2;
    }
    legno=leg_pos[current_leg];
    bond_pos=legno%4;
    y=bond_pos/2;
    x=(bond_pos%2+y)%2;
    if(wolffdiv[site]==0)
      x=(x+1)%2;
    else if(wolffdiv[site]==1)
      y=(y+1)%2;
    else{
      assert(wolffdiv[site]==2);
      x=(x+1)%2;
      y=(y+1)%2;
    }
    paired_bond=(x+y)%2+2*y;

    sign=1-2*(legno/4);

    pocket_ctr++;
    pocket[pocket_ctr]=current_leg;
    cluster_ctr++;
    cluster[cluster_ctr]=current_leg;
    burn_flag[current_leg]=wolffctr;

    pocket_ctr++;
    pocket[pocket_ctr]=current_leg+4*sign;
    cluster_ctr++;
    cluster[cluster_ctr]=current_leg+4*sign;
    burn_flag[current_leg+4*sign]=wolffctr;

    add_leg=current_leg+(paired_bond-bond_pos);
    pocket_ctr++;
    pocket[pocket_ctr]=add_leg;
    cluster_ctr++;
    cluster[cluster_ctr]=add_leg;
    burn_flag[add_leg]=wolffctr;

    pocket_ctr++;
    pocket[pocket_ctr]=add_leg+4*sign;
    cluster_ctr++;
    cluster[cluster_ctr]=add_leg+4*sign;
    burn_flag[add_leg+4*sign]=wolffctr;

  }

  /////////////////////////////////////////////////////////////////////////////
  while(pocket_ctr>-1){
    current_leg=link_list[pocket[pocket_ctr]];
    pocket_ctr--;
    if(burn_flag[current_leg]!=wolffctr){  //selected for addition iff not burnt
      pos=op_pos[current_leg];
      op=opstr[pos];
      legno=leg_pos[current_leg]; // From 0-7 or 0-1
      // flip sigma array if applicable
      if(op>=2*nsites){
        sign=1-2*(legno);
        if((sign==1)&&(current_leg<link_list[current_leg])){
          sigma[(op-2*nsites)%nbonds]*=-1;
        }
        if((sign==-1)&&(current_leg>link_list[current_leg])){
          sigma[(op-2*nsites)%nbonds]*=-1;
        }
      }
      else{
        sign=1-2*(legno/4);
        site=op%nsites;
        if((sign==1)&&(current_leg<link_list[current_leg]))
          sigma[sitebond[site][legno%4]]*=-1;
        if((sign==-1)&&(current_leg>link_list[current_leg]))
          sigma[sitebond[site][legno%4]]*=-1;

      }




      if(op>=(2*nsites)){  // Gamma operator
        pocket_ctr++;
        pocket[pocket_ctr]=current_leg;
        cluster_ctr++;
        cluster[cluster_ctr]=current_leg;
        burn_flag[current_leg]=wolffctr;
        if(op>=(2*nsites+nbonds))
          op-=nbonds;
        else
          op+=nbonds;
      }
      else{// Tetra operator
        site=op%nsites;
        if(op<nsites){// 3 in 1 out Plaquette
          if(wolffflag[site]!=wolffctr){
            wolffdiv[site]=(int)(genrand_real2()*3.0);
            wolffflag[site]=wolffctr;
          }
          //mod math for fixing minority
          minbond_pos=minority[pos]%4;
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
          minority[pos]=minority[pos]-(minority[pos]%4)+(x+y)%2+2*y;
        }
        else{  //2 in-2 out plaquette
          if(wolffflag[site]!=wolffctr){
            temp_var=abs(minority[pos])-2;
            wolffdiv[site]=(temp_var+(int)(genrand_real2()*2.0+1))%3;
            wolffflag[site]=wolffctr;
          }
          minority[pos]=-(3-(wolffdiv[site]+temp_var))-2;
        }
        legno=leg_pos[current_leg];
        bond_pos=legno%4;
        y=bond_pos/2;
        x=(bond_pos%2+y)%2;
        if(wolffdiv[site]==0)
          x=(x+1)%2;
        else if(wolffdiv[site]==1)
          y=(y+1)%2;
        else{
          //printf("wolffdiv %d %d %d",wolffdiv[site],temp_var,op);
          assert(wolffdiv[site]==2);
          x=(x+1)%2;
          y=(y+1)%2;
        }
        paired_bond=(x+y)%2+2*y;

        sign=1-2*(legno/4);
        add_leg=current_leg+(paired_bond-bond_pos);

        assert(burn_flag[current_leg]!=wolffctr);
        assert(burn_flag[current_leg+4*sign]!=wolffctr);
        assert(burn_flag[add_leg]!=wolffctr);
        assert(burn_flag[add_leg+4*sign]!=wolffctr);

        pocket_ctr++;
        pocket[pocket_ctr]=current_leg;
        cluster_ctr++;
        cluster[cluster_ctr]=current_leg;
        burn_flag[current_leg]=wolffctr;

        pocket_ctr++;
        pocket[pocket_ctr]=current_leg+4*sign;
        cluster_ctr++;
        cluster[cluster_ctr]=current_leg+4*sign;
        burn_flag[current_leg+4*sign]=wolffctr;

        pocket_ctr++;
        pocket[pocket_ctr]=add_leg;
        cluster_ctr++;
        cluster[cluster_ctr]=add_leg;
        burn_flag[add_leg]=wolffctr;

        pocket_ctr++;
        pocket[pocket_ctr]=add_leg+4*sign;
        cluster_ctr++;
        cluster[cluster_ctr]=add_leg+4*sign;
        burn_flag[add_leg+4*sign]=wolffctr;

      }
    }
  }
  printf("%d %d %d",cluster_ctr,legs,wolffctr);
  getchar();

  free(pocket);
  free(cluster);
  free(burn_flag);
  free(pos_gammalegs);
  free(op_pos);
  free(link_list);


}
