#include<stdio.h>
#include<stdlib.h>
#include<assert.h>
#include<math.h>
#include"global.h"
#include"mt19937ar.h"
void makelinks(){ // type of updat : A,B or C coded as 0 1 or 2
  int i;FILE *fp;
  legs=2*n_niop + 6*n_siteop; // total number of legs
  //printf("testhuge : %d %d %d %d %d %d \n",nsites,nbonds,ndiagops,legs,n_niop,n_siteop);
  //getchar();
  op_pos=(int*)malloc(legs*sizeof(int));
   leg_pos=(int*)malloc(legs*sizeof(int));
  link_list=(int*)malloc(legs*sizeof(int));
  pos_gammalegs=(int*)malloc((n_niop-n_siteop)*2*sizeof(int));
  int gleg_ctr=0;
  int n_leg=0;
  int bond0,bond1,bond2,bond3; // variables denoting bonds for plaq operators
  for(i=0;i<nbonds;i++)
    first[i]=last[i]=-1;
  for(i=0;i<opstr_l;i++){
    if(opstr[i]>=0){
      if((opstr[i])<(2*nsites)){ // if plaquette operator
        op_pos[n_leg]=op_pos[n_leg+1]=op_pos[n_leg+2]=op_pos[n_leg+3]= op_pos[n_leg+4]= op_pos[n_leg+5]=op_pos[n_leg+6]=op_pos[n_leg+7]=i; // update arrays to store corresponding postion in operator sequence for each leg
        leg_pos[n_leg]=0;leg_pos[n_leg+1]=1;leg_pos[n_leg+2]=2; leg_pos[n_leg+3]=3;leg_pos[n_leg+4]=4;leg_pos[n_leg+5]=5;
        leg_pos[n_leg+6]=6;leg_pos[n_leg+7]=7;
        bond0=sitebond[opstr[i]%nsites][0];
        bond1=sitebond[opstr[i]%nsites][1];
        bond2=sitebond[opstr[i]%nsites][2];
        bond3=sitebond[opstr[i]%nsites][3];
        //printf("%d %d %d %d %d \n",opstr[i],bond0,bond1,bond2,bond3);

        if (first[bond0]==-1)
          first[bond0]=n_leg;
        if(last[bond0]!=-1){
          link_list[n_leg]=last[bond0];
          link_list[last[bond0]]=n_leg;
        }
        if (first[bond1]==-1)
          first[bond1]=n_leg+1;
        if(last[bond1]!=-1){
          link_list[n_leg+1]=last[bond1];
          link_list[last[bond1]]=n_leg+1;
        }


        if(first[bond2]==-1)
          first[bond2]=n_leg+2;
        if(last[bond2]!=-1){
          link_list[n_leg+2]=last[bond2];link_list[last[bond2]]=n_leg+2;
        }

        if(first[bond3]==-1)
          first[bond3]=n_leg+3;
        if(last[bond3]!=-1){
          link_list[n_leg+3]=last[bond3];
          link_list[last[bond3]]=n_leg+3;
        }
        last[bond0]=n_leg+4;
        last[bond1]=n_leg+5;
        last[bond2]=n_leg+6;
        last[bond3]=n_leg+7;

        n_leg=n_leg+8;
      }
      else{  // for single spin operators
        op_pos[n_leg]=op_pos[n_leg+1]=i;
        leg_pos[n_leg]=0;leg_pos[n_leg+1]=1;
        bond0=(opstr[i]-2*nsites)%nbonds;
        if(opstr[i]>=ndiagops)
          sigma[opstr[i]-ndiagops]*=-1;
        if(first[bond0]==-1)
          first[bond0]=n_leg;
        if(last[bond0]!=-1){
          link_list[n_leg]=last[bond0];
          link_list[last[bond0]]=n_leg;
        }
        last[bond0]=n_leg+1;
        pos_gammalegs[gleg_ctr]=n_leg;
        pos_gammalegs[gleg_ctr+1]=n_leg+1;
        gleg_ctr+=2;

        n_leg=n_leg+2;
      }

    }

  } 
  for(i=0;i<nbonds;i++){    // connect links across the boundary.
    if(last[i]!=-1){ 
      link_list[first[i]]=last[i];
      link_list[last[i]]=first[i];
    }
  }



}

