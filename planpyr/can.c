#include<stdio.h>
#include<stdlib.h>
#include<assert.h>
#include<math.h>
#include"global.h"
#include"mt19937ar.h"
#include <assert.h>
void canonical(){
  long int i ;  
  int current_leg,start_leg;
  int pos1,pos2,x,y;
  int ctr,fail,count;

  int next_leg,first_leg;
  int * clus;
  clus=(int *)malloc((n_niop+1)*sizeof(int));
  int update_ctr;
  int op,op_p,bond;
  int direction;
  int site;

  if(n_niop!=n_siteop){

  for(update_ctr=0;update_ctr<wolfsteps;update_ctr++){
    i =(int)(genrand_real2()*2.0*(n_niop-n_siteop));
    start_leg= current_leg =pos_gammalegs[i];
    direction=start_leg%2?-1:1;
    bond=(opstr[op_pos[start_leg]]-2*nsites)%nbonds;
    op=opstr[op_pos[start_leg]];
    clus[0]=op_pos[start_leg];
    //printf("start pos op %d %d \n",op_pos[start_leg],opstr[clus[0]]);
    ctr=0;
    fail=0;
    count=0;
    //  printf("nsites %d \n",nsites);
    //make 1-D clus
    while(1){
      ctr++;
      next_leg=link_list[current_leg];
      op_p=op_pos[next_leg];
      //printf("ctr=%d\n",ctr);
      clus[ctr]=op_p;
      //printf("%d %d %d cleg=%d, next_leg=%d \n",op_p,opstr[op_p],ctr,current_leg,next_leg);
      //getchar();
      //  printf("clust %d %d %d %d \n",clus[0],clus[1],clus[2],clus[3]);
      if(opstr[op_p]>=2*nsites)  //loop terminates
        break;
      if(minority[op_p]==bond){ //loop fails
      //if(opstr[op_p]<2*nsites){ //loop fails
        fail=1;
        break;
      }
      if(opstr[op_p]<nsites)
        count--;
      else
        count++;
      assert(opstr[op_p]<2*nsites);

      current_leg=next_leg-4*direction;
    }
    double rand=genrand_real2();
    double wt=pow((3.0/4.0),count);
    //printf("ctr=%d, start=%d, rand=%f, wt=%f, count=%d, fail=%d, accept=%d\n",ctr,start_leg,rand,wt,count,fail,(rand<wt)&&(fail==0));
    //getchar();

    if((fail==0)&&(rand<wt)){
      //printf("accept flip\n");
      //update starting operator
      op=opstr[clus[0]];
      //printf("%d %d\n",op,clus[0]);
      assert(op>=2*nsites);
      if(op>=ndiagops)
        op-=nbonds;
      else op+=nbonds;
      opstr[clus[0]]=op;

      //update ending operator
      op=opstr[clus[ctr]];
      assert(op>=2*nsites);
      if(op>=ndiagops)
        op-=nbonds;
      else op+=nbonds;
      opstr[clus[ctr]]=op;

      //update string of J operators
      for(i=1;i<ctr;i++){
        op_p=clus[i];
        op=opstr[op_p];
        assert(op<2*nsites);
        //Change 3/1 tetrahedra
        if(op<nsites){
          assert(op< nsites);
          opstr[op_p]+=nsites;
          site=opstr[op_p]%nsites;
          if(bond/2==site)
            pos1=bond%2;
          else
            pos1=2+bond%2;

          if(minority[op_p]/2==site)
            pos2=minority[op_p]%2;
          else
            pos2=2+minority[op_p]%2;
          assert(bond!=minority[op_p]);
          if((pos1+pos2)%4==1)
            minority[op_p]=-2;
          else if ((pos1+pos2)%4==3)
            minority[op_p]=-3;
          else
            minority[op_p]=-4;

        }
        //change 2/2 tetrahedra
        else{
          assert((op>=nsites)&&(op<2*nsites));
          opstr[op_p]-=nsites;
          site=opstr[op_p]%nsites;
          if(bond/2==site)
            pos1=bond%2;
          else
            pos1=2+bond%2;
          y=pos1/2;
          x=(pos1%2+y)%2;
          if(minority[op_p]==-2)
            x=(x+1)%2;
          else if(minority[op_p]==-3)
            y=(y+1)%2;
          else{
            assert(minority[op_p]==-4);
            x=(x+1)%2;
            y=(y+1)%2;
          }
          pos2=(x+y)%2+2*y;
          //printf("%d %d %d",minority[op_p],pos1,pos2);
          //getchar();
          //minority[op_p]=bond-(bond%4)+pos2;
          minority[op_p]=sitebond[op-nsites][pos2];

        }
        //        printf("c3 %d %d, i=%d , ctr=%d\n",op_p,opstr[op_p],i,ctr);

      }

      //flip spin, if applicable
      if((start_leg<next_leg)&&(direction==1))
        sigma[bond]*=-1;
      if((start_leg>next_leg)&&(direction==-1))
        sigma[bond]*=-1;

    }
  }
  }
  free(clus);


}

