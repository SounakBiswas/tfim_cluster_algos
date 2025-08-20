#include<stdio.h>
#include<stdlib.h>
#include<assert.h>
#include<math.h>
#include"global.h"
#include"mt19937ar.h"
#define sign 1
void do_diag(){
  double genrand_real2(void);
  int i;
  double k;
  int ransite,ranbond;
  double P_add,P_del;
  k=beta*(nsites*h+6*nsites*jising);
  for(i=0;i<opstr_l;i++) {
    P_add=k/(double)(opstr_l-n_niop);
    P_del=(double)(opstr_l-n_niop+1.0)/k;
    if(opstr[i]==-1){//adding diagonal operators at identities
      if(genrand_real2()<P_add){
        ranbond=(int)(genrand_real2()*3*nsites);
        ransite=ranbond/3;
        if(genrand_real2()<((nsites*beta*h)/k)){ //add a single site operator
          opstr[i]=3*nsites+ransite;
          n_niop++;
        } 
        else{// attempt to add a bond operator
          if(sigma[ransite]==sign*sigma[get_nbr[ransite][ranbond%3]]){// check if a bond operator is allowed
            opstr[i]=ranbond;
            n_niop++;
          }
        }   

      }
    }
    else if(opstr[i]<(4*nsites)){ // update propagated states for spin-flip operators
      if(genrand_real2()<P_del){
        opstr[i]=-1;
        n_niop--;
      }
    }  
    else  {
      sigma[opstr[i]-4*nsites]*=-1;
    }     
  }
  if(n_niop>(0.6*opstr_l)){// adjust length of operator string, should be done within the equilibration.
    new_opstr_l=opstr_l*1.5;
    opstr=(int *)realloc(opstr,new_opstr_l*sizeof(int));// reallocate memory
    for(i=opstr_l;i<new_opstr_l;i++)
      opstr[i]=-1;
    opstr_l=new_opstr_l;
  }

}





void do_clust(){
  int *pocket;int *cluster;int* visits; 
  int pckt_countr,clst_countr;   // the position of last element added to cluster and pocket  
  int i;int op_posn;int j;
  int leg0;int leg;
  pocket=(int*)malloc(legs*sizeof(int));
  cluster=(int*)malloc(legs*sizeof(int));
  visits=(int*)malloc(legs*sizeof(int)); // visits denotes the legs already added to the cluster. Stores 1 or -1 depending on whether leg is flipped
  double genrand_real2(void);
  int flag;
  for(i=0;i<legs;i++)
    visits[i]=0;
  for(i=0;i<legs;i++)
    if((visits[i]==0)&&(link_list[i]!=-1)){ // if leg is not already added to cluster
      flag=(genrand_real2()>0.5)?1:-1;    // to flip or not to flip
      pckt_countr=clst_countr=0;
      pocket[pckt_countr]=cluster[clst_countr]=i;  //start cluster with leg i
      visits[pocket[pckt_countr]]=flag;  
      while(pckt_countr>=0){
        leg=pocket[pckt_countr];    //leg gives the leg from which we are expanding the cluster and adding more terms to the pocket   
        pckt_countr--;       // remove present leg from the pocket
        if (visits[link_list[leg]]==0){  // add the leg linked to leg being processed
          pckt_countr++;clst_countr++;
          pocket[pckt_countr]=cluster[clst_countr]=link_list[leg];
          visits[link_list[leg]]=flag;
        }
        op_posn=op_pos[leg];
        if(opstr[op_posn]<nplaqs){    // If its an Ising operator
          leg0=leg-leg_pos[leg];  // get zeroth leg of Ising operator

          if(visits[leg0]==0){  // branch out the cluster formation from all 4 legs of the Ising vertex
            pckt_countr++;clst_countr++;
            pocket[pckt_countr]=cluster[clst_countr]=leg0;
            visits[leg0]=flag;
          } 

          if(visits[leg0+1]==0){
            pckt_countr++;clst_countr++;
            pocket[pckt_countr]=cluster[clst_countr]=leg0+1;
            visits[leg0+1]=flag;
          } 

          if(visits[leg0+2]==0){
            pckt_countr++;clst_countr++;
            pocket[pckt_countr]=cluster[clst_countr]=leg0+2;
            visits[leg0+2]=flag;
          } 

          if(visits[leg0+3]==0){
            pckt_countr++;clst_countr++;
            pocket[pckt_countr]=cluster[clst_countr]=leg0+3;
            visits[leg0+3]=flag;
          } 
        }
      }

      if(flag==1){  // Change single spin operators
        for(j=0;j<=clst_countr;j++){
          op_posn=op_pos[cluster[j]];
          if((opstr[op_posn]>=3*nsites)&&(opstr[op_posn]<4*NSITES))
            opstr[op_posn]+=nsites;
          else if(opstr[op_posn]>=4*nsites)
            opstr[op_posn]-=nsites;
        }
      }
    }



  for(i=0;i<nsites;i++){  // Update the spin states appearing in trace depending on whether leg first[i] is flipped
    if(first[i]==-1){
      if(genrand_real2()>0.5)
        sigma[i]*=-1;}
    else if(visits[first[i]]==1)
      sigma[i]*=-1;

  }
  free(pocket);
  free(cluster);
  free(op_pos);
  free(leg_pos);
  free(link_list);
  free(visits);
}






