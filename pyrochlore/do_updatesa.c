#include<stdio.h>
#include<stdlib.h>
#include<assert.h>
#include<math.h>
#include"global.h"
#include"mt19937ar.h"
#define max(a,b) ((a>b)?a:b)
void do_diag_withadjust(){
  double genrand_real2(void);
  int i;
  int bond0,bond1,bond2,bond3;
  double k;
  int ransite,ranbond;
  double P_add,P_del,P_bond,P_site1;
  int eplaq;
  k=beta*(nbonds*h+nsites*6*jp+nsites*8*jp);
  P_bond=((nbonds*beta*h)/k);
  P_site1=((nsites*beta*6*jp)/k);
  //printf("probabs pbond psite1 %f %f %d\n",P_bond,P_site1+P_bond,nbonds);
  double rand;

  k=beta*(nbonds*h);
  for(i=0;i<opstr_l;i++) {
    if(opstr[i]==-1){//adding diagonal operators at identities
      minority[i]=-1;
      P_add=k/(double)(opstr_l-n_niop);
      ranbond=(int)(genrand_real2()*nbonds);
      if(genrand_real2()<P_add){
        opstr[i]=2*nsites+ranbond;
        n_niop++;
      }

    }
    else if((opstr[i]<ndiagops)&&(opstr[i]>=2*nsites)){ 
      minority[i]=-1;
      P_del=(double)(opstr_l-n_niop+1.0)/k;
      if(genrand_real2()<P_del){
        n_niop--;
        opstr[i]=-1;
      }
    }  
  }
  k=beta*(nsites*jp);
  for(i=0;i<opstr_l;i++) {
    if(opstr[i]==-1){//adding diagonal operators at identities
      minority[i]=-1;
      ransite=(int)(genrand_real2()*nsites);
      bond0=sitebond[ransite][0];
      bond1=sitebond[ransite][1];
      bond2=sitebond[ransite][2];
      bond3=sitebond[ransite][3];
      eplaq=(sigma[bond0]+sigma[bond1]+sigma[bond2]+sigma[bond3]);


      if(abs(eplaq)==2){
        //Update minority array

        P_add=k*6/(double)(opstr_l-n_niop);
        if(genrand_real2()<P_add){
          if((eplaq>0)!=(sigma[bond0]>0))
            minority[i]=bond0;
          else if((eplaq>0)!=(sigma[bond1]>0))
            minority[i]=bond1;
          else if((eplaq>0)!=(sigma[bond2]>0))
            minority[i]=bond2;
          else
            minority[i]=bond3;
          opstr[i]=ransite;
        //printf("%d %d %d %d\n",bond0,bond1,bond2,bond3);
        //printf("%d %d %d %d\n",sigma[bond0],sigma[bond1],sigma[bond2],sigma[bond3]);
        //printf("min=%d\n",minority[i]);
        //getchar();
          n_niop++;
          n_siteop++;
        }
      }
      else if(eplaq==0){
        P_add=k*8/(double)(opstr_l-n_niop);
        if(genrand_real2()<P_add){
          opstr[i]=nsites+ransite;
          n_niop++;
          n_siteop++;

          if(sigma[bond0]==sigma[bond1])
            minority[i]=-2;
          else if((sigma[bond0]==sigma[bond3]))
            minority[i]=-3;
          else 
            minority[i]=-4;
        }



      }
    }
    else if((opstr[i]<nsites)){ 
      P_del=(double)(opstr_l-n_niop+1.0)/(k*6.0);
      if(genrand_real2()<P_del){
        n_niop--;
        n_siteop--;
        opstr[i]=-1;
        minority[i]=-1;
      }
      else{
        bond0=sitebond[opstr[i]][0];
        bond1=sitebond[opstr[i]][1];
        bond2=sitebond[opstr[i]][2];
        bond3=sitebond[opstr[i]][3];
        eplaq=(sigma[bond0]+sigma[bond1]+sigma[bond2]+sigma[bond3]);
        if((eplaq>0)!=(sigma[bond0]>0))
          minority[i]=bond0;
        else if((eplaq>0)!=(sigma[bond1]>0))
          minority[i]=bond1;
        else if((eplaq>0)!=(sigma[bond2]>0))
          minority[i]=bond2;
        else
          minority[i]=bond3;



      }
    }  
    else if((opstr[i]>=nsites)&&(opstr[i]<2*nsites)){ 
      P_del=(double)(opstr_l-n_niop+1.0)/(k*8.0);
      if(genrand_real2()<P_del){
        opstr[i]=-1;
        n_niop--;
        n_siteop--;
      }
      else{
        bond0=sitebond[opstr[i]-nsites][0];
        bond1=sitebond[opstr[i]-nsites][1];
        bond2=sitebond[opstr[i]-nsites][2];
        bond3=sitebond[opstr[i]-nsites][3];
        if(sigma[bond0]==sigma[bond1])
          minority[i]=-2;
        else if((sigma[bond0]==sigma[bond3]))
          minority[i]=-3;
        else 
          minority[i]=-4;


      }
    }  
    else if(opstr[i]>=ndiagops)  { //update spin state
      sigma[opstr[i]-ndiagops]*=-1;
    }     
  }


  /* only exists in warmup */
  if(n_niop>(0.6*opstr_l)){// adjust length of operator string, should be done within the equilibration.
    new_opstr_l=opstr_l*1.5;
    opstr=(int *)realloc(opstr,new_opstr_l*sizeof(int));// reallocate memory
    divider=(int *)realloc(divider,new_opstr_l*sizeof(int));// reallocate memory
    minority=(int *)realloc(minority,new_opstr_l*sizeof(int));// reallocate memory
    for(i=opstr_l;i<new_opstr_l;i++)
      opstr[i]=divider[i]=minority[i]=-1;
    opstr_l=new_opstr_l;
  }
}//end of diagonal with adjust
void do_diag(){
  double genrand_real2(void);
  int i;
  int bond0,bond1,bond2,bond3;
  double k;
  int ransite,ranbond;
  double P_add,P_del,P_bond,P_site1;
  int eplaq;
  k=beta*(nbonds*h+nsites*6*jp+nsites*8*jp);
  P_bond=((nbonds*beta*h)/k);
  P_site1=((nsites*beta*6*jp)/k);
  //printf("probabs pbond psite1 %f %f %d\n",P_bond,P_site1+P_bond,nbonds);
  double rand;

  k=beta*(nbonds*h);
  for(i=0;i<opstr_l;i++) {
    if(opstr[i]==-1){//adding diagonal operators at identities
      minority[i]=-1;
      P_add=k/(double)(opstr_l-n_niop);
      ranbond=(int)(genrand_real2()*nbonds);
      if(genrand_real2()<P_add){
        opstr[i]=2*nsites+ranbond;
        n_niop++;
      }

    }
    else if((opstr[i]<ndiagops)&&(opstr[i]>=2*nsites)){ 
      minority[i]=-1;
      P_del=(double)(opstr_l-n_niop+1.0)/k;
      if(genrand_real2()<P_del){
        n_niop--;
        opstr[i]=-1;
      }
    }  
  }
  k=beta*(nsites*jp);
  for(i=0;i<opstr_l;i++) {
    if(opstr[i]==-1){//adding diagonal operators at identities
      minority[i]=-1;
      ransite=(int)(genrand_real2()*nsites);
      bond0=sitebond[ransite][0];
      bond1=sitebond[ransite][1];
      bond2=sitebond[ransite][2];
      bond3=sitebond[ransite][3];
      eplaq=(sigma[bond0]+sigma[bond1]+sigma[bond2]+sigma[bond3]);


      if(abs(eplaq)==2){
        //Update minority array

        P_add=k*6/(double)(opstr_l-n_niop);
        if(genrand_real2()<P_add){
          if((eplaq>0)!=(sigma[bond0]>0))
            minority[i]=bond0;
          else if((eplaq>0)!=(sigma[bond1]>0))
            minority[i]=bond1;
          else if((eplaq>0)!=(sigma[bond2]>0))
            minority[i]=bond2;
          else
            minority[i]=bond3;
          opstr[i]=ransite;
          n_niop++;
          n_siteop++;
        }
      }
      else if(eplaq==0){
        P_add=k*8/(double)(opstr_l-n_niop);
        if(genrand_real2()<P_add){
          opstr[i]=nsites+ransite;
          n_niop++;
          n_siteop++;

          if(sigma[bond0]==sigma[bond1])
            minority[i]=-2;
          else if((sigma[bond0]==sigma[bond3]))
            minority[i]=-3;
          else 
            minority[i]=-4;
        }



      }
    }
    else if((opstr[i]<nsites)){ 
      P_del=(double)(opstr_l-n_niop+1.0)/(k*6.0);
      if(genrand_real2()<P_del){
        n_niop--;
        n_siteop--;
        opstr[i]=-1;
        minority[i]=-1;
      }
      else{
        bond0=sitebond[opstr[i]][0];
        bond1=sitebond[opstr[i]][1];
        bond2=sitebond[opstr[i]][2];
        bond3=sitebond[opstr[i]][3];
        eplaq=(sigma[bond0]+sigma[bond1]+sigma[bond2]+sigma[bond3]);
        if((eplaq>0)!=(sigma[bond0]>0))
          minority[i]=bond0;
        else if((eplaq>0)!=(sigma[bond1]>0))
          minority[i]=bond1;
        else if((eplaq>0)!=(sigma[bond2]>0))
          minority[i]=bond2;
        else
          minority[i]=bond3;



      }
    }  
    else if((opstr[i]>=nsites)&&(opstr[i]<2*nsites)){ 
      P_del=(double)(opstr_l-n_niop+1.0)/(k*8.0);
      if(genrand_real2()<P_del){
        opstr[i]=-1;
        n_niop--;
        n_siteop--;
      }
      else{
        bond0=sitebond[opstr[i]-nsites][0];
        bond1=sitebond[opstr[i]-nsites][1];
        bond2=sitebond[opstr[i]-nsites][2];
        bond3=sitebond[opstr[i]-nsites][3];
        if(sigma[bond0]==sigma[bond1])
          minority[i]=-2;
        else if((sigma[bond0]==sigma[bond3]))
          minority[i]=-3;
        else 
          minority[i]=-4;


      }
    }  
    else if(opstr[i]>=ndiagops)  { //update spin state
      sigma[opstr[i]-ndiagops]*=-1;
    }     
  }


}


//int *label;
//int labelmax=0;
//int addlabel(){
//  labelmax++;
//  label[labelmax]=labelmax;
//  return labelmax;
//
//}
//int find(int x){  // find representative element
//  int y=x;int z; 
//  while(label[y]!=y)
//    y=label[y];
//  while(x!=label[x]){// coalesce different labels into one
//    int z=label[x];
//    label[x]=y;
//    x=z;
//  }
//  return y;
//
//}
//int bind(int x, int y){
//  int a=find(x);int b=find(y);
//  if(a>b)  
//    return label[a]=b;
//  else
//    return label[b]=a;
//
//}
//
//void do_clust(update){//  The Hoshen Kopelman algorithm for Kedars algo
//  int* flag;int *cluster;int *nlabels;int *clust_size;
//  int i;int p;int j;
//  int l,k;int c;
//  int leg1,leg2,leg3,leg4;
//  label=(int*)malloc((legs+1)*sizeof(int));
//  cluster=(int*)malloc(legs*sizeof(int));
//  nlabels=(int*)malloc((legs+1)*sizeof(int));
//  clust_size=(int*)malloc((legs+1)*sizeof(int));
//  double genrand_real2(void);
//  labelmax=0;
//  flips=0;
//  int ctr1;int ctr2;
//  ctr1=ctr2=0;
//  for(i=0;i<opstr_l;i++){
//    if (opstr[i]>=ndiagops) 
//      ctr1++;
//  }
//  for(i=0;i<legs;i++){
//    clust_size[i]=cluster[i]=nlabels[i]=0;
//  }
//  clust_size[legs]=nlabels[legs]=0;
//  for(i=0;i<legs;i++){
//    p=op_pos[i]; 
//    //printf("opstr %d %d %d\n",p,opstr[p],divider[p]);
//    if(opstr[p]>=(2*nsites)){//not a plaquette operator
//      if (cluster[link_list[i]]==0){
//        cluster[i]=addlabel(); // put in new cluster
//      }
//      else
//        cluster[i]=cluster[link_list[i]];
//    }
//    else{
//      if(divider[p]==0){
//        leg1=i;
//        leg2=i+1;
//        leg3=i+2;
//        leg4=i+3;
//      }
//      else if(divider[p]==1){
//        leg1=i;
//        leg2=i+3;
//        leg3=i+1;
//        leg4=i+2;
//      }
//      else{
//        leg1=i;
//        leg2=i+2;
//        leg3=i+1;
//        leg4=i+3;
//      }
//      //printf("%d %d %d %d %d",divider[p],leg1,leg2,leg3,leg4);
//      //getchar();
//      if(divider[p]==3){
//        if(cluster[link_list[leg1]]==0)
//          cluster[leg1]=cluster[leg1+4]=addlabel();
//        else
//          cluster[leg1]=cluster[leg1+4]=cluster[link_list[leg1]];
//
//        if(cluster[link_list[leg2]]==0)
//          cluster[leg2]=cluster[leg2+4]=cluster[leg1];
//        else
//          cluster[leg2]=cluster[leg2+4]=bind(cluster[link_list[leg2]],cluster[leg1]);
//
//        if(cluster[link_list[leg3]]==0)
//          cluster[leg3]=cluster[leg3+4]=cluster[leg2];
//        else
//          cluster[leg3]=cluster[leg3+4]=bind(cluster[link_list[leg3]],cluster[leg2]);
//
//        if(cluster[link_list[leg4]]==0)
//          cluster[leg4]=cluster[leg4+4]=cluster[leg3];
//        else
//          cluster[leg4]=cluster[leg4+4]=bind(cluster[link_list[leg4]],cluster[leg3]);
//      }
//      else{
//        if(cluster[link_list[leg1]]==0)
//          cluster[leg1]=cluster[leg1+4]=addlabel();
//        else
//          cluster[leg1]=cluster[leg1+4]=cluster[link_list[leg1]];
//
//        if(cluster[link_list[leg2]]==0)
//          cluster[leg2]=cluster[leg2+4]=cluster[leg1];
//        else
//          cluster[leg2]=cluster[leg2+4]=bind(cluster[link_list[leg2]],cluster[leg1]);
//
//        if(cluster[link_list[leg3]]==0)
//          cluster[leg3]=cluster[leg3+4]=addlabel();
//        else
//          cluster[leg3]=cluster[leg3+4]= cluster[link_list[leg3]];
//
//        if(cluster[link_list[leg4]]==0)
//          cluster[leg4]=cluster[leg4+4]=cluster[leg3];
//        else
//          cluster[leg4]=cluster[leg4+4]=bind(cluster[link_list[leg4]],cluster[leg3]);
//      }
//
//
//
//      i=i+7;
//
//
//
//    }
//
//  }
//
//
//
//  for(i=0;i<nbonds;i++){ 
//    if(first[i]!=-1) {
//      cluster[first[i]]=cluster[last[i]]=bind(cluster[first[i]],cluster[last[i]]);
//    }
//  }
//  labelmax=0;
//  for(i=0;i<legs;i++){
//    cluster[i]=find(cluster[i]);
//    if(nlabels[cluster[i]]==0){
//      labelmax++;nlabels[cluster[i]]=cluster[i]=labelmax;
//      clust_size[labelmax]++;
//    }
//    else{
//      cluster[i]=nlabels[cluster[i]];
//      clust_size[cluster[i]]++;
//    }
//  }
//  if (take_stat_bool==1){
//    int m;
//    num_cluster+=labelmax;
//    for(i=1;i<=labelmax;i++){
//      m=(int)(N_CLUST_HIST_BINS*(((double)clust_size[i])/((double)legs)));
//      hist_clust_size[m]++;
//      if(clust_size[i]<4000)
//        histinit[clust_size[i]]++;
//    }
//  }
//  free(nlabels);
//  flag=(int*)malloc((labelmax+1)*sizeof(int));
//  flag[0]=-2;
//  for(i=1;i<=labelmax;i++)
//    //flag[i]=(genrand_real2()<0.5);
//    flag[i]=0;
//  for(i=0;i<legs;i++)
//    if(flag[cluster[i]]==1){
//      p=op_pos[i];
//      // putchar('a');
//      if((opstr[p]>= 2*nsites)&&(opstr[p]<ndiagops))
//        opstr[p]+=nbonds;
//      else if(opstr[p]>=ndiagops)
//        opstr[p]-=nbonds;
//
//    }
//  for(i=0;i<nbonds;i++){
//    if (first[i]==-1)
//      sigma[i]=(genrand_real2()>0.5)?sigma[i]:-sigma[i];
//    else 
//      sigma[i]=(flag[cluster[first[i]]]==1)?-sigma[i]:sigma[i];
//  }
//  for(i=0;i<opstr_l;i++){
//    if (opstr[i]>=ndiagops) 
//      ctr2++;
//  }
//  flips=0;
//  for(i=0;i<legs;i++){
//    p=op_pos[i];
//    // putchar('a');
//    if(opstr[p]>= 2*nsites){
//      if(cluster[i]!=cluster[i+1])
//        flips++;
//      i+=1;
//
//    }
//    else{
//      i+=7;
//
//    }
//  }
//
//  free(op_pos);
//  free(link_list);
//  free(cluster);
//  free(flag);
//  free(label);
//  free(clust_size);
//  free(pos_gammalegs);
//}

void do_clust(){
  free(op_pos);
  free(link_list);
  free(pos_gammalegs);


}


