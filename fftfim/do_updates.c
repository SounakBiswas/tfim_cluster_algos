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
  int site0,site1,site2,site3;
  double k;
  int ransite,ranplaq;
  double P_add,P_del,P_site;
  k=beta*(nsites*h+nplaqs*2*jising);
  P_site=((nsites*beta*h)/k);
  for(i=0;i<opstr_l;i++) {
    if(opstr[i]==-1){//adding diagonal operators at identities
      P_add=k/(double)(opstr_l-n_niop);
      if(genrand_real2()<P_add){
        if(genrand_real2()< P_site){ //add a single site operator
          ransite=(int)(genrand_real2()*NSITES);
          opstr[i]=nplaqs+ransite;
          n_niop++;
        } 
        else{// attempt to add a plaq operator
          ranplaq=(int)(genrand_real2()*nplaqs);
          site0=plaq[ranplaq][0];
          site1=plaq[ranplaq][1];
          site2=plaq[ranplaq][2];
          site3=plaq[ranplaq][3];
          int eplaq=sigma[site0]*sigma[site1]-sigma[site0]*sigma[site2]+sigma[site2]*sigma[site3]+sigma[site1]*sigma[site3];
          if(eplaq== 2){// check if a plaq operator is allowed
            opstr[i]=ranplaq;
            n_niop++;
            n_plaqop++;
          }
        }

      }
    }
    else if(opstr[i]<(nplaqsandsites)){ 
      P_del=(double)(opstr_l-n_niop+1.0)/k;
      if(genrand_real2()<P_del){
        n_niop--;
        if(opstr[i]<(nplaqs)) n_plaqop--;	
        opstr[i]=-1;
      }
    }  
    else  { //update spin state
      sigma[opstr[i]-nplaqsandsites]*=-1;
    }     
  }
  FILE * fp;
  //fp=fopen("diagup","w");
  //for(i=0;i<opstr_l;i++)
  //fprintf(fp,"%d %d  %d %d\n",i,opstr[i],n_niop,n_plaqop);
  //fclose(fp);
  /* only exists in warmup */
  if(n_niop>(0.6*opstr_l)){// adjust length of operator string, should be done within the equilibration.
    new_opstr_l=opstr_l*1.5;
    opstr=(int *)realloc(opstr,new_opstr_l*sizeof(int));// reallocate memory
    divider=(int *)realloc(divider,new_opstr_l*sizeof(int));// reallocate memory
    for(i=opstr_l;i<new_opstr_l;i++)
      opstr[i]=divider[i]=-1;
    opstr_l=new_opstr_l;
  }
}//end of diagonal with adjust

void do_diag(){
  double genrand_real2(void);
  int i;
  int site0,site1,site2,site3;
  double k;
  int ransite,ranplaq;
  double P_add,P_del,P_site;
  k=beta*(nsites*h+nplaqs*2*jising);
  P_site=((nsites*beta*h)/k);
  for(i=0;i<opstr_l;i++) {
    if(opstr[i]==-1){//adding diagonal operators at identities
      P_add=k/(double)(opstr_l-n_niop);
      if(genrand_real2()<P_add){
        if(genrand_real2()< P_site){ //add a single site operator
          ransite=(int)(genrand_real2()*NSITES);
          opstr[i]=nplaqs+ransite;
          n_niop++;
        } 
        else{// attempt to add a plaq operator
          ranplaq=(int)(genrand_real2()*nplaqs);
          site0=plaq[ranplaq][0];
          site1=plaq[ranplaq][1];
          site2=plaq[ranplaq][2];
          site3=plaq[ranplaq][3];
          int eplaq=sigma[site0]*sigma[site1]-sigma[site0]*sigma[site2]+sigma[site2]*sigma[site3]+sigma[site1]*sigma[site3];
          //printf("eplaq %d",eplaq);
          //printf(" %d %d %d %d %d",sigma[site0],sigma[site2],sigma[site3],sigma[site1],sigma[site0]);
          //getchar();
          if(eplaq== 2 ){// check if a plaq operator is allowed
            opstr[i]=ranplaq;
            n_niop++;
            n_plaqop++;
          }
        }

      }
    }
    else if(opstr[i]<(nplaqsandsites)){ 
      P_del=(double)(opstr_l-n_niop+1.0)/k;
      if(genrand_real2()<P_del){
        n_niop--;
        if(opstr[i]<(nplaqs)) n_plaqop--;	
        opstr[i]=-1;
      }
    }  
    else  { //update spin state
      sigma[opstr[i]-nplaqsandsites]*=-1;
    }     
  }
}//end of diagonal without adjust


int *label;
int labelmax=0;
int addlabel(){
  labelmax++;
  label[labelmax]=labelmax;
  return labelmax;

}
int find(int x){  // find representative element
  int y=x;int z; 
  while(label[y]!=y)
    y=label[y];
  while(x!=label[x]){// coalesce different labels into one
    int z=label[x];
    label[x]=y;
    x=z;
  }
  return y;

}
int bind(int x, int y){
  int a=find(x);int b=find(y);
  if(a>b)  
    return label[a]=b;
  else
    return label[b]=a;

}

void do_clust(update){//  The Hoshen Kopelman algorithm for Kedars algo
  int* flag;int *cluster;int *nlabels;int *clust_size;
  int i;int p;int j;
  int l,k;int c;
  int leg1,leg2,leg3,leg4;
  label=(int*)malloc((legs+1)*sizeof(int));
  cluster=(int*)malloc(legs*sizeof(int));
  nlabels=(int*)malloc((legs+1)*sizeof(int));
  clust_size=(int*)malloc((legs+1)*sizeof(int));
  double genrand_real2(void);
  labelmax=0;
  for(i=0;i<legs;i++){
    clust_size[i]=cluster[i]=nlabels[i]=0;
  }
  clust_size[legs]=nlabels[legs]=0;
  for(i=0;i<legs;i++){
    p=op_pos[i]; 
    if(opstr[p]>=nplaqs){//not a plaquette operator
      if (cluster[link_list[i]]==0){
        cluster[i]=addlabel(); // put in new cluster
      }
      else
        cluster[i]=cluster[link_list[i]];
    }
    else{
      //printf("legs %d p %d div %d \n",i,p,divider[p]);
      if(divider[p]>3){
        if( divider[p]==5 ){
          leg1=i;
          leg2=i+1;
          leg3=i+2;
          leg4=i+3;

        }
        else if(divider[p]==4){
          leg1=i;
          leg2=i+2;
          leg3=i+1;
          leg4=i+3;

        }
        switch((!cluster[link_list[leg1]])+(!cluster[link_list[leg2]])){ // 4 leg part
          case 2 : 
            cluster[leg1]=cluster[leg2]=cluster[leg1+4]=cluster[leg2+4]=addlabel();
            break;
          case 1 :
            cluster[leg1]=cluster[leg2]=cluster[leg1+4]=cluster[leg2+4]=max(cluster[link_list[leg1]],cluster[link_list[leg2]]);
            break;
          case 0 :
            cluster[leg1]=cluster[leg2]=cluster[leg1+4]=cluster[leg2+4]=bind(cluster[link_list[leg1]],cluster[link_list[leg2]]);

        }
        switch((!cluster[link_list[leg3]])+(!cluster[link_list[leg4]])){ // 4 leg part
          case 2 : 
            cluster[leg3]=cluster[leg4]=cluster[leg3+4]=cluster[leg4+4]=addlabel();
            break;
          case 1 :
            cluster[leg3]=cluster[leg4]=cluster[leg3+4]=cluster[leg4+4]=max(cluster[link_list[leg3]],cluster[link_list[leg4]]);
            break;
          case 0 :
            cluster[leg3]=cluster[leg4]=cluster[leg3+4]=cluster[leg4+4]=bind(cluster[link_list[leg3]],cluster[link_list[leg4]]);

        }

      }

      else{

        leg1=i+divider[p];

        if (cluster[link_list[leg1]]==0){   
          cluster[leg1]=cluster[leg1+4]=addlabel(); // put in new cluster
        }
        else
          cluster[leg1]=cluster[leg1+4]=cluster[link_list[leg1]];
        leg2=i+((divider[p]+1)%4);
        leg3=i+((divider[p]+2)%4);
        leg4=i+((divider[p]+3)%4);
        //printf("p %d divp %d op %d \n",p,divider[p],opstr[p]);
        //printf("i %d, legs %d leg1 %d leg2 %d leg3 %d leg4 %d \n",i,legs,leg1,leg2,leg3,leg4);
        //printf("i %d, legs %d leg1 %d leg2 %d leg3 %d leg4 %d \n",i,legs,link_list[leg1],link_list[leg2],link_list[leg3],link_list[leg4]);
        //getchar();
        switch((!cluster[link_list[leg2]])+(!cluster[link_list[leg3]])+(!cluster[link_list[leg4]])){ // 6 leg part
          case 3 :
            cluster[leg2]=cluster[leg3]=cluster[leg4]=cluster[leg4+4]=cluster[leg2+4]=cluster[leg3+4]=addlabel();
            break;
          case 2 :
            if(cluster[link_list[leg2]]>0)
              cluster[leg3]=cluster[leg4]=cluster[leg3+4]=cluster[leg4+4]=cluster[leg2]=cluster[leg2+4]=cluster[link_list[leg2]];

            else if (cluster[link_list[leg3]]>0)
              cluster[leg2]=cluster[leg3]=cluster[leg4]=cluster[leg3+4]=cluster[leg4+4]=cluster[leg2+4]=cluster[link_list[leg3]];

            else 
              cluster[leg2]=cluster[leg3]=cluster[leg4]=cluster[leg3+4]=cluster[leg4+4]=cluster[leg2+4]=cluster[link_list[leg4]];

            break;
          case 1 :
            if (cluster[link_list[leg2]]==0)
              cluster[leg2]=cluster[leg3]=cluster[leg4]=cluster[leg2+4]=cluster[leg3+4]=cluster[leg4+4] =bind(cluster[link_list[leg3]],cluster[link_list[leg4]]);
            else if (cluster[link_list[leg3]]==0)
              cluster[leg2]=cluster[leg3]=cluster[leg4]=cluster[leg2+4]=cluster[leg3+4]=cluster[leg4+4] =bind(cluster[link_list[leg2]],cluster[link_list[leg4]]);
            else  
              cluster[leg2]=cluster[leg3]=cluster[leg4]=cluster[leg2+4]=cluster[leg3+4]=cluster[leg4+4] =bind(cluster[link_list[leg2]],cluster[link_list[leg3]]);
            break;
          case 0 :
            cluster[leg2]=cluster[leg3]= bind(cluster[link_list[leg2]],cluster[link_list[leg3]]);
            cluster[leg2]=cluster[leg3]=cluster[leg4]=cluster[leg2+4]=cluster[leg3+4]=cluster[leg4+4]=bind(cluster[link_list[leg4]],cluster[leg3]);
            break;

        }
      }



      i=i+7;

    }

  }
  //FILE *fp;
  //fp=fopen("pre.dat","w");
  //for (i=0;i<legs;i++){
  //  fprintf(fp,"%d %d \n",i,cluster[i]);
  //}
  //fclose(fp);
  //fp=fopen("firsts.dat","w");
  //for (i=0;i<nsites;i++){
  //  fprintf(fp,"%d %d %d %d %d \n",i,first[i],last[i],cluster[first[i]],cluster[last[i]]);

  //}
  //fclose(fp);

  //fp=fopen("labels.dat","w");
  //for (i=1;i<labelmax;i++){
  //  fprintf(fp,"%d %d \n",i,label[i]);

  //}
  //fclose(fp);

  for(i=0;i<nsites;i++){ 
    if(first[i]!=-1) {
      cluster[first[i]]=cluster[last[i]]=bind(cluster[first[i]],cluster[last[i]]);
    }
  }
  //fp=fopen("post.dat","w");
  //for (i=0;i<legs;i++){
  //  fprintf(fp,"%d %d \n",i,cluster[i]);

 // }
 // fclose(fp);

  labelmax=0;
  for(i=0;i<legs;i++){
    cluster[i]=find(cluster[i]);
    if(nlabels[cluster[i]]==0){
      labelmax++;
      nlabels[cluster[i]]=labelmax;
      cluster[i]=labelmax;
      clust_size[labelmax]++;
    }
    else{
      cluster[i]=nlabels[cluster[i]];
      clust_size[cluster[i]]++;
    }
  }
  if (take_stat_bool==1){
   int m;
   num_cluster+=labelmax;
  for(i=1;i<=labelmax;i++){
    m=(int)(N_CLUST_HIST_BINS*(((double)clust_size[i])/((double)legs)));
    hist_clust_size[m]++;
    if(clust_size[i]<4000)
       histinit[clust_size[i]]++;
  }
  }
  free(nlabels);
  flag=(int*)malloc((labelmax+1)*sizeof(int));
  flag[0]=-2;
  for(i=1;i<=labelmax;i++)
    flag[i]=(genrand_real2()<0.5);
  for(i=0;i<legs;i++)
    if(flag[cluster[i]]==1){
      p=op_pos[i];
      // putchar('a');
      if((opstr[p]>=nplaqs)&&(opstr[p]<nplaqsandsites))
        opstr[p]+=nsites;
      else if(opstr[p]>=nplaqsandsites)
        opstr[p]-=nsites;

    }
  for(i=0;i<nsites;i++){
    if (first[i]==-1)
      sigma[i]=(genrand_real2()>0.5)?sigma[i]:-sigma[i];
    else 
      sigma[i]=(flag[cluster[first[i]]]==1)?-sigma[i]:sigma[i];
  }

  free(op_pos);
  free(link_list);
  free(cluster);
  free(flag);
  free(label);
  free(clust_size);
  //printf("step\n");
  //printf("labelmax %d\n",labelmax);
  //getchar();
}



