#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#define TAU_MAX 1000
void main(){
  int files=10;
  char fname[250];
  char file_path[250];
  int i,j,k;
  double temp=0.2000;
  double jp=1.0;
  double H=0.3000;
  int lx=24;
  int ctr;
  FILE *fp;
  double op[100];
  double err[100];
  double opt,ert;
  int tau;
  double op1;
  for(i=0;i<100;i++)
	  op[k]=0;
  sprintf(file_path,"./outfiles_plots/");
  for(i=1;i<=files;i++){
  sprintf(fname,"%ss%dclusterstL%dj%.4lft%.4lfh%.4lf",file_path,i,lx,jp,temp,H);
  printf("%s \n",fname);
  
  fp=fopen(fname,"r");
  for(k=0;k<100;k++){
      fscanf(fp,"%d %lf\n",&tau,&op1);
      op[k]+= op1/(files*1.0);
  }
  fclose(fp);
  }
  sprintf(fname,"./merged/clusterstL%dj%.4lft%.4lfh%.4lf",lx,jp,temp,H,i);
  fp=fopen(fname,"w");
  for(k=0;k<100;k++){
      fprintf(fp,"%d %lf\n",k,op[k]);
    
  }
fclose(fp);


}

