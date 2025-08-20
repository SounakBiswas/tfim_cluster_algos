#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#define TAU_MAX 1000
void main(){
  int files=10;
  char fname[250];
  char gname[250];
  char file_path[250];
  int i,j,k;
  double temp=0.1;
  double jp=1.0;
  double H=0.3000;
  int lx=6;
  int ctr;
  FILE *fp;
  double op[100];
  double err[100];
  double opt,ert;
  int tau;
  double op1;
  double sum;
  for(i=0;i<100;i++)
    op[i]=0;
  sprintf(file_path,"./outfiles_plots/");
  for(i=1;i<=files;i++){
    sprintf(fname,"%sclusterstL%dj%.4lft%.4lfh%.4lfs%d",file_path,lx,jp,temp,H,i);
    printf("%s \n",fname);
    double n1,n2,n3,n4;

    fp=fopen(fname,"r");
    sum=0.0;
    for(k=0;k<100;k++){
      fscanf(fp,"%d %lf\n",&tau,&op1);
      op[k]+= op1/(files*1.0);
      sum+=op1;
    }
    printf("file=%d sum=%f\n",i,sum);
    fclose(fp);
  }
   sum=0.0;
  for(k=0;k<100;k++){
    sum+=op[k];

  }
  printf("sum=%f\n",sum);
  sum=0.0;
  for(k=0;k<100;k++){
    op[k]=op[k]/(k*0.01+0.005);
    sum+=op[k];

  }
  for(k=0;k<100;k++){
    op[k]=op[k]/(sum);
  }
  sum=0.0;
  for(k=0;k<100;k++){
    sum+=op[k];

  }
  printf("sum=%f\n",sum);
  sprintf(fname,"./merged/clusterstL%dj%.4lft%.4lfh%.4lf",lx,jp,temp,H,i);
  fp=fopen(fname,"w");
  for(k=0;k<100;k++){
    fprintf(fp,"%d %.16e\n",k,op[k]);

  }
  fclose(fp);


}

