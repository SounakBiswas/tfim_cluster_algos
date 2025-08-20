#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#define TAU_MAX 1000
void main(){
  int files=10;
  char fname[250];
  char file_path[250];
  int i,j,k;
  double temp=0.04;
  double jp=1.0;
  double H=0.5;
  int lx=16;
  int ctr;
  FILE *fp;
  double op[1000];
  double err[1000];
  double opt,ert;
  double *aop1;
  double *aop2;
  double *aop3;
  double *aop4;
  double *aop5;
  double *aerr1;
  double *aerr2;
  double *aerr3;
  double *aerr4;
  double *aerr5;
  double op1;
  double op2;
  double op3;
  double op4;
  double op5;
  double err1;
  double err2;
  double err3;
  double err4;
  double err5;

  aop1= (double *)calloc(TAU_MAX,sizeof(double));
  aop2= (double *)calloc(TAU_MAX,sizeof(double));
  aop3= (double *)calloc(TAU_MAX,sizeof(double));
  aop4= (double *)calloc(TAU_MAX,sizeof(double));
  aop5= (double *)calloc(TAU_MAX,sizeof(double));
  aerr1= (double *)calloc(TAU_MAX,sizeof(double));
  aerr2= (double *)calloc(TAU_MAX,sizeof(double));
  aerr3= (double *)calloc(TAU_MAX,sizeof(double));
  aerr4= (double *)calloc(TAU_MAX,sizeof(double));
  aerr5= (double *)calloc(TAU_MAX,sizeof(double));

  int tau;
  sprintf(file_path,"./outfiles_plots/");
  for(i=1;i<=files;i++){
  sprintf(fname,"%ss%dautocorrL%dj%.4lft%.4lfh%.4lf",file_path,i,lx,jp,temp,H);
  printf("%s \n",fname);
  
  fp=fopen(fname,"r");
  for(k=0;k<TAU_MAX;k++){
      fscanf(fp,"%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf \n",&tau,&op1,&err1,&op2,&err2,&op3,&err3,&op4,&err4,&op5,&err5);
      aop1[k]+= op1/(files*1.0);
      aop2[k]+= op2/(files*1.0);
      aop3[k]+= op3/(files*1.0);
      aop4[k]+= op4/(files*1.0);
      aop5[k]+= op5/(files*1.0);

      aerr1[k]+= err1*err1/(files*files*1.0);
      aerr2[k]+= err2*err2/(files*files*1.0);
      aerr3[k]+= err3*err3/(files*files*1.0);
      aerr4[k]+= err4*err4/(files*files*1.0);
      aerr5[k]+= err5*err5/(files*files*1.0);


    
  }
  fclose(fp);
  }
  sprintf(fname,"./merged/autocorrL%dj%.4lft%.4lfh%.4lf",lx,jp,temp,H,i);
  fp=fopen(fname,"w");
  for(k=0;k<TAU_MAX;k++){
      fprintf(fp,"%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf \n",k,aop1[k],sqrt(aerr1[k]),aop2[k],sqrt(aerr2[k]),aop3[k],sqrt(aerr3[k]),aop4[k],sqrt(aerr4[k]),aop5[k],sqrt(aerr5[k]));
    
  }
fclose(fp);


}

