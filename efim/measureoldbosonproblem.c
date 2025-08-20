#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include "parameter.h"
#include "global.h"
#include "prototype.h"

void measure()

/* This subroutine finds the superfluild stiffness rho_s 
 * jj[0] store total number of O^+ and O^- in the x direction 
 * jj[1] store total number of O^+ and O^- in the y direction 
 * jj[2] store total number of O^+ and O^- in the y direction 
 *  */  

{
int xy, jj[3],sign,triangle , s1,s2;
int i, j,first_i, last_i, pbond,bond, type,count,q;
double  countq,sum_rhoq,sum2_rhoq,dummyq, energy, rhos;
double nqRe[qmax],nqIm[qmax], KBqRe[3][qmax],KBqIm[3][qmax];
double sum_nqRe[qmax],sum_nqIm[qmax],sum2_nq[qmax], total_sumq[qmax],nqR,nqI;
short int flag;
unsigned int KB[nbonds],DB[nbonds], nbosetotal[nsite];
long p,p_counter;
double correKB[3],sum2nq,sumnqRe2,sumnqIm2;
FILE *dummyf,*dummyf2;
long t0, t1, t2, t3;
double inverse_n2, inverse_n,inv_nsite,inv_nsite2;
double nA[3],kbA[3];
int n_total;
/*
//use this section if you want to find current-current correlation
int *Kin_frw[2],*Kin_bkw[2],count_frw[2],count_bkw[2];
int *count_sign,k,opts_count;
Kin_frw[0]=ivector(0,n_str);
Kin_frw[1]=ivector(0,n_str);
Kin_bkw[0]=ivector(0,n_str);
Kin_bkw[1]=ivector(0,n_str);
count_sign=ivector(0,n_str);
double *hypergeo_RE,*hypergeo_IM;
hypergeo_RE=dvector(0,n_str);
hypergeo_IM=dvector(0,n_str);
double lambdaRe[n_omega];
double Re_F,Im_F,omega;
void Hypergeo_mn(int i, long n, double omega, double *x, double *y);
*/
 time(&t_start);
 inverse_n=1.0/(double)(n_str);
 inverse_n2=inverse_n/(double)(n_str+1);
 inv_nsite=1.0/(double)(nsite);
 inv_nsite2=1.0/(double)(nsite*nsite);
 if (lattice_type==0)
 q_peak=Lx/3+Lx*Ly/3;
 else
 q_peak=Ly;

 p=n_str-1;
 flag=2;
 jj[0]=0;  jj[1]=0; jj[2]=0;
 first_i=0;
 last_i=0;

 n_total=0;
 for(i=0;i < nsite;i++)
   n_total += nbose[i];
 n_total= n_total-nsite/2;

 ave_variance_density= ave_variance_density + (n_total*n_total)/(double)(nsite);

 for(first_i=0;first_i<L_op;first_i++){
   if(opstr[first_i]!=-1) break;
    }

  countq=0;
  for(i=0;i < nsite;i++) {   
    countq =countq +nbose[i]*cosX[xi[i]];
    nbosetotal[i]=nbose[i];
    }
  q=q_peak;   
    nqRe[q]=0.0;
    nqIm[q]=0.0;
    for(i=0;i < nsite;i++) {   
       nqRe[q] =nqRe[q] + cosQ[q][i]*nbose[i];
       nqIm[q] =nqIm[q] + sinQ[q][i]*nbose[i];
       }
    sum_nqRe[q]=0.0;
    sum_nqIm[q]=0.0;
    sum2_nq[q]=0.0;
  

 sum_rhoq=0.0;
 sum2_rhoq=0.0;
 for (i=0;i<nbonds;i++){
      KB[i]=0;
      DB[i]=0;
      }
 p_counter=0;
/*
//use this if you want to find current-current correlation
 opts_count=0;
 count_frw[0]=0;
 count_bkw[0]=0;
 count_frw[1]=0;
 count_bkw[1]=0;
*/
 for(i=first_i;i<L_op;i++) {	
   if (opstr[i] != -1){
      triangle=opstr[i]/4;
      type=opstr[i]%4;
      if (type != 0){

//time(&t0);
	q=q_peak;
        sum_nqRe[q]=sum_nqRe[q]+p_counter*nqRe[q];
        sum_nqIm[q]=sum_nqIm[q]+p_counter*nqIm[q];
        sum2_nq[q]=sum2_nq[q]+p_counter*(nqRe[q]*nqRe[q]+nqIm[q]*nqIm[q]);
      
      for (q=0; q<nsite; q++)
        nbosetotal[q]=nbosetotal[q]+p_counter*nbose[q];

      p_counter=1;
//time(&t1);
//time_loop2=time_loop2+t1-t0;

         if (type ==2){
             if (Type_b[triangle] == 0)
                 bond=3*site2[triangle]+2;
             else 
                 bond=3*site3[triangle];
         }else if (type ==1)
             bond=3*site1[triangle]+Type_b[triangle];
         else 
             bond=3*site1[triangle]+Type_b[triangle]+1;
             
         KB[bond]=KB[bond]+1;
         xy=bond%3;
	 s1=siteB1[bond]; 
	 s2=siteB2[bond]; 
         nbose[s1]=( nbose[s1] +1)%2;
         nbose[s2]=( nbose[s2] +1)%2;
         sign=2*nbose[s1] -1 ;
         jj[xy]=jj[xy]+sign;
/*
//use this section if you want to find current-current correlation
         if (xy==0 || xy==1){
           if (sign == 1){
           Kin_frw[0][count_frw[0]]=opts_count;
           count_frw[0]=count_frw[0]+1;}
           else {
           Kin_bkw[0][count_bkw[0]]=opts_count;
           count_bkw[0]=count_bkw[0]+1;}
         }
         if (xy==2 || xy==1){
           if (sign == 1){
           Kin_frw[1][count_frw[1]]=opts_count;
           count_frw[1]=count_frw[1]+1;}
           else {
           Kin_bkw[1][count_bkw[1]]=opts_count;
           count_bkw[1]=count_bkw[1]+1;}
         }
*/        
         xy=2*nbose[s1]-1;
         countq=countq+xy*(cosX[xi[s1]]-cosX[xi[s2]]); 
//time(&t0);
	 if (xy==1){
	   q=q_peak;
           nqRe[q]=nqRe[q]+cosQ[q][s1]-cosQ[q][s2];
           nqIm[q]=nqIm[q]+sinQ[q][s1]-sinQ[q][s2];
	 
	  }else{
           q=q_peak;
             nqRe[q]=nqRe[q]-cosQ[q][s1]+cosQ[q][s2];
             nqIm[q]=nqIm[q]-sinQ[q][s1]+sinQ[q][s2];
	   
	 }
//time(&t1);
//time_loop1=time_loop1+t1-t0;

//         if (flag == 1){
//            corr_O[pbond][bond]=corr_O[pbond][bond]+p;
//            }//if flag==1
         flag=1;
         pbond=bond;
      }//close if type != 0
      else {
         flag=0;
         pbond=bond;
         p_counter=p_counter+1;
         }// else type==0
      last_i=i;    
      sum_rhoq=sum_rhoq+countq;
      sum2_rhoq=sum2_rhoq+countq*countq;
/*
//use this if you want to find current-current correlation
      count_sign[opts_count]=0;
      opts_count=opts_count+1;
*/

      }// if opstr !=-1
      }// close for 

//time(&t0);
      q=q_peak;
        sum_nqRe[q]=sum_nqRe[q]+p_counter*nqRe[q];
        sum_nqIm[q]=sum_nqIm[q]+p_counter*nqIm[q];
        sum2_nq[q]=sum2_nq[q]+p_counter*(nqRe[q]*nqRe[q]+nqIm[q]*nqIm[q]);
      
      for (q=0; q<nsite; q++)
        nbosetotal[q]=nbosetotal[q]+p_counter*nbose[q];
//time(&t1);
//time_loop2=time_loop2+t1-t0;

    rhoq=sum_rhoq*inverse_n;
    sum_rhoq=(sum_rhoq*sum_rhoq)*inverse_n2;
    sum2_rhoq=sum2_rhoq*inverse_n2;
  
    ave_rhoq=ave_rhoq + rhoq;
    ave_compressq=ave_compressq + sum_rhoq + sum2_rhoq;

    q=q_peak;
      sumnqRe2=(sum_nqRe[q]*sum_nqRe[q])*inverse_n2*inv_nsite2;
      sumnqIm2=(sum_nqIm[q]*sum_nqIm[q])*inverse_n2*inv_nsite2;
      sum2nq=sum2_nq[q]*inverse_n2*inv_nsite2;
      total_sumq[q]=sumnqRe2+sumnqIm2+sum2nq;
      ave_correq[q]=ave_correq[q]+total_sumq[q];

      sum_nqRe[q]=sum_nqRe[q]*inverse_n*inv_nsite;
      sum_nqIm[q]=sum_nqIm[q]*inverse_n*inv_nsite;
      ave_nqRe[q]=ave_nqRe[q] + sum_nqRe[q];
      ave_nqIm[q]=ave_nqIm[q] + sum_nqIm[q];

      sum2_nq[q]=sum2_nq[q]*inverse_n*inv_nsite2;
      ave_nq2Eq[q]=ave_nq2Eq[q]+sum2_nq[q];
    

    if (first_i < last_i ){
       triangle=opstr[first_i]/4;
       type=opstr[first_i]%4;
       if (type != 0 && flag==1){
          if (type ==2){
             if (Type_b[triangle] == 0)
                 bond=3*site2[triangle]+2;
             else
                 bond=3*site3[triangle];
          }else if (type ==1)
              bond=3*site1[triangle]+Type_b[triangle];
          else
              bond=3*site1[triangle]+Type_b[triangle]+1;
//        corr_O[pbond][bond]=corr_O[pbond][bond]+p;
       }
     }
    for (i=0;i < 3;i++)
       kbA[i]= 0.0;
    for (i=0;i<nbonds;i++){
      ave_KB[i]= ave_KB[i]+ KB[i] ;
      type=i%3;
      xy=(xi[siteB1[i]]+yi[siteB1[i]])%3;
      if (type == 1) 
        xy=(xy+2)%3;
      kbA[xy]=kbA[xy]+KB[i];
      }
    for (i=0;i < 3;i++)
       kbA[i]= kbA[i]/(double)(nbonds/3);

    q=q_peak;
    for (type=0; type<3; type++){
       KBqRe[type][q]=0.0;
       KBqIm[type][q]=0.0;
       for (i=0;i<nsite;i++){
          bond=i*3+type;
          KBqRe[type][q]=KBqRe[type][q]+cosQ[q][i]*KB[bond];
          KBqIm[type][q]=KBqIm[type][q]+sinQ[q][i]*KB[bond];
       }}

    for (i=0; i<3; i++){
    for (xy=i; xy<3; xy++){
       type=i*2+xy;
       if (type == 6) type=5;
       q=q_peak;
           static_corr_KB[type][q]=static_corr_KB[type][q]
           +(KBqRe[i][q]*KBqRe[xy][q]
           +KBqIm[i][q]*KBqIm[xy][q])*inv_nsite;
       }}
    for (xy=0; xy<3; xy++)
       ave_KBq0[xy]=ave_KBq0[xy]+ KBqRe[xy][0]*inv_nsite;

    for (xy=0; xy<3; xy++)
       correKB[xy]=(KBqRe[xy][q_peak]*KBqRe[xy][q_peak]+
        KBqIm[xy][q_peak]*KBqIm[xy][q_peak]
         -KBqRe[xy][0])*inv_nsite2/beta;

  rho_s1= pow(jj[0]+jj[1],2)/(double)(beta*nsite);
  rho_s2= pow(jj[2]+jj[1],2)/(double)(beta*nsite);
  rhos=(rho_s1+rho_s2)/2.0;
//use this if you want to find current-current correlation
/*
time(&t0);
  for (xy=0;xy<2;xy++){
  for (i=0;i<count_frw[xy];i++)
    for (j=0;j<i;j++){
       s1=Kin_frw[xy][i]-Kin_frw[xy][j]-1;
       count_sign[s1]=count_sign[s1]+1;
       s1=n_str-s1-2;
       count_sign[s1]=count_sign[s1]+1;
       }

  for (i=0;i<count_frw[xy];i++)
    for (j=0;j<count_bkw[xy];j++){
       s1=abs(Kin_frw[xy][i]-Kin_bkw[xy][j])-1;
       count_sign[s1]=count_sign[s1]-1;
       s1=n_str-s1-2;
       count_sign[s1]=count_sign[s1]-1;
       }

  for (i=0;i<count_bkw[xy];i++)
    for (j=0;j<i;j++){
       s1=Kin_bkw[xy][i]-Kin_bkw[xy][j]-1;
       count_sign[s1]=count_sign[s1]+1;
       s1=n_str-s1-2;
       count_sign[s1]=count_sign[s1]+1;
       }
  }
time(&t1);
time_loop1=time_loop1+t1-t0;
  count=(n_str-2)/2;
  if (n_str%2==1) count=count+1;
  for (j=0;j<n_omega;j++){
    lambdaRe[j]=0.0;
    omega=2*pi*j;
    for (i=0;i<count;i+=4){
    Hypergeo_mn(i+1, n_str,omega,&Re_F,&Im_F);
    hypergeo_RE[i]=Re_F;
    hypergeo_IM[i]=Im_F;
    Hypergeo_mn(i+2, n_str,omega,&Re_F,&Im_F);
    hypergeo_RE[i+1]=Re_F;
    hypergeo_IM[i+1]=Im_F;
    for (k=1;k<3;k++){
      hypergeo_RE[i+k+1]=(n_str/(double)(i+k+1))*(hypergeo_RE[i+k-1]-hypergeo_RE[i+k])
        +2*hypergeo_RE[i+k]-hypergeo_RE[i+k-1]
        -(omega/(double)(i+k+1))*hypergeo_IM[i+k];
      hypergeo_IM[i+k+1]=(n_str/(double)(i+k+1))*(hypergeo_IM[i+k-1]-hypergeo_IM[i+k])
        +2*hypergeo_IM[i+k]-hypergeo_IM[i+k-1]
        +(omega/(double)(i+k+1))*hypergeo_RE[i+k];
      }
    }
    if ( (n_str-2)%4 == 0 ){
    i=(n_str-2)/2;
    Hypergeo_mn(i+1, n_str,omega,&Re_F,&Im_F);
    hypergeo_RE[i]=Re_F;
    hypergeo_IM[i]=Im_F;
    }
    for (i=0;i<count;i++){
    lambdaRe[j]=lambdaRe[j]+hypergeo_RE[i]*(count_sign[i]+count_sign[n_str-2-i]);
    }
    if (n_str%2==0){
      i=(n_str-2)/2;
      lambdaRe[j]=lambdaRe[j]+hypergeo_RE[i]*count_sign[i];
    }

  }//close FOR j<n_omega
  for (j=0;j<n_omega;j++){
     ave_lambdaRe[j]=ave_lambdaRe[j]+lambdaRe[j]/(double)(2*beta*nsite);
     }
time(&t0);
time_loop2=time_loop2+t0-t1;
*/
  dummyq=0.0;
  for(i=0;i < nbonds;i++){
    xy=i%3;
    dummyq=dummyq+(xy%2+1)*KB[i];}
  dummyq=dummyq/(double)(2*beta*nsite);
  ave_k=ave_k+dummyq;

  count=0;
  for(i=0;i < nsite;i++) {   
     count =count +nbose[i];}

  rho=count/(double)(nsite);
  ave_rho=ave_rho+rho;
  ave_rhos1=ave_rhos1+rho_s1;
  ave_rhos2=ave_rhos2+rho_s2;
  ave_compress=ave_compress+rho*rho;
  ave_sum4nq=ave_sum4nq+sum2_nq[q_peak]*sum2_nq[q_peak];
  ave_nq4corr=ave_nq4corr+
           total_sumq[q_peak]*total_sumq[q_peak];
 
 for (i=0;i < 3;i++) 
    nA[i]=0.0;
 for(i=0;i < nsite;i++){    
    ave_nbose[i]=ave_nbose[i] + nbosetotal[i]*inverse_n;
    xy=(xi[i]+yi[i])%3;
    nA[xy]=nA[xy]+nbosetotal[i]*inverse_n;
    }
 for (i=0;i < 3;i++)
     nA[i]= nA[i]/(double)(nsite/3);

time(&t2);
// this part of the code finds and saves the bin averages. 
static int bin_i, count_auto;
static double bin_rhos,bin_twostep,bin_nqcorr, bin_nqRe,bin_nqIm,bin_KBcorr[3];
static double bin_sum2nq,bin_sum4nq, bin_nq4corr;
double dummy,dummy0,dummy1,dummy2; 
static int nbose_old[nsite];
static double corrq_old[max_auto],rhos_old[max_auto],
        corrq_auto[max_auto],correKB_auto[3][max_auto],n_auto[max_auto],
        rhos_auto[max_auto], KB0_old[max_auto], KB1_old[max_auto],
        KB2_old[max_auto];
int site;
static double nqRP[bin],nqIP[bin],KBRP[3][bin],KBIP[3][bin],rhosB[bin],nAve[3][bin];
static double kbAve[3][bin], rhoAve[bin];

 if ( (n_measure%max_auto) == 0){
    for(i=0;i<nsite;i++)
      nbose_old[i]=nbose[i];
 if ( n_measure == 0){
    for(i=0;i<max_auto;i++){
       corrq_auto[i]=0.0;
       rhos_auto[i]=0.0;
       correKB_auto[0][i]=0.0;
       correKB_auto[1][i]=0.0;
       correKB_auto[2][i]=0.0;
       corrq_old[i]=0.0;
       rhos_old[i]=0.0;
       KB0_old[i]=0.0;
       KB1_old[i]=0.0;
       KB2_old[i]=0.0;
       n_auto[i]=0;
       count_auto=0;
   } //close for loop
   } //close if n_measure==0
   } //close if n_measure%max_auto==0

 dummy=0.0;
 for (i=0; i<nsite; i++)
    dummy=dummy+(nbose[i]-.5)*(nbose_old[i]-.5);
 
 xy=n_measure%bin;
 nqRP[xy]=sum_nqRe[q_peak];
 nqIP[xy]=sum_nqIm[q_peak];
 KBRP[0][xy]=KBqRe[0][q_peak]*inv_nsite/beta;
 KBIP[0][xy]=KBqIm[0][q_peak]*inv_nsite/beta;
 KBRP[1][xy]=KBqRe[1][q_peak]*inv_nsite/beta;
 KBIP[1][xy]=KBqIm[1][q_peak]*inv_nsite/beta;
 KBRP[2][xy]=KBqRe[2][q_peak]*inv_nsite/beta;
 KBIP[2][xy]=KBqIm[2][q_peak]*inv_nsite/beta;
 nAve[0][xy]=nA[0];
 nAve[1][xy]=nA[1];
 nAve[2][xy]=nA[2];
 kbAve[0][xy]=kbA[0];
 kbAve[1][xy]=kbA[1];
 kbAve[2][xy]=kbA[2];
 rhoAve[xy]=rho;
 rhosB[xy]=rhos;

 n_measure=n_measure+1;
 xy=(n_measure-1)%max_auto;

 n_auto[xy]=n_auto[xy]+4*dummy*inv_nsite;
 corrq_old[xy]=total_sumq[q_peak];
 rhos_old[xy]=rhos;
 KB0_old[xy]=correKB[0];
 KB1_old[xy]=correKB[1];
 KB2_old[xy]=correKB[2];
 for (i=0; i<max_auto ;i++){
    j=(xy-i+max_auto)%max_auto;
    corrq_auto[i]=corrq_auto[i]+total_sumq[q_peak]*corrq_old[j];
    rhos_auto[i]=rhos_auto[i]+rhos*rhos_old[j];
    correKB_auto[0][i]=correKB_auto[0][i]+correKB[0]*KB0_old[j];
    correKB_auto[1][i]=correKB_auto[1][i]+correKB[1]*KB1_old[j];
    correKB_auto[2][i]=correKB_auto[2][i]+correKB[2]*KB2_old[j];
    }

 if (n_measure%max_auto == max_auto-1 ) {
   count_auto=count_auto+1;
   dummyf2=fopen(fname2,"w");
   for (i=0;i<max_auto;i++){
       if(n_measure-i != 0)
       fprintf(dummyf2,"%i %le %le %le %le %le %le\n",
          i,n_auto[i]/(double)(count_auto),
          beta*beta*corrq_auto[i]/(double)(n_measure-i),
          rhos_auto[i]/(double)(n_measure-i),
          correKB_auto[0][i]/(double)(n_measure-i),
          correKB_auto[1][i]/(double)(n_measure-i),
          correKB_auto[2][i]/(double)(n_measure-i));
         }
   fclose(dummyf2);

   dummyf=fopen(fname1,"w");
   for (j=0;j<Ly;j++)
   for (i=0;i<Lx;i++)
      {
       site=i+Lx*j;
       fprintf(dummyf,"%5i %5i %le %le %le %le\n",
         i,j,ave_nbose[site]/(double)(n_measure),
         ave_KB[3*site]/(double)(beta*n_measure),
         ave_KB[3*site+1]/(double)(beta*n_measure),
         ave_KB[3*site+2]/(double)(beta*n_measure));
      }
   fclose(dummyf);

   dummyf=fopen(fnameb,"w");
   i=q_peak;
       fprintf(dummyf,"%i %le %le %le %le %le %le\n ",
        i,(static_corr_KB[0][i]-ave_KBq0[0])/(beta*nsite*(double)(n_measure))
        ,(static_corr_KB[1][i])/(beta*nsite*(double)(n_measure))
        ,(static_corr_KB[2][i])/(beta*nsite*(double)(n_measure))
        ,(static_corr_KB[3][i]-ave_KBq0[1])/(beta*nsite*(double)(n_measure))
        ,(static_corr_KB[4][i])/(beta*nsite*(double)(n_measure))
        ,(static_corr_KB[5][i]-ave_KBq0[2])/(beta*nsite*(double)(n_measure)));
   
   fclose(dummyf);

   dummyf=fopen(fnamenq,"w");
   q=q_peak;
       nqR=ave_nqRe[q]/(double)(n_measure);
       nqI=ave_nqIm[q]/(double)(n_measure);
       dummy=ave_nq2Eq[q]/(double)(n_measure);
       dummyq=beta*(ave_correq[q]/(double)(n_measure));
      fprintf(dummyf,"%i %le %le %le %le\n",
         q,dummyq,dummy,nqR,nqI);
   
   fclose(dummyf);
 }


if (n_measure == 1){
   dummyf=fopen(binf,"w");
   fprintf(dummyf,
    " "); 
   fclose(dummyf);
   dummyf=fopen(avef,"w");
   fprintf(dummyf,
    "# i ,rhos, nq_corr,|nq_c|^2,|nq|^2 ,|nq|^4,Re_nq,Im_nq,KB_corr 0,1,2\n"); 
   fclose(dummyf);

   bin_twostep=0.0;
   bin_rhos=0.0;
   bin_nqcorr=0.0;
   bin_nqRe=0.0;
   bin_nqIm=0.0;
   bin_sum2nq=0.0;
   bin_sum4nq=0.0;
   bin_nq4corr=0.0;
   bin_i=0;
   for (xy=0;xy<3; xy++)
   bin_KBcorr[xy]=0.0;
 }
bin_twostep += (n_total*n_total)/(double)(nsite);
bin_rhos=bin_rhos+(rho_s1+rho_s2)/2.0;
bin_nqcorr=bin_nqcorr+total_sumq[q_peak];
bin_nqRe=bin_nqRe+sum_nqRe[q_peak];
bin_nqIm=bin_nqIm+sum_nqIm[q_peak];
bin_sum2nq=bin_sum2nq+sum2_nq[q_peak];
bin_sum4nq=bin_sum4nq+sum2_nq[q_peak]*sum2_nq[q_peak];
bin_nq4corr=bin_nq4corr+ total_sumq[q_peak]*total_sumq[q_peak];
for (xy=0;xy<3; xy++)
   bin_KBcorr[xy]=bin_KBcorr[xy]+correKB[xy];

bin_i=bin_i+1;
if (bin_i == bin){
   dummyf=fopen(binf,"a");
      fprintf(dummyf,
  "%ld %le %le %le %le %le %le %le %le %le %le %le\n",
      n_measure/bin,bin_twostep/(double)(bin),bin_rhos/(double)(bin), 
      beta*bin_nqcorr/(double)(bin),
      beta*beta*bin_nq4corr/(double)(bin),
      bin_sum2nq/(double)(bin),
      bin_sum4nq/(double)(bin),
      bin_nqRe/(double)(bin),
      bin_nqIm/(double)(bin),
      bin_KBcorr[0]/(double)(bin),
      bin_KBcorr[1]/(double)(bin),
      bin_KBcorr[2]/(double)(bin));
   fclose(dummyf);
// here we save the total of averages of different quantities   

   dummyf=fopen(avef,"a");
   fprintf(dummyf,
"%ld %le %le %le %le %le %le %le %le %le %le %le %le\n",
       n_measure/bin,ave_variance_density/(double)(n_measure),(ave_rhos1+ave_rhos2)/(double)(2*n_measure), 
       beta*ave_correq[q_peak]/(double)(n_measure),
       beta*beta*ave_nq4corr/(double)(n_measure),
       ave_nq2Eq[q_peak]/(double)(n_measure),
       ave_sum4nq/(double)(n_measure),
       ave_nqRe[q_peak]/(double)(n_measure),
       ave_nqIm[q_peak]/(double)(n_measure),
      (static_corr_KB[0][q_peak]-ave_KBq0[0])/(beta*nsite*(double)(n_measure)),
      (static_corr_KB[3][q_peak]-ave_KBq0[1])/(beta*nsite*(double)(n_measure)),
      (static_corr_KB[5][q_peak]-ave_KBq0[2])/(beta*nsite*(double)(n_measure)),
       ave_k/(double)(n_measure));
   fclose(dummyf);

/*
//use this if you want to find current-current correlation
   dummyf=fopen(avelam,"w");
   for (i=0;i<n_omega; i++)
   fprintf(dummyf,"%i %lf\n"
   ,i,ave_lambdaRe[i]/(double)(n_measure));
   fclose(dummyf);
*/
   j=n_measure-bin;
/*
//this part saves order parameter at each measurement, useful to obtain the phase
//comment this part if you don't need the phase of order parameter
   dummyf=fopen(phasef,"a");
   for (i=0; i<bin; i++){
       fprintf(dummyf,"%i %le %le %le %le %le\n",
j+i,nqRP[i],nqIP[i],KBRP[0][i],KBIP[0][i],rhosB[i]); 
      }
   fclose(dummyf);
   dummyf=fopen(denf,"a");
   for (i=0; i<bin; i++){
       fprintf(dummyf,"%i %le %le %le %le %le %le %le\n",
j+i,nAve[0][i],nAve[1][i],nAve[2][i],kbAve[0][i],kbAve[1][i],kbAve[2][i],rhoAve[i]); 
      }
   fclose(dummyf);
*/
   bin_twostep=0.0;
   bin_rhos=0.0;
   bin_nqcorr=0.0;
   bin_nqRe=0.0;
   bin_nqIm=0.0;
   bin_sum2nq=0.0;
   bin_sum4nq=0.0;
   bin_nq4corr=0.0;
   bin_i=0;
   for (xy=0;xy<3; xy++)
   bin_KBcorr[xy]=0.0;
   } //close if bin=bin_i
  energy=(double)(n_str)/(beta*nsite)-epsilon-3.e0*delta/4.e0;
  ave_energy=ave_energy+energy;
//  ave_specific=ave_specific+ (double)(n_str-1)*energy;

// use this if you want to find current-current correlation
/*
  free_ivector(Kin_frw[0],0,n_str);
  free_ivector(Kin_bkw[0],0,n_str);
  free_ivector(Kin_frw[1],0,n_str);
  free_ivector(Kin_bkw[1],0,n_str);
  free_ivector(count_sign,0,n_str);
  free_dvector(hypergeo_RE,0,n_str);
  free_dvector(hypergeo_IM,0,n_str);
*/
 time(&t_end);
 time_measure=time_measure+t_end-t_start;
 time_measure_write=time_measure_write+t_end-t2;
}
