#include<stdio.h>
#include"global.h"
#define  next_nbr(ii,jj,xx,yy)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx)

void make_lattice(void)
{
  int i,j,k,l,site,site1,site2,sx,y;
  int sublat;
  for(j=0;j<ly;j++)
  {
    for(i=0;i<lx;i++)
    {
      site=i+lx*j;
      sublat=(i+j)%2;
      site1=next_nbr(i,j,-1,0);
      site2=next_nbr(i,j,0,-1);
      sitebond[site][0]=2*site;
      sitebond[site][1]=2*site+1;
      sitebond[site][2]=2*site1;
      sitebond[site][3]=2*site2+1;
      

      //if(i%2==0){
      //  sitebond[site][0]=2*site;
      //  sitebond[site][2]=2*site1;
      //}
      //else{
      //  sitebond[site][2]=2*site ;
      //  sitebond[site][0]=2*site1;
      //}
      //if(j%2==0){
      //  sitebond[site][1]=2*site+1;
      //  sitebond[site][3]=2*site2+1;
      //}
      //else{
      //  sitebond[site][3]=2*site+1;
      //  sitebond[site][1]=2*site2+1;
      //}

    }
  }
  for(i=0;i<nsites;i++)
    printf("%d %d %d %d %d\n",i,sitebond[i][0],sitebond[i][1],sitebond[i][2],sitebond[i][3]);
  getchar();
}




