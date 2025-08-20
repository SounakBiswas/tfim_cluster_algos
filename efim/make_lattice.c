#include<stdio.h>
#include"global.h"
#define  next_nbr(ii,jj,xx,yy)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx)

void make_lattice(void)
{
  int i,j,k,l,site0,site1,site2,site3,sx,y;
 int site;
  int orientation;
  for(i=0;i<lx;i++)
  {
    for(j=0;j<ly;j++)
    {
      site=i+lx*j;
      //nbr[site][0] = next_nbr(i,j,1,0);
      //nbr[site][1] = next_nbr(i,j,0,1);
      //nbr[site][5] = next_nbr(i,j,0,-1);
      //nbr[site][3] = next_nbr(i,j,-1,0);

      sublat[site]=(i%2)+(j%2)*2;


    }
  }
  for(i=0;i<lx;i++)
  {
    for(j=0;j<ly;j++){
      site0=i+j*lx;
      site1=next_nbr(i,j,1,0);
      site2=next_nbr(i,j,0,1);
      site3=next_nbr(i,j,1,1);
      plaq[site0][sublat[site0]]=site0;
      plaq[site0][sublat[site1]]=site1;
      plaq[site0][sublat[site2]]=site2;
      plaq[site0][sublat[site3]]=site3;


    }
  }

}
