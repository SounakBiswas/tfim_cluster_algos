#include<stdio.h>
#include"global.h"
#define  next_nbr(ii,jj,kk,xx,yy,zz)  ((xx+ii+lx)%lx + ((yy+jj+ly)%ly)*lx+((zz+kk+lz)%lz)*lx*ly)

void make_lattice(void)
{
  int i,j,k,l,site,site1,site2,sx,y;
  int dsiteA,dsiteB;
  int cell1,cell2,cell3,cell4,cell5,cell6;
  int cell;
  for(k=0;k<lz;k++)
  {
    for(j=0;j<ly;j++)
    {
      for(i=0;i<lx;i++)
      {
        cell=i+lx*j+k*lx*ly;
        dsiteA=2*cell;
        dsiteB=2*cell+1;
        cell1=next_nbr(i,j,k,-1,0,0);
        cell2=next_nbr(i,j,k,0,-1,0);
        cell3=next_nbr(i,j,k,0,0,-1);


        //Associate links to plaquettes.

        sitebond[dsiteA][0]=4*cell;
        sitebond[dsiteA][1]=4*cell+1;
        sitebond[dsiteA][2]=4*cell+2;
        sitebond[dsiteA][3]=4*cell+3;

        sitebond[dsiteB][0]=4*cell    ;
        sitebond[dsiteB][1]=4*(cell1)+1;
        sitebond[dsiteB][2]=4*(cell2)+2;
        sitebond[dsiteB][3]=4*(cell3)+3;


        //nbr table for 4*dsiteA

        pbondpsite[12*cell+ 0][0]=4*cell;         pbondpsite[12*cell][1]=4*cell+1;
        pbondpsite[12*cell+ 1][0]=4*cell;      pbondpsite[12*cell+ 1][1]=4*cell+2;
        pbondpsite[12*cell+ 2][0]=4*cell;      pbondpsite[12*cell+ 2][1]=4*cell+3;
        pbondpsite[12*cell+ 3][0]=4*cell;      pbondpsite[12*cell+ 3][1]=4*(cell1)+1;
        pbondpsite[12*cell+ 4][0]=4*cell;      pbondpsite[12*cell+ 4][1]=4*(cell2)+2;
        pbondpsite[12*cell+ 5][0]=4*cell;      pbondpsite[12*cell+ 5][1]=4*(cell3)+3;
        pbondpsite[12*cell+ 6][0]=4*cell+1;    pbondpsite[12*cell+ 6][1]=4*cell+2;
        pbondpsite[12*cell+ 7][0]=4*cell+2;    pbondpsite[12*cell+ 7][1]=4*cell+3;
        pbondpsite[12*cell+ 8][0]=4*cell+3;    pbondpsite[12*cell+ 8][1]=4*cell+1;
        pbondpsite[12*cell+ 9][0]=4*(cell1)+1; pbondpsite[12*cell+ 9][1]=4*(cell2)+2;
        pbondpsite[12*cell+10][0]=4*(cell2)+2; pbondpsite[12*cell+10][1]=4*(cell3)+3;
        pbondpsite[12*cell+11][0]=4*(cell3)+3; pbondpsite[12*cell+11][1]=4*(cell1)+1;
        



      }

    }
  }

  for(i=0;i<nbonds;i++);


}




