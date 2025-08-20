#include<stdio.h>
#include<stdlib.h>
#include<assert.h>
#include<math.h>
#include"global.h"
#include"mt19937ar.h"

void make_splits(){ // type of updat : A,B or C coded as 0 1 or 2
  int i;  
  int bond0,bond1,bond2,bond3; // variables denoting bonds for plaq operators
  for(i=0;i<opstr_l;i++)
    divider[i]=-1;
  for(i=0;i<opstr_l;i++){
    if(opstr[i]>=0){
        //case0: horiz bonds
        //case1: vert bonds
        //case2:diag bonds
        if(opstr[i]<nsites){
          switch(update[opstr[i]%nsites]){
            case 0 :
                divider[i]=0;
                break;
            case 1 :
                divider[i]=1;
                break;
            case 2 :
                divider[i]=2;

          }
        }
        else if((opstr[i]<2*nsites)&&(opstr[i]>=nsites)){
            bond0=sitebond[opstr[i]%nsites][0];
            bond1=sitebond[opstr[i]%nsites][1];
            bond2=sitebond[opstr[i]%nsites][2];
            bond3=sitebond[opstr[i]%nsites][3];


          switch(update[opstr[i]%nsites]){
            case 0 :
              if((sigma[bond0]*sigma[bond1]==-1)&&(sigma[bond2]*sigma[bond3]==-1))
                divider[i]=0;
              else
                divider[i]=3;
              break;
            case 1 :
              if((sigma[bond0]*sigma[bond3]==-1)&&(sigma[bond2]*sigma[bond1]==-1))
                divider[i]=1;
              else divider[i]=3;
              break;
            case 2 :
              if((sigma[bond0]*sigma[bond2]==-1)&&(sigma[bond1]*sigma[bond3]==-1))
                divider[i]=2;
              else 
                divider[i]=3;


          }
        }
	if(opstr[i]>=ndiagops)
	 sigma[opstr[i]-ndiagops]*=-1;
      }
    
 

    }

   
}
