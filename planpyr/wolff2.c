#include<stdio.h>
#include<stdlib.h>
#include<assert.h>
#include<math.h>
#include"global.h"
#include"mt19937ar.h"
#define max(a,b) ((a>b)?a:b)

void wolff(){
  int start_leg;
  start_leg=(int)(genrand_real2()*legs);
  int pocket_ctr;
  int cluster_ctr;
  int minbond_pos,paired_bond,bond_pos,y,x;
  int current_leg;
  int next_leg;
  int *pocket;
  int *cluster;
  int *burn_flag;
  int add_leg,pos,op,legno,i;
  int sign,site;
  int temp_var;
  burn_flag=(int*)calloc(legs,sizeof(int));
  int wolffmove;
  int freeze;

  for(wolffmove=0;wolffmove<max_wolffmove;wolffmove++){

    pocket_ctr=cluster_ctr=-1;
    pocket=(int *)malloc(legs*sizeof(int));
    cluster=(int*)malloc(legs*sizeof(int));
    //I want local_wolf_ctr++;
    wolffctr++;
    current_leg=start_leg;
    //BLOCK REPEATED FROM  WHILE LOOP
    pos=op_pos[current_leg];
    op=opstr[pos];
    legno=leg_pos[current_leg]; // From 0-7 or 0-1
    freeze=0;
    if(op>=(2*nsites)){  // Gamma operator
      pocket_ctr++;
      pocket[pocket_ctr]=current_leg;
      cluster_ctr++;
      cluster[cluster_ctr]=current_leg;
      burn_flag[current_leg]=wolffctr;
      if(op>=(2*nsites+nbonds))
	opstr[pos]-=nbonds;
      else
	opstr[pos]+=nbonds;
    }
    else{// Tetra operator
      site=op%nsites;
      if(op<nsites){// 3 in 1 out Plaquette
	if(wolffflag[site]!=wolffctr){
	  wolffdiv[site]=(int)(genrand_real2()*3.0);
	  wolffflag[site]=wolffctr;
	}
	//wolffdiv[site]=update[site];
	//mod math for fixing minority
	if(minority[pos]/2==site)
	  minbond_pos=minority[pos]%2;
	else
	  minbond_pos=2+minority[pos]%2;

	y=minbond_pos/2;
	x=(minbond_pos%2+y)%2;
	if(wolffdiv[site]==0)
	  x=(x+1)%2;
	else if(wolffdiv[site]==1)
	  y=(y+1)%2;
	else{
	  assert(wolffdiv[site]==2);
	  x=(x+1)%2;
	  y=(y+1)%2;
	}
	minbond_pos=(x+y)%2+2*y;
	minority[pos]=sitebond[site][minbond_pos];
      }
      else{  //2 in-2 out plaquette
	if(wolffflag[site]!=wolffctr){
	  temp_var=abs(minority[pos])-2;
	  wolffdiv[site]=(temp_var+(int)(genrand_real2()*2.0+1))%3;
	  wolffflag[site]=wolffctr;
	}
	//wolffdiv[site]=update[site];
	temp_var=abs(minority[pos])-2;
	if(wolffdiv[site]==temp_var)
	  freeze=1;
	else
	  minority[pos]=-(3-(wolffdiv[site]+temp_var))-2;
      }
      legno=leg_pos[current_leg];
      bond_pos=legno%4;
      y=bond_pos/2;
      x=(bond_pos%2+y)%2;
      if(wolffdiv[site]==0)
	x=(x+1)%2;
      else if(wolffdiv[site]==1)
	y=(y+1)%2;
      else{
	//printf("wolffdiv %d %d %d",wolffdiv[site],temp_var,op);
	assert(wolffdiv[site]==2);
	x=(x+1)%2;
	y=(y+1)%2;
      }
      paired_bond=(x+y)%2+2*y;

      sign=1-2*(legno/4);
      add_leg=current_leg+(paired_bond-bond_pos);

      if(freeze==0){

	assert(burn_flag[current_leg]!=wolffctr);
	assert(burn_flag[current_leg+4*sign]!=wolffctr);
	assert(burn_flag[add_leg]!=wolffctr);
	assert(burn_flag[add_leg+4*sign]!=wolffctr);

	pocket_ctr++;
	pocket[pocket_ctr]=current_leg;
	cluster_ctr++;
	cluster[cluster_ctr]=current_leg;
	burn_flag[current_leg]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=current_leg+4*sign;
	cluster_ctr++;
	cluster[cluster_ctr]=current_leg+4*sign;
	burn_flag[current_leg+4*sign]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=add_leg;
	cluster_ctr++;
	cluster[cluster_ctr]=add_leg;
	burn_flag[add_leg]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=add_leg+4*sign;
	cluster_ctr++;
	cluster[cluster_ctr]=add_leg+4*sign;
	burn_flag[add_leg+4*sign]=wolffctr;
      }
      else if(freeze==1){
	temp_var=current_leg-legno;
	pocket_ctr++;
	pocket[pocket_ctr]=temp_var;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var;
	burn_flag[temp_var]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=temp_var+1;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var+1;
	burn_flag[temp_var+1]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=temp_var+2;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var+2;
	burn_flag[temp_var+2]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=temp_var+3;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var+3;
	burn_flag[temp_var+3]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=temp_var+4;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var+4;
	burn_flag[temp_var+4]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=temp_var+5;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var+5;
	burn_flag[temp_var+5]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=temp_var+6;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var+6;
	burn_flag[temp_var+6]=wolffctr;

	pocket_ctr++;
	pocket[pocket_ctr]=temp_var+7;
	cluster_ctr++;
	cluster[cluster_ctr]=temp_var+7;
	burn_flag[temp_var+7]=wolffctr;

      }

    }

    /////////////////////////////////////////////////////////////////////////////
    int old;
    while(pocket_ctr>-1){
      old=pocket[pocket_ctr];
      legno=leg_pos[old];
      pos=op_pos[old];
      op=opstr[pos];
      if(op>=2*nsites){
	sign=1-2*(legno);
	if((sign==1)&&(old<link_list[old])){
	  sigma[(op-2*nsites)%nbonds]*=-1;
	}
      }
      else{
	sign=1-2*(legno/4);
	site=op%nsites;
	if((sign==1)&&(old<link_list[old]))
	  sigma[sitebond[site][legno%4]]*=-1;

      }

      current_leg=link_list[pocket[pocket_ctr]];
      pocket_ctr--;
      if(burn_flag[current_leg]!=wolffctr){  //selected for addition iff not burnt
	pos=op_pos[current_leg];
	op=opstr[pos];
	freeze=0;
	legno=leg_pos[current_leg]; // From 0-7 or 0-1
	// flip sigma array if applicable
	//printf(" hey %d %d %d %d\n",op,current_leg,burn_flag[current_leg],pos);

	if(op>=(2*nsites)){  // Gamma operator
	  pocket_ctr++;
	  pocket[pocket_ctr]=current_leg;
	  cluster_ctr++;
	  cluster[cluster_ctr]=current_leg;
	  burn_flag[current_leg]=wolffctr;
	  if(op>=(2*nsites+nbonds))
	    opstr[pos]-=nbonds;
	  else
	    opstr[pos]+=nbonds;
	}
	else{// Tetra operator
	  site=op%nsites;
	  if(op<nsites){// 3 in 1 out Plaquette
	    if(wolffflag[site]!=wolffctr){
	      wolffdiv[site]=(int)(genrand_real2()*3.0);
	      wolffflag[site]=wolffctr;
	    }
	    //wolffdiv[site]=update[site];
	    //mod math for fixing minority
	    if(minority[pos]/2==site)
	      minbond_pos=minority[pos]%2;
	    else
	      minbond_pos=2+minority[pos]%2;

	    y=minbond_pos/2;
	    x=(minbond_pos%2+y)%2;
	    if(wolffdiv[site]==0)
	      x=(x+1)%2;
	    else if(wolffdiv[site]==1)
	      y=(y+1)%2;
	    else{
	      assert(wolffdiv[site]==2);
	      x=(x+1)%2;
	      y=(y+1)%2;
	    }
	    minbond_pos=(x+y)%2+2*y;
	    minority[pos]=sitebond[site][minbond_pos];
	  }
	  else{  //2 in-2 out plaquette
	    if(wolffflag[site]!=wolffctr){
	      temp_var=abs(minority[pos])-2;
	      wolffdiv[site]=(temp_var+(int)(genrand_real2()*2.0+1))%3;
	      wolffflag[site]=wolffctr;
	    }
	    //wolffdiv[site]=update[site];
	    temp_var=abs(minority[pos])-2;
	    if(wolffdiv[site]==temp_var)
	      freeze=1;
	    else
	      minority[pos]=-(3-(wolffdiv[site]+temp_var))-2;

	  }
	  legno=leg_pos[current_leg];
	  bond_pos=legno%4;
	  y=bond_pos/2;
	  x=(bond_pos%2+y)%2;
	  if(wolffdiv[site]==0)
	    x=(x+1)%2;
	  else if(wolffdiv[site]==1)
	    y=(y+1)%2;
	  else{
	    //printf("wolffdiv %d %d %d",wolffdiv[site],temp_var,op);
	    assert(wolffdiv[site]==2);
	    x=(x+1)%2;
	    y=(y+1)%2;
	  }
	  paired_bond=(x+y)%2+2*y;

	  sign=1-2*(legno/4);
	  add_leg=current_leg+(paired_bond-bond_pos);

	  if(freeze==0){

	    assert(burn_flag[current_leg]!=wolffctr);
	    assert(burn_flag[current_leg+4*sign]!=wolffctr);
	    assert(burn_flag[add_leg]!=wolffctr);
	    assert(burn_flag[add_leg+4*sign]!=wolffctr);

	    pocket_ctr++;
	    pocket[pocket_ctr]=current_leg;
	    cluster_ctr++;
	    cluster[cluster_ctr]=current_leg;
	    burn_flag[current_leg]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=current_leg+4*sign;
	    cluster_ctr++;
	    cluster[cluster_ctr]=current_leg+4*sign;
	    burn_flag[current_leg+4*sign]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=add_leg;
	    cluster_ctr++;
	    cluster[cluster_ctr]=add_leg;
	    burn_flag[add_leg]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=add_leg+4*sign;
	    cluster_ctr++;
	    cluster[cluster_ctr]=add_leg+4*sign;
	    burn_flag[add_leg+4*sign]=wolffctr;
	  }
	  else if(freeze==1){
	    temp_var=current_leg-legno;
	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var;
	    burn_flag[temp_var]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var+1;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var+1;
	    burn_flag[temp_var+1]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var+2;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var+2;
	    burn_flag[temp_var+2]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var+3;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var+3;
	    burn_flag[temp_var+3]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var+4;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var+4;
	    burn_flag[temp_var+4]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var+5;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var+5;
	    burn_flag[temp_var+5]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var+6;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var+6;
	    burn_flag[temp_var+6]=wolffctr;

	    pocket_ctr++;
	    pocket[pocket_ctr]=temp_var+7;
	    cluster_ctr++;
	    cluster[cluster_ctr]=temp_var+7;
	    burn_flag[temp_var+7]=wolffctr;

	  }

	}
      }
    }


    frac_wolff+=((double)(cluster_ctr+1.0)/legs);
    free(pocket);
    free(cluster);
    if (take_stat_bool==1){
      int m;
      num_cluster++;
	m=(int)(N_CLUST_HIST_BINS*(((double)cluster_ctr+1.0)/((double)legs)));
	hist_clust_size[m]++;
	if(cluster_ctr<4000)
	  histinit[cluster_ctr]++;
    }

  }

  free(burn_flag);
  free(pos_gammalegs);
  free(op_pos);
  free(link_list);
  free(leg_pos);


}
