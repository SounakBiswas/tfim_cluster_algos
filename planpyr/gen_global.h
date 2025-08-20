#ifndef GLOBAL_H
#define GLOBAL_H

//////parameters:
#define MAX_MC_STEP 60000000
#define MAX_W_STEP 2000000
#define BINSIZE 100
#define NUMBEROFBINS ((MAX_MC_STEP+MAX_W_STEP)/(2*1*BINSIZE))
#define TOTALMCSTEPS (2*NUMBEROFBINS*BINSIZE)

#define LX #LX#
#define LY LX
#define NSITES (LX*LY)
#define NBONDS (2*NSITES)
#define NDIAGOPS (NBONDS+NSITES+NSITES)
#define TEMP #T#
#define H #H#
#define NUM #NUM#
#define SEED #SEED#
#define JP 1.0000// Ising exchange
#define INITIALSTATE 0 //initial state 2: staggered, initialstate 1: columnar ; initialstate=0: all sigma random;
#define N_CLUST_HIST_BINS 100

#define INIT_OPSTR_L 30

#define TAU_MAX 5000

///////variables:

//constants
double jp;
double av_clus_size;
int *pos_gammalegs;
int ndiagops;
int nsites,nbonds,nbondsandsites,lx,ly,initialstate,ntriangles; 
int sitebond[NSITES][4];
int update[NSITES];
double beta,h,temp;
double root3by2;
double piby2;
double pi;
int max_wolffmove;
//inputoutput
char auto_fname[256],bin_op_local_fname[256],cum_op_local_fname[256],bin_op_fname[256],cum_op_fname[256],save_fname[256],histinit_fname[256],clusterst_fname[256],hist_fname[256],param_fname[256];
//config and geometry
int sigma[NBONDS];
//int nbr[NBONDS][4];
int *divider;
int *minority;
//Monte Carlo

//diagonal update 
//int opstr[opstr_l];
int opstr_l;
int new_opstr_l;
int *opstr;
long long int wolffflag[NSITES];
int wolffdiv[NSITES];
double frac_wolff;
long long int wolffctr;
//no divider array needed

int n_niop; //number of non identity operators in the seq
int n_siteop;
int n_bondop;
int n_flipop;
//clusterupdate
int legs; // nop of legs in the linked list    
int *op_pos;
int *leg_pos;
int *link_list;
int first[NBONDS];
int last[NBONDS];
unsigned long long int *hist_clust_size;
int take_stat_bool;
int num_cluster;

double histinit[4000];

//measurement
unsigned long n_measure,completed_bins;
unsigned long totalmcsteps,binsize;
//*************************************************
unsigned long max_mc_step,max_w_step,numberofbins;
//*************************************************
unsigned long tau_max;
double energy_av;
double energy2_av;
double s00_stat_av;
double spp_stat_av;
double s00lby2_stat_av;
double spplby2_stat_av;
double s00_eq_av;
double spp_eq_av;
double s00lby2_eq_av;
double spplby2_eq_av;
double sx_av;
int update[NSITES];
double hist_phase[189];
double temp_gcount;
int wolfsteps;

#endif //GLOBAL_H
