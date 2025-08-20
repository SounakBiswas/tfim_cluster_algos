#ifndef GLOBAL_H
#define GLOBAL_H

//////parameters:
#define MAX_MC_STEP 20000000
#define MAX_W_STEP 2000000
#define BINSIZE 100
#define NUMBEROFBINS ((MAX_MC_STEP+MAX_W_STEP)/(2*1*BINSIZE))
#define TOTALMCSTEPS (2*NUMBEROFBINS*BINSIZE)

#define LX #LX#
#define LY 2
#define NSITES (LX*LY)
#define NPLAQS (LX*LY)
#define NPLAQSANDSITES (2*LX*LY)
#define N_CLUST_HIST_BINS 100
#define TEMP #T#
#define H #H#
#define SEED #SEED#
#define FNUM #NUM#
#define JISING #J#// Ising exchange
#define INITIALSTATE 0 //initial state 2: staggered, initialstate 1: columnar ; initialstate=0: all sigma random;
#define INIT_OPSTR_L 30

#define TAU_MAX 5000

///////variables:

//constants
double jising;
int nsites,nbonds,nplaqsandsites,lx,ly,initialstate,nplaqs; 
double beta,h,temp;
double root3by2;
double piby2;
double pi;
int sublat[NSITES];
int plaq[NSITES][4]; //gives a,b,c,d site numbers of given triangle
//inputoutput
char auto_fname[256],bin_op_local_fname[256],cum_op_local_fname[256],bin_op_fname[256],cum_op_fname[256],save_fname[256],clusterst_fname[256],histinit_fname[256],hist_fname[256];
//config and geometry
int sigma[NSITES];
int nbr[NSITES][4];

double a,b;
//Monte Carlo

//diagonal update 
//int opstr[opstr_l];
int opstr_l;
int new_opstr_l;
int *opstr;
int *divider;

int n_niop; //number of non identity operators in the seq
int n_plaqop;
int n_flipop;
//clusterupdate
int legs; // nop of legs in the linked list    
int *op_pos;
int *leg_pos;
int *link_list;
int first[NSITES];
int last[NSITES];
int take_stat_bool;
unsigned long long int num_cluster;
double histinit[4000];
unsigned long long int *hist_clust_size;



//measurement
unsigned long n_measure,completed_bins;
unsigned long totalmcsteps,binsize;
//*************************************************
unsigned long max_mc_step,max_w_step,numberofbins;
//*************************************************
unsigned long tau_max;
double energy_av;
double energy2_av;
double sigmax_av;
double psipsi_stat_av;
double psipsi_lby2_stat_av;
double psipsi_eq_av;
double psipsi_lby2_eq_av;

double repsipsi_stat_av;
double repsipsi_lby2_stat_av;
double repsipsi_eq_av;
double repsipsi_lby2_eq_av;

double impsipsi_stat_av;
double impsipsi_lby2_stat_av;
double impsipsi_eq_av;
double impsipsi_lby2_eq_av;


double s00_stat_av;
double spp_stat_av;
double s00lby2_stat_av;
double spplby2_stat_av;
double s00_eq_av;
double spp_eq_av;
double s00lby2_eq_av;
double spplby2_eq_av;
double sxxlby2_stat_av;
double sxx_stat_av;
double cos4phi_av;


double hist_phase[189];



#endif //GLOBAL_H
