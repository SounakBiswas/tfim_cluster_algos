#ifndef GLOBAL_H
#define GLOBAL_H

//////parameters:
#define MAX_MC_STEP 20000000
#define MAX_W_STEP 2000000
#define BINSIZE 100
#define NUMBEROFBINS ((MAX_MC_STEP+MAX_W_STEP)/(2*1*BINSIZE))
#define TOTALMCSTEPS (2*NUMBEROFBINS*BINSIZE)

#define LX 4
#define LY 2
#define NSITES (LX*LY)
#define NPLAQS (LX*LY)
#define NPLAQSANDSITES (2*LX*LY)
#define N_CLUST_HIST_BINS 100
#define TEMP 0.6000
#define H 0.6000
#define JISING 1.0000// Ising exchange
#define INITIALSTATE 0 //initial state 2: staggered, initialstate 1: columnar ; initialstate=0: all sigma random;
#define INIT_OPSTR_L 30

#define TAU_MAX 1000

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

double s1100_stat_av;
double s11pp_stat_av;
double s2200_stat_av;
double s22pp_stat_av;

double s110p_stat_av;
double s220p_stat_av;
double s1200_stat_av;
double s120p_stat_av;
double s12pp_stat_av;

double s1100_et_av;
double s11pp_et_av;
double s2200_et_av;
double s22pp_et_av;

double s110p_et_av;
double s220p_et_av;
double s1200_et_av;
double s120p_et_av;
double s12pp_et_av;
double psipsi_et_av;
double psipsi_stat_av;
double struc_et_av;
double struc_stat_av;

double sigmax_av;
double costheta[4],sintheta[4];


double hist_phase[189];



#endif //GLOBAL_H
