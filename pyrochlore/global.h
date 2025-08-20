#ifndef GLOBAL_H
#define GLOBAL_H

//////parameters:
#define MAX_MC_STEP 20000000
#define MAX_W_STEP 2000000
#define BINSIZE 100
#define NUMBEROFBINS ((MAX_MC_STEP+MAX_W_STEP)/(2*1*BINSIZE))
#define TOTALMCSTEPS (2*NUMBEROFBINS*BINSIZE)

#define LX 2
#define LY 1
#define LZ 1
#define NSITES (2*LX*LY*LZ)
#define NCELLS (LX*LY*LZ)
#define NBONDS (2*NSITES)
#define NDIAGOPS (NBONDS+NSITES+NSITES)
#define NPYROSITES NBONDS
#define NPYROBONDS (12*NCELLS)
#define TEMP 0.6000
#define SEED 31041
#define NUM 1
#define H  0.8000
#define JP 1.0000// Ising exchange
#define INITIALSTATE 0 //initial state 2: staggered, initialstate 1: columnar ; initialstate=0: all sigma random;
#define N_CLUST_HIST_BINS 100

#define INIT_OPSTR_L 30

#define TAU_MAX 1000

///////variables:

//constants
double jp;
int ndiagops;
int nsites,nbonds,nbondsandsites,lx,ly,lz,initialstate,ntriangles,ncells; 
int sitebond[NSITES][4];
int npyrobonds,npyrosites;
int update[NSITES];
double beta,h,temp;
double root3by2;
double piby2;
double pi;
int ncells;
int *pos_gammalegs;
double frac_wolff;
int max_wolffmove;
//inputoutput
char auto_fname[256],bin_op_local_fname[256],cum_op_local_fname[256],bina_op_fname[256],cuma_op_fname[256],bin_op_fname[256],cum_op_fname[256],save_fname[256],histinit_fname[256],clusterst_fname[256],hist_fname[256],param_fname[256];
//config and geometry
int sigma[NBONDS];
//int nbr[NBONDS][4];
int *divider;
int * minority;
int pbondpsite[12*NCELLS][2];
int bondsite[NBONDS][2];
//Monte Carlo

//diagonal update 
//int opstr[opstr_l];
int opstr_l;
int new_opstr_l;
int *opstr;
long long int wolffflag[NSITES];
int wolffdiv[NSITES];
long long int wolffctr;
//no divider array needed

int n_niop; //number of non identity operators in the seq
int n_siteop;
int n_bondop;
int n_flipop;
int n_tet1;
int n_tet2;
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
double sz_stat_av,sz_et_av;
double szl_stat_av[4],szl_et_av[4];
double sx_av;
double tet1_av,tet2_av;
int update[NSITES];

double psi_eq_av;
double psi_stat_av;

double hist_phase[189];
int dtet1; int dtet2; int dgamma; int dmtet1; int dmtet2; int dmgamma; int flips; int mflips;
double dtet1_av; double dtet2_av; double dgamma_av; double dmtet1_av; double dmtet2_av; double dmgamma_av; double flips_av; double mflips_av;
double temp_gcount;
int wolfsteps;
double t1,t2,t3;
double ti,tf;

#endif //GLOBAL_H
