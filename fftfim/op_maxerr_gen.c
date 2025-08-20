#include "stdio.h"
#include "math.h"

#define NBINS #NBINS#



int main() {

	FILE *inf;
	FILE *outf;

	int i,j,nbins;
	long double op[NBINS];
	nbins =125*(NBINS/125);


//////////////////////////////////////////////////////
	inf=fopen("op_in.dat","r");
	for (i=0;i<nbins;i++) {
		fscanf(inf,"%Lf\n",&op[i]);
		}
	fclose(inf);
///////////////////////////////////////////////////////

	long double op_av,op_buff[NBINS],op_err5,op_err25,op_err125,op_errmax;

	op_av=0.0;

	for (i=0; i<nbins; i++) {
		op_av += op[i];
		}

	op_av = op_av/(long double)nbins;



	//groups of 5
	op_err5=0.0;
	for (i=0; i<nbins; i++) {
		op_buff[i]=0.0;
		}
	
	for (i=0; i<nbins; i++) {
		op_buff[i/5] += op[i];
		}
	
	for (i=0; i<nbins/5; i++) {
		op_buff[i] = op_buff[i]/5.0;
		op_err5 += op_buff[i]*op_buff[i];
		}
	
	op_err5 = op_err5 /((long double)(nbins/5));
	op_err5 -= op_av*op_av;
	op_err5 = sqrt(op_err5)/sqrt((long double)(nbins/5 - 1));


	//groups of 25
	op_err25=0.0;
	for (i=0; i<nbins; i++) {
		op_buff[i]=0.0;
		}
	
	for (i=0; i<nbins; i++) {
		op_buff[i/25] += op[i];
		}
	
	for (i=0; i<nbins/25; i++) {
		op_buff[i] = op_buff[i]/25.0;
		op_err25 += op_buff[i]*op_buff[i];
		}
	
	op_err25 = op_err25 /((long double)(nbins/25));
	op_err25 -= op_av*op_av;
	op_err25 = sqrt(op_err25)/sqrt((long double)(nbins/25 - 1));


	//groups of 125
	op_err125=0.0;
	for (i=0; i<nbins; i++) {
		op_buff[i]=0.0;
		}
	
	for (i=0; i<nbins; i++) {
		op_buff[i/125] += op[i];
		}
	
	for (i=0; i<nbins/125; i++) {
		op_buff[i] = op_buff[i]/125.0;
		op_err125 += op_buff[i]*op_buff[i];
		}
	
	op_err125 = op_err125 /((long double)(nbins/125));
	op_err125 -= op_av*op_av;
	op_err125 = sqrt(op_err125)/sqrt((long double)(nbins/125 - 1));


	//finding max

	op_errmax = op_err5;
	if (op_err25 > op_errmax) op_errmax = op_err25;
	if (op_err125 > op_errmax) op_errmax = op_err125;

///////////////////////////////////////////////////////////////////

	outf=fopen("op_out.dat","a");
	fprintf(outf,"%0.16Le %0.16Le\n",op_av,op_errmax);
	//fprintf(outf,"%Lf %Lf\n",op_av,op_errmax);
	fclose(outf);

	return;

}


