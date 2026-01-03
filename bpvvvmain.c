#define SINGULAR (-1e35)
#include <stdio.h>
#include "./math.h"
double trace(),dtrace(),atrace(),packdist(),btrace(),ctrace(),jtrace();
double etrace(),ftrace();
double atof();
extern double smalleval;
main(ac,av)
char *av[];
{
	int i,j,k;
	double vvv;
	char in[1024];
	double *a;
	FILE *f;
	double (*funct)()=trace;
	for(k=1; k<ac; k++) {
		if(strcmp(av[k],"-d")==0) {
			funct=dtrace;
			continue;
		}
		if(strcmp(av[k],"-a")==0) {
			funct=atrace;
			continue;
		}
		if(strcmp(av[k],"-p")==0) {
			funct=packdist;
			continue;
		}
		if(strcmp(av[k],"-b")==0) {
			funct=btrace;
			continue;
		}
		if(strcmp(av[k],"-c")==0) {
			funct=ctrace;
			continue;
		}
		if(strcmp(av[k],"-e")==0) {
			funct=etrace;
			continue;
		}
		if(strcmp(av[k],"-f")==0) {
			funct=ftrace;
			continue;
		}
		if(strcmp(av[k],"-j")==0) {
			funct=jtrace;
			continue;
		}
		if(strcmp(av[k],"-v")==0||strcmp(av[k],"-i")==0) {
			funct=trace;
			continue;
		}
		if(strcmp(av[k],"-eigen")==0) {
			writeigen();
			continue;
		}
		f=fopen(av[k],"r");
		if(f==0)continue;
		for(j=0; fgets(in,sizeof in,f); j++);
		fclose(f);
		if(j==0)continue;
		a=(double*)malloc(j*sizeof*a);
		if(a==0)continue;
		f=fopen(av[k],"r");
		if(f==0) {
			free(a);
			continue;
		}
		for(i=0; i<j&&fgets(in,sizeof in,f); i++)a[i]=atof(in);
		if(i!=j||fgets(in,sizeof in,f)) {
			free(a);
			fclose(f);
			continue;
		}
		vvv=(*funct)(a,0,j,0);
		if(vvv<=SINGULAR)vvv= -1;
		if(smalleval<=0&&(funct==trace||funct==jtrace))
			printf("%20s %20.12f negative eigenvalue warning\n",av[k],vvv);
		else
			printf("%20s %20.12f\n",av[k],vvv);
		fclose(f);
		free(a);
	}
}
