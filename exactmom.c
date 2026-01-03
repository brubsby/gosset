/* program to overwrite the moments.h moments matrix
   by a matrix suitable for a full quadratic over the continuous cube
   or by an identity matrix
   or by a matrix suitable for a full quadratic over the sphere
   cc exactmom.c -o exactmom
   exactmom
   overwrites moments.h in the current directory

   use in gosset:

	compile
	moments n=0
	!../exactmom cube
	design n=20  etc
*/
#include <stdio.h>
int momtype;
main(ac,av)
char *av[];
{
	char *matrix();
	char in[16384];
	FILE *mom,*new;
	int i,j,k;
	if(ac<2) {
err:
		fprintf(stderr,"%s cube or sphere or ident\n",av[0]);
		exit(1);
	}
	if(strcmp(av[1],"cube")==0)momtype=1;
	else if(strcmp(av[1],"sphere")==0)momtype=2;
	else if(strcmp(av[1],"ident")==0)momtype=3;
	else goto err;
	mom=fopen("moments.h","r");
	if(mom==0) {
		fprintf(stderr,"can't read moments.h\n");
		exit(1);
	}
	new=fopen("new.h","w");
	if(new==0) {
		fprintf(stderr,"can't write new moments.h\n");
		exit(1);
	}
	i=k=0;
	while(fgets(in,sizeof in,mom)) {
		if(strncmp(in,"#define MOM ",12)==0)k=atoi(in+12);
		if(*in=='{') {
			if(i==0)for(i=0; i<k; i++) {
				fprintf(new,"{");
				for(j=0; j<k; j++) {
					fprintf(new,"%s",matrix(i,j,k));
					if(j<k-1)fprintf(new,",");
				}
				fprintf(new,"}");
				if(i<k-1)fprintf(new,",");
				fprintf(new,"\n");
			}
		}
		else fprintf(new,"%s",in);
	}
	fclose(mom);
	fclose(new);
	unlink("moments.h");
	link("new.h","moments.h");
	unlink("new.h");
	exit(0);
}

char *matrix(i,j,n)
{
	static char in[32];
	int k,a,b,c;
	int maxp,nsq;
	double alpha,beta,beta3;
	static char *p;
	if(momtype==3)return i==j?"1":"0"; /* identity matrix */
	for(k=0;;k++)if((a=1+k+k+((k-1)*(k))/2)>=n)break;
	if(a!=n) {
		fprintf(stderr,"not quadratic!\n");
		exit(1);
	}
	if(momtype==2) {
		alpha=1/(k+2.);
		beta=1/((k+2.)*(k+4.));
		beta3=3*beta;
	}
	else if(momtype==1) {
		alpha=1/3.;
		beta=1/9.;
		beta3=1/5.;
	}
	else {
		fprintf(stderr,"bad momtype\n");
		exit(1);
	}
	if(p==0)p=(char*)malloc(k*n*sizeof*p);
	for(a=0; a<n; a++)for(b=0; b<k; b++)p[a*k+b]=0;
	for(b=0; b<k; b++)p[(b+1)*k+b]=1;
	c=1+k;
	for(a=0; a<k; a++)for(b=a; b<k; b++) {
		p[c*k+a]++; p[c*k+b]++;
		c++;
	}
	maxp=0; nsq=0;
	for(a=0; a<k; a++) {
		b=p[i*k+a]+p[j*k+a];
		if(b>maxp)maxp=b;
		if(b==2)nsq++;
		if(b&1)return "0";
	}
	if(maxp==0)return "1";
	if(maxp==4)sprintf(in,"%.20f",beta3);
	else if(maxp==2&&nsq==1)sprintf(in,"%.20f",alpha);
	else if(maxp==2&&nsq==2)sprintf(in,"%.20f",beta);
	else fprintf(stderr,"botch\n"),exit(1);
	for(a=0; in[a]; a++);
	while(a>0&&in[--a]=='0')in[a]=0;
	if(in[a]=='.')in[a]=0;
	return in;
}
