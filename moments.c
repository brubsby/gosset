#define Void 0
#define PROGRESS 5
#define MOMENTS 1
char *quit();
#ifdef AVERAGE
#include "./oldmoments.h"
#endif
#define INTEGRATE 1
#ifndef RANDOMD
#define RANDOMD 1
#endif
#define A(i) y[i]
#define F0(v,i)  do { \
	sprintf(in,"F0(v,i)"); st[z]=STRDUP(in); \
	if(i>imax)imax=i; \
	x[z++]=v; } while(0)
#define F1(v,i)  do { \
	sprintf(in,"F1(v,%d)",i); st[z]=STRDUP(in); \
	if(i>imax)imax=i; \
	x[z++]=v; } while(0)
#define D(v,i)  do { \
	if(i>imax)imax=i; } while(0)
#define F2(v,i1,i2)  do { \
	sprintf(in,"F2(v,%d,%d)",i1,i2); st[z]=STRDUP(in); \
	if(i1>imax)imax=i1; if(i2>imax)imax=i2; \
	x[z++]=v; } while(0)
#define L1V2(v1,v2,i)  do { \
	sprintf(in,"L1V2(v1,v2,%d)",i); st[z]=STRDUP(in); \
	if(i>imax)imax=i; \
	jmax++; \
	x[z++]=v1; } while(0)
#define L1V3(v1,v2,v3,i) do { \
	sprintf(in,"L1V3(v1,v2,v3,%d)",i); st[z]=STRDUP(in); \
	if(i>imax)imax=i; \
	jmax++; \
	x[z++]=v1; } while(0)
#define F3(v,i1,i2,i3) do { \
	sprintf(in,"F3(v,%d,%d,%d)",i1,i2,i3); st[z]=STRDUP(in); \
	if(i1>imax)imax=i1; if(i2>imax)imax=i2; if(i3>imax)imax=i3; \
	x[z++]=v; } while(0)
#include <stdio.h>
#include "./math.h"
#define MAX 1000
#define CODE 1
#include "./samplecv.h"
double unif()
{
	static int i,j;
	j+=rand();
	i^=rand()*105; j=(j*99991+93)&32767; return ((((i>>15)^j)&32767)+1)/32769.0;
}
int iterate;
int sym;
char *progfile;
int stoptime,starttime;
char *writefile;
main(ac,av)
char *av[];
{
	char in[100];
	char *STRDUP();
	int i,j,k,l,m,n;
	int otime;
	double *mom;
	double x[MAX],y[MAX];
	char *st[MAX];
	int z,imax,jmax;
	double vv;
	iterate=1000;
	while(ac>2&&*av[1]=='-') {
		if(strcmp(av[1],"-iterate")==0) {
			iterate=atoi(av[2]);
		}
		else if(strcmp(av[1],"-sym")==0) {
			sym=atoi(av[2]);
		}
		else if(strcmp(av[1],"-writefile")==0) {
			writefile=av[2];
		}
		else if(strcmp(av[1],"-time")==0) {
			starttime=time(0);
			stoptime=starttime+atoi(av[2]);
		}
		else if(strcmp(av[1],"-progfile")==0) {
			progfile=av[2];
		}
		else {
			fprintf(stderr,"illegal option %s\n",av[1]);
			exit(1);
		}
		ac-=2; av+=2;
	}
	if(exactmom()==0)iterate=0;
	for(i=0; i<MAX; i++)y[i]=0;
	z=0;
	imax= -1;
	jmax=0;
#include "./define.h"
	m=z;
	imax++;
/*
	fprintf(stderr,"%d coords %d continuous %d logical %d functions\n",
		imax,imax-jmax,jmax,m);
*/
	fprintf(stderr,"%d coords, %d functions\n",imax,m);
	for(i=0; i<m; i++)fprintf(stderr,"%2d %s\n",i,st[i]);
	mom=(double*)malloc(m*m*sizeof*mom);
	if(mom==0) {
		fprintf(stderr,"can't malloc mom matrix  %d by %d\n",m,m);
		exit(1);
	}
	for(i=0; i<m; i++)for(j=0; j<m; j++)mom[i*m+j]=0;
	n=iterate;
	srand(time(0)+99991*getpid());
	otime=time(0);
	for(k=0; k<n; k++) {
		l=0;
randomloop:
		if((l+k)%2000==0) {
			if(time(0)>stoptime)break;
			if(time(0)>otime+PROGRESS) {
				otime=time(0);
				if(quit())break;
				if(progfile) {
					FILE *f;
					if(f=fopen(progfile,"w")) {
						fprintf(f,"%d\n",k);
						fclose(f);
					}
				}
			}
		}
		if(l++>=100000) {
			fprintf(stderr,"moments: can't find point satisfying constraints after 100000 iterations.\n");
			exit(1);
		}
		z=0;
#define m imax
#include "./random.h"
#undef m
#define CONSTRAINT(v) if(v<0)goto randomloop
#define GRADIENT(v,i)
#include "./constraint.h"
#include "./undef.h"
#define A(i) y[i]
#define F0(v,i) x[z++]=v
#define F1(v,i) x[z++]=v
#define F2(v,i1,i2) x[z++]=v
#define D(v,i)
#define L1V2(v1,v2,i) x[z++]=A(i)
#define L1V3(v1,v2,v3,i) x[z++]=A(i)
#define F3(v,i1,i2,i3) x[z++]=v
#include "./define.h"
		for(i=0; i<m; i++)for(j=i; j<m; j++) {
			vv=x[i]*x[j];
			mom[i*m+j]+=vv;
		}
	}
	if(progfile) {
		FILE *f;
		if(f=fopen(progfile,"w")) {
			fprintf(f,"%d\n",k);
			fclose(f);
		}
	}
	iterate=n=k;
	for(i=0; i<m; i++)for(j=0; j<i; j++) {
		mom[i*m+j]=mom[j*m+i];
	}
	if(iterate)for(i=0; i<m; i++)for(j=0; j<m; j++) {
		mom[i*m+j]/=n;
	}
	else {
		for(i=0; i<m; i++)mom[i*m+i]=1;
	}
#ifdef AVERAGE
	if(exactmom()==0)goto noaverage;
	k=SAMPLES+n;
	if(k==0)k=1;
	l=n; if(SAMPLES+n==0)l=1;
	if(m==MOM&&K==imax&&M==imax-jmax) {
		for(i=0; i<m; i++)for(j=0; j<m; j++) {
			mom[i*m+j]=(mom[i*m+j]*l+mcmom[i][j]*SAMPLES)
				/k;
		}
		n+=SAMPLES;
	}
noaverage:;
#endif
	if(!exact(mom,m))if(iterate)if(sym)symmetry(mom,m);
	if(writefile) {
		FILE *f;
		f=fopen(writefile,"w");
		if(f==0) {
			fprintf(stderr,"can't write %s\n",writefile);
			exit(1);
		}
		fprintf(f,"#define SAMPLES %d\n",n);
		fprintf(f,"#define MOM %d\n",m);
		fprintf(f,"#define K %d\n",imax);
		fprintf(f,"#define M %d\n",imax-jmax);
		fprintf(f,"double mcmom[MOM][MOM]={\n");
		for(i=0; i<m; i++) {
			fprintf(f,"{");
			for(j=0; j<m; j++) {
				if(mom[i*m+j]==0)
					fprintf(f,"0");
				else {
					fprintf(f,"%.15e",
						mom[i*m+j]);
				}
				if(j+1<m)fprintf(f,",");
			}
			fprintf(f,"}"); if(i<m-1)fprintf(f,",");
			fprintf(f,"\n");
		}
		fprintf(f,"};\n");
		if(exactmom()==0)fprintf(f,"#define EXACT 1\n");
		writeigen(f,mom,m);
		fclose(f);
	}
	exit(0);
}


char *STRDUP(s)
char *s;
{
	char *p;
	if(s==0)return 0;
	p=(char*)malloc(strlen(s)+1);
	if(p==0) {
		fprintf(stderr,"can't strdup\n");
		exit(1);
	}
	strcpy(p,s);
	return p;
}
#define SYMMETRY
#define XMOMENTS
#include "./undef.h"
#define A(i) int symmetry()
#define F0(v,i) int symmetry()
#define F1(v,i) int symmetry()
#define F2(v,i1,i2) int symmetry()
#define D(v,i) int symmetry()
#define L1V2(v1,v2,i) int symmetry()
#define L1V3(v1,v2,v3,i) int symmetry()
#define F3(v,i1,i2,i3) int symmetry()
#include "./define.h"
symmetry(mom,m)
double *mom;
{
	int i,j,k,l;
	double *q,*s;
	double dsq,d;
	q=(double*)malloc(2*m*m*sizeof*q);
	if(q==0) {
		fprintf(stderr,"can't malloc symmetry\n");
		return Void;
	}
	s=q+m*m;
	for(i=0; i<m; i++)for(j=0; j<m; j++)mom[i*m+j]*=oddzero[i][j];
	for(k=0; mperms[k].n>1; k++) {
		l=0;
		do {
			for(i=0; i<m; i++) {
				for(j=0; j<m; j++)q[i*m+j]=mom[i*m+j]+mom[mperms[k].s2[i]*m+mperms[k].s2[j]];
			}
			for(i=0; i<m; i++) {
				for(j=0; j<m; j++)s[i*m+j]=.25*(q[i*m+j]+q[mperms[k].sn[i]*m+mperms[k].sn[j]]);
			}
			dsq=0;
			for(i=0; i<MM*MM; i++) {
				d=mom[i]-s[i];
				if(d*d>dsq)dsq=d*d;
				mom[i]=s[i];
			}
			fprintf(stderr,"k=%d l=%d dsq=%.8e\n",k,l,dsq);
		} while(++l<sym&&dsq>1e-35);
	}
	l=0;
	for(i=0; i<m; i++)for(j=0; j<m; j++) {
		if(oddzero[i][j]==0&&mom[i*m+j]!=0)l=1;
	}
	if(l)fprintf(stderr,"moments: botched zero! use sym=0\n");
	free(q);
}

exact(mom,m)
double *mom;
{
	int i,j,k,l;
	if(BAD<0)return 0;
	k=l=0;
	for(i=0; i<m; i++)for(j=0; j<m; j++) {
		if(xmom[i][j]!=BAD) {
			mom[i*m+j]=xmom[i][j];
			if(xmom[i][j]&&!oddzero[i][j])l++;
		}
		else k++;
	}
	if(l)fprintf(stderr,"moments: botched xmom zero! try gosset -skipxmom\n");
	return !k;
}

exactmom() { return ANYBAD; }
dsort(a,b) double *a,*b; { if(*a>*b)return 1; if(*a<*b) return -1; return 0;}

hhh(a,n)
double *a;
{
	int i,j,k,l,nn,io;
	double s,d;
	static double *v,*y; double z;
	static int on;
	if(n>on) {
		if(v)free(v);
		v=(double*)malloc(2*n*sizeof*v);
		if(!v)fprintf(stderr,"can't malloc hhh()\n"),exit(1);
		on=n;
		y=v+n;
	}
	nn=n-1;
	for(i=1; i<n; i++) {
		io=i-1;
		s=0;
		for(j=i; j<n; j++) {
			v[j]=a[j*n+io];
			s+=v[j]*v[j];
		}
		s=sqrt(s);
		if(s<1e-10)continue;
		if(v[i]<0)s= -s;
		v[i]=sqrt(.5*(1+v[i]/s));
		d=.5/(v[i]*s);
		for(j=i+1; j<n; j++)v[j]*=d;
		for(l=i; l<n; l++) {
			d=0;
			for(k=i; k<n; k++)d+=v[k]*a[l*n+k];
			y[l]=2*d;
		}
		z=0; for(k=i; k<n; k++)z+=v[k]*y[k];
		z*=2;
		for(j=i+1; j<n; j++)a[j*n+io]=a[io*n+j]=0;
		for(j=i; j<n; j++)for(k=j; k<n; k++)
			a[j*n+k]=a[k*n+j]+=v[j]*v[k]*z-v[j]*y[k]-v[k]*y[j];
		a[i*n+io]=a[io*n+i]= -s;
	}
}

double smalleigen(a,n)
double *a;
{
	int i,j,k,l;
	double delta,add;
	double low,high;
	double *b;
	int nn=n*n;
	b=(double*)malloc(n*n*sizeof*b);
	if(!b)fprintf(stderr,"can't malloc smalleigen()\n"),exit(1);
	delta=.5; add=0;
	for(i=0; i<nn; i++)b[i]=a[i];
	if(negpivot(b,n)) do {
		delta*=2;
		add+=delta;
		for(i=0; i<nn; i++)b[i]=a[i];
		for(i=0; i<n; i++)b[i*n+i]+=add;
	} while(negpivot(b,n));
	else do {
		delta*=2;
		add-=delta;
		for(i=0; i<nn; i++)b[i]=a[i];
		for(i=0; i<n; i++)b[i*n+i]+=add;
	} while(!negpivot(b,n));
	if(add<0) { low=add; high=add+delta; }
	else { low=add-delta; high=add; }
	for(k=0; k<64; k++) {
		add=(low+high)*.5;
		for(i=0; i<nn; i++)b[i]=a[i];
		for(i=0; i<n; i++)b[i*n+i]+=add;
		if(negpivot(b,n))low=add;
		else high=add;
	}
	free(b);
	return -add;
}

negpivot(a,n)
double *a;
{
	int i,j,k,l;
	double p;
	int io;
	for(i=1; i<n; i++) {
		io=i-1;
		if(a[io*n+io]<1e-15)return 1;
		p= -a[i*n+io]/a[io*n+io];
		a[i*n+i]+=a[io*n+i]*p;
		if(i>=n-1)break;
		a[i*n+i+1]+=a[io*n+i+1]*p;
	}
	return a[n*n-1]<1e-15;
}

writeigen(f,mom,m)
FILE *f;
double *mom;
{
	hhh(mom,m);
	fprintf(f,"#define SMALLEIGEN %.8e\n",smalleigen(mom,m));
}
