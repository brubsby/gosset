#define Void 0
#define SINGULAR (-1e35)
#define ZERODET (-1e35)
#define NZ(x) ((x)<-1e-10||(x)>1e-10)
#define MOMENTS 0
#include "./moments.h"
/* prevent multiple defs from interp.h vs. gv.c */
#define v X1v
#define s X1s
#define t X1t
#define dtag X1dtag
#define sph X1sph
#define pcon X1pcon
#define pcontxt X1pcontxt
#include "./interp.h"
#undef v
#undef s
#undef t
#undef dtag
#undef sph
#undef pcon
#undef pcontxt
#undef V
#define GRADONLY 1  /* if GRADONLY is 1 then grad call assumes same a[][] */
#include <stdio.h>
#include "./math.h"
#define CODE 1
#include "./samplecv.h"
#undef CODE
#if SAMPLECV
int omit;
double scv(i,j,n) {
	if(omit) {
		if(i>=omit-1)i++;
		if(j>=omit-1)j++;
		n++;
	}
#if SAMPLECV==1
	return samplecv(i,j,n);
#else
	return cmatrix(i,j,n);
#endif
}
#endif
#define GET(a,b,c,d) a=save[k].a; b=save[k].b; c=save[k].c; d=save[k].d
#define PUT(a,b,c,d) save[k].a=a; save[k].b=b; save[k].c=c; save[k].d=d
double trace(a,k,n,grad)
double *a,*grad;
{
	int i,j,l,i2,id;
	int z;
	double d;
	double *aa;
	static double *mom,*b,*t,*inv,*x,*y,vvv;
	static int oldk,m,mm,m2,mm2,k2;
	static double *c,*xv,*xxv;
	static int on, n2;
	if(a==0) {
		static struct trace {
			double *mom,*b,*t,*inv,*x,*y,vvv;
			int oldk,m,mm,m2,mm2,k2;
			double *c,*xv,*xxv;
			int on,n2;
		} *save,zs;
		static nsave;
		l=n; if(n<0)n= -n;
		if(nsave!=n) {
			if(save)free(save);
			save=(struct trace*)malloc(n*sizeof*save);
			if(save==0)fprintf(stderr,"can't malloc save\n"),exit(1);
			nsave=n;
			for(i=0; i<n; i++)save[i]=zs;
		}
		if(l>0) {
			GET(mom,b,t,inv);
			GET(x,y,vvv,oldk);
			GET(m,mm,m2,mm2);
			GET(k2,c,xv,xxv);
			on=save[k].on; n2=save[k].n2;
		}
		else {
			PUT(mom,b,t,inv);
			PUT(x,y,vvv,oldk);
			PUT(m,mm,m2,mm2);
			PUT(k2,c,xv,xxv);
			save[k].on=on; save[k].n2=n2;
		}
		return SINGULAR;
	}
	if(k==0) {
		k=K; n/=k;
	}
	if(GRADONLY&&grad!=0)goto gradonly;
	if(oldk!=k) {
		m=MOM;
		mm=m*m;
		oldk=k;
		if(oldk!=K) {
			fprintf(stderr,"trace called with k=%d not %d\n",k,K);
			exit(1);
		}
		m2=m*2;
		mm2=mm*2;
		if(mom)free(mom);
		mom=(double*)malloc((6*mm+1)*sizeof*mom);
		if(mom==0) {
			fprintf(stderr,"can't malloc %dx%d\n",m,m);
			exit(1);
		}
		b=mom+mm;
		t=b+mm;
		inv=t+2*mm;
		x=inv+mm;
		y=x+m;
		for(i=0; i<m; i++)for(j=0; j<m; j++)mom[i*m+j]=mcmom[i][j];
	}
#if SAMPLECV
	if(n!=on) {
		on=n;
		if(c)free(c);
		n2=n*2;
		i=n*n*2;
		j=n*n+2*m*n;
		if(j<i)j=i;
		c=(double*)malloc(j*sizeof*c);
		if(c==0) {
			fprintf(stderr,"can't malloc c array\n");
			exit(1);
		}
		xv=c+n*n;
		xxv=xv+m*n;
		for(i=0; i<n; i++)for(j=0; j<n; j++)c[i*n2+j]=scv(i,j,n);
		for(i=0; i<n; i++)for(j=0; j<i; j++)if(NZ(c[i*n2+j]-c[j*n2+i])) {
			fprintf(stderr,"can't deal with samplecv, matrix not symmetric.\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=n; j<n2; j++)c[i*n2+j]=0;
		for(i=0; i<n; i++)c[i*n2+i+n]=1;
		if(qsolve(c,n,n2)==0) {
			fprintf(stderr,"can't invert samplecv\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)c[i*n+j]=c[i*n2+j+n];
	}
#endif
	for(i=0; i<mm2; i++)t[i]=0;
	for(l=0; l<n; l++) {
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i,j) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
		z= -1;
		aa=a+l*k;
#include "./define.h"
#if SAMPLECV
		for(i=0; i<m; i++)xv[l*m+i]=x[i];
#else 
		for(i=0; i<m; i++)for(j=i; j<m; j++)t[i*m2+j]+=x[i]*x[j];
#endif
	}
#if SAMPLECV
	for(l=0; l<n; l++) {
		for(i=0; i<m; i++) {
			d=0; for(j=0; j<n; j++)d+=c[l*n+j]*xv[j*m+i];
			xxv[l*m+i]=d;
		}
	}
	for(i=0; i<m; i++)for(j=i; j<m; j++) {
		d=0;
		for(l=0; l<n; l++)d+=xv[l*m+i]*xxv[l*m+j];
		t[i*m2+j]=d;
	}
#endif
	for(i=0; i<m; i++) {
		for(j=i+1; j<m; j++)t[j*m2+i]=t[i*m2+j];
		t[i*m2+i+m]=1;
	}
	if(solve(t,m,m2)==0)return SINGULAR;
	for(i=0; i<m; i++)for(j=0; j<m; j++)inv[i*m+j]=t[i*m2+j+m];
	vvv=0;
	for(i=0; i<mm; i++)vvv+=inv[i]*mom[i];
	if(grad==0)return vvv;
gradonly:
	for(i=0; i<m; i++) {
		for(j=0; j<m; j++) {
			d=0;
			for(i2=0; i2<m; i2++)d+=mom[i*m+i2]*inv[i2*m+j];
			b[i*m+j]=d;
		}
	}
	for(i=0; i<m; i++) {
		for(j=i; j<m; j++) {
			d=0;
			for(i2=0; i2<m; i2++)d+=inv[i*m+i2]*b[i2*m+j];
			t[i*m+j]=d;
			t[j*m+i]=d;
		}
	}
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i1,i2) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
	for(l=0; l<n; l++) {
		aa=a+l*k;
#if SAMPLECV
		for(i=0; i<m; i++)x[i]=xxv[l*m+i];
#else
		for(i=0; i<m; i++)x[i]=0;
		z= -1;
#include "./define.h"
#endif
		for(id=0; id<k; id++) {
			for(i=0; i<m; i++)y[i]=0;
			z= -1;
#include "./undef.h"
#define F0(v,i) ++z
#define F1(v,i1) ++z
#define D(v,i) if(id==i)y[z]+=v
#define F2(v,i1,i2) ++z
#define F3(v,i1,i2,i3) ++z
#define L1V2(v1,v2,i) ++z
#define L1V3(v1,v2,v3,i) ++z
#define A(i) aa[i]
#include "./define.h"
			d=0;
			for(i=0; i<m; i++)for(j=i+1; j<m; j++) {
				d+=(x[i]*y[j]+x[j]*y[i])*t[i*m+j];
			}
			for(i=0; i<m; i++)d+=x[i]*y[i]*t[i*m+i];
			grad[l*k+id]=d;
		}
	}
	return vvv;
}

int detneg;
double logdet(a,m)
double *a;
{
	double *b;
	double t;
	double prod=0;
	int i,j,k;
	double max,pivot;
	detneg=0;
	b=(double*)malloc(m*m*sizeof*b);
	if(b==0) {
		fprintf(stderr,"can't malloc array!\n");
		exit(1);
	}
	for(k=0; k<m; k++) {
		max=0; for(i=0; i<m; i++) {
			if(a[k*m+i]>max||a[k*m+i]<-max) {
				max=a[k*m+i];
				if(max<0)max= -max;
			}
		}
		if(max==0) { prod=ZERODET; goto singular; }
		for(i=0; i<m; i++)b[k*m+i]=a[k*m+i]/max;
		prod+=log(max);
	}
	for(k=0; k<m; k++) {
		max=b[k*m+k]; if(max<0)max= -max; j=k;
		for(i=k+1; i<m; i++) {
			if(b[i*m+k]>max||b[i*m+k]<-max) {
				j=i;
				max=b[i*m+k];
				if(max<0)max= -max;
			}
		}
		if(max==0) { prod=ZERODET; goto singular; }
		if(j!=k) {
			for(i=0; i<m; i++) {
				t=b[k*m+i]; b[k*m+i]=b[j*m+i]; b[j*m+i]=t;
			}
			detneg^=1;
		}
		prod+=log(max);
		if(b[k*m+k]<0)max= -max;
		for(i=0; i<m; i++)b[k*m+i]/=max;
		if(max<0)detneg^=1;
		for(j=k+1; j<m; j++) {
			pivot=b[j*m+k];
			for(i=0; i<m; i++)b[j*m+i]-=pivot*b[k*m+i];
		}
	}
singular:
	free(b);
	return prod;
}

double *dtc;
int dton;
double dtrace(a,m,n,grad)
double *a,*grad;
{
	int i,j,k,z;
	int n2;
	double d;
	double *aa;
	double mom[MOM][MOM],x[MOM],y[MOM];
	static double vvv;
	double *xv,*xxv;
	if(a==0) {
		static struct dtrace {
			double vvv;
			double *dtc;
			int dton;
		} *save,zs;
		static nsave;
		j=n; if(n<0)n= -n;
		if(nsave!=n) {
			if(save)free(save);
			save=(struct dtrace*)malloc(n*sizeof*save);
			if(save==0)fprintf(stderr,"can't malloc save\n"),exit(1);
			nsave=n;
			for(i=0; i<n; i++)save[i]=zs;
		}
		if(j>0) {
			vvv=save[m].vvv;
			dtc=save[m].dtc;
			dton=save[m].dton;
		}
		else {
			save[m].vvv=vvv;
			save[m].dtc=dtc;
			save[m].dton=dton;
		}
		return SINGULAR;
	}
	if(m==0) {
		m=K; n/=K;
	}
	if(grad) {
		gdtrace(a,m,n,grad);
		return vvv;
	}
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i,j) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
#if SAMPLECV
	if(n!=dton) {
		dton=n;
		n2=n*2;
		if(dtc)free(dtc);
		i=2*n*n;
		j=n*n+2*n*MOM;
		if(j<i)j=i;
		dtc=(double*)malloc(j*sizeof*dtc);
		if(dton==0) {
			fprintf(stderr,"can't malloc dton array\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)dtc[i*n2+j]=scv(i,j,n);
		for(i=0; i<n; i++)for(j=0; j<n; j++)if(NZ(dtc[i*n2+j]-dtc[j*n2+i])) {
			fprintf(stderr,"can't deal with samplecv, matrix not symmetric\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)dtc[i*n2+n+j]=0;
		for(i=0; i<n; i++)dtc[i*n2+i+n]=1;
		if(qsolve(dtc,n,n2)==0) {
			fprintf(stderr,"can't invert samplecv\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)dtc[i*n+j]=dtc[i*n2+n+j];
	}
	xv=dtc+n*n; xxv=xv+n*MOM;
#endif
	for(i=0; i<MOM; i++)for(j=0; j<MOM; j++)mom[i][j]=0;
	for(k=0; k<n; k++) {
		z= -1; aa=a+k*m;
#include "./define.h"
#if SAMPLECV
		for(i=0; i<MOM; i++)xv[k*MOM+i]=x[i];
#else
		for(i=0; i<MOM; i++)for(j=i; j<MOM; j++)mom[i][j]+=x[i]*x[j];
#endif
	}
#if SAMPLECV
	for(k=0; k<n; k++) {
		for(i=0; i<MOM; i++) {
			d=0; for(j=0; j<n; j++)d+=dtc[k*n+j]*xv[j*MOM+i];
			xxv[k*MOM+i]=d;
		}
	}
	for(i=0; i<MOM; i++)for(j=i; j<MOM; j++) {
		d=0;
		for(k=0; k<n; k++)d+=xv[k*MOM+i]*xxv[k*MOM+j];
		mom[i][j]=d;
	}
#endif
	for(i=0; i<MOM; i++)for(j=0; j<i; j++)mom[i][j]=mom[j][i];
	d=logdet(mom,MOM);
	if(d==ZERODET)return SINGULAR;
	return vvv=exp(-d/MOM);
}

gdtrace(a,m,n,grad)
double *a,*grad;
{
	double t[MOM][2*MOM],x[MOM],y[MOM],*aa,d;
	int i,j,k,id,z;
	int n2;
	double *xv,*xxv;
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i,j) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
#if SAMPLECV
	if(n!=dton) {
		dton=n;
		n2=n*2;
		if(dtc)free(dtc);
		i=2*n*n;
		j=n*n+2*n*MOM;
		if(j<i)j=i;
		dtc=(double*)malloc(j*sizeof*dtc);
		if(dton==0) {
			fprintf(stderr,"can't malloc dton array\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)dtc[i*n2+j]=scv(i,j,n);
		for(i=0; i<n; i++)for(j=0; j<n; j++)if(NZ(dtc[i*n2+j]-dtc[j*n2+i])) {
			fprintf(stderr,"can't deal with samplecv, matrix not symmetric\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)dtc[i*n2+n+j]=0;
		for(i=0; i<n; i++)dtc[i*n2+i+n]=1;
		if(qsolve(dtc,n,n2)==0) {
			fprintf(stderr,"can't invert samplecv\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)dtc[i*n+j]=dtc[i*n2+n+j];
	}
	xv=dtc+n*n; xxv=xv+n*MOM;
#endif
	for(i=0; i<MOM; i++)for(j=i; j<MOM; j++)t[i][j]=0;
	for(k=0; k<n; k++) {
		z= -1; aa=a+k*m;
#include "./define.h"
#if SAMPLECV
		for(i=0; i<MOM; i++)xv[k*MOM+i]=x[i];
#else
		for(i=0; i<MOM; i++)for(j=i; j<MOM; j++)t[i][j]+=x[i]*x[j];
#endif
	}
#if SAMPLECV
	for(k=0; k<n; k++) {
		for(i=0; i<MOM; i++) {
			d=0; for(j=0; j<n; j++)d+=dtc[k*n+j]*xv[j*MOM+i];
			xxv[k*MOM+i]=d;
		}
	}
	for(i=0; i<MOM; i++)for(j=i; j<MOM; j++) {
		d=0;
		for(k=0; k<n; k++)d+=xv[k*MOM+i]*xxv[k*MOM+j];
		t[i][j]=d;
	}
#endif
	for(i=0; i<MOM; i++)for(j=0; j<i; j++)t[i][j]=t[j][i];
	for(i=0; i<MOM; i++) {
		for(j=MOM; j<2*MOM; j++)t[i][j]=0;
		t[i][MOM+i]=1;
	}
	solve(t,MOM,2*MOM);
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i,j) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
	for(k=0; k<n; k++) {
		aa=a+k*m;
#if SAMPLECV
		for(i=0; i<MOM; i++)x[i]=xxv[k*MOM+i];
#else
		for(i=0; i<MOM; i++)x[i]=0;
		z= -1;
#include "./define.h"
#endif
		for(id=0; id<m; id++) {
			for(i=0; i<MOM; i++)y[i]=0;
			z= -1;
#include "./undef.h"
#define F0(v,i) ++z
#define F1(v,i1) ++z
#define D(v,i) if(id==i)y[z]+=v
#define F2(v,i1,i2) ++z
#define F3(v,i1,i2,i3) ++z
#define L1V2(v1,v2,i) ++z
#define L1V3(v1,v2,v3,i) ++z
#define A(i) aa[i]
#include "./define.h"
			d=0;
			for(i=0; i<MOM; i++)for(j=i+1; j<MOM; j++) {
				d=d+(x[i]*y[j]+x[j]*y[i])*t[i][j+MOM];
			}
			for(i=0; i<MOM; i++)d+=x[i]*y[i]*t[i][i+MOM];
			grad[k*m+id]=d;
		}
	}
	if(detneg) {
		k=m*n;
		for(i=0; i<k; i++)grad[i]= -grad[i];
	}
}

double X1atrace(a,k,n,grad)
double *a,*grad;
{
	int i,j,l,i2,id;
	int z;
	double d;
	double *aa;
	static double *mom,*b,*t,*inv,*x,*y,vvv;
	static int oldk,m,mm,m2,mm2,k2;
	static double *c,*xv,*xxv;
	static int on, n2;
	if(a==0) {
		static struct trace {
			double *mom,*b,*t,*inv,*x,*y,vvv;
			int oldk,m,mm,m2,mm2,k2;
			double *c,*xv,*xxv;
			int on,n2;
		} *save,zs;
		static nsave;
		l=n; if(n<0)n= -n;
		if(nsave!=n) {
			if(save)free(save);
			save=(struct trace*)malloc(n*sizeof*save);
			if(save==0)fprintf(stderr,"can't malloc save\n"),exit(1);
			nsave=n;
			for(i=0; i<n; i++)save[i]=zs;
		}
		if(l>0) {
			GET(mom,b,t,inv);
			GET(x,y,vvv,oldk);
			GET(m,mm,m2,mm2);
			GET(k2,c,xv,xxv);
			on=save[k].on; n2=save[k].n2;
		}
		else {
			PUT(mom,b,t,inv);
			PUT(x,y,vvv,oldk);
			PUT(m,mm,m2,mm2);
			PUT(k2,c,xv,xxv);
			save[k].on=on; save[k].n2=n2;
		}
		return SINGULAR;
	}
	if(k==0) {
		k=K; n/=k;
	}
	if(GRADONLY&&grad!=0)goto gradonly;
	if(oldk!=k) {
		m=MOM;
		mm=m*m;
		oldk=k;
		if(oldk!=K) {
			fprintf(stderr,"trace called with k=%d not %d\n",k,K);
			exit(1);
		}
		m2=m*2;
		mm2=mm*2;
		if(mom)free(mom);
		mom=(double*)malloc((6*mm+1)*sizeof*mom);
		if(mom==0) {
			fprintf(stderr,"can't malloc %dx%d\n",m,m);
			exit(1);
		}
		b=mom+mm;
		t=b+mm;
		inv=t+2*mm;
		x=inv+mm;
		y=x+m;
		for(i=0; i<m; i++)for(j=0; j<m; j++)mom[i*m+j]=mcmom[i][j];
	}
#if SAMPLECV
	if(n!=on) {
		on=n;
		if(c)free(c);
		n2=n*2;
		i=n*n*2;
		j=n*n+2*m*n;
		if(j<i)j=i;
		c=(double*)malloc(j*sizeof*c);
		if(c==0) {
			fprintf(stderr,"can't malloc c array\n");
			exit(1);
		}
		xv=c+n*n;
		xxv=xv+m*n;
		for(i=0; i<n; i++)for(j=0; j<n; j++)c[i*n2+j]=scv(i,j,n);
		for(i=0; i<n; i++)for(j=0; j<i; j++)if(NZ(c[i*n2+j]-c[j*n2+i])) {
			fprintf(stderr,"can't deal with samplecv, matrix not symmetric.\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=n; j<n2; j++)c[i*n2+j]=0;
		for(i=0; i<n; i++)c[i*n2+i+n]=1;
		if(qsolve(c,n,n2)==0) {
			fprintf(stderr,"can't invert samplecv\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)c[i*n+j]=c[i*n2+j+n];
	}
#endif
	for(i=0; i<mm2; i++)t[i]=0;
	for(l=0; l<n; l++) {
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i,j) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
		z= -1;
		aa=a+l*k;
#include "./define.h"
#if SAMPLECV
		for(i=0; i<m; i++)xv[l*m+i]=x[i];
#else 
		for(i=0; i<m; i++)for(j=i; j<m; j++)t[i*m2+j]+=x[i]*x[j];
#endif
	}
#if SAMPLECV
	for(l=0; l<n; l++) {
		for(i=0; i<m; i++) {
			d=0; for(j=0; j<n; j++)d+=c[l*n+j]*xv[j*m+i];
			xxv[l*m+i]=d;
		}
	}
	for(i=0; i<m; i++)for(j=i; j<m; j++) {
		d=0;
		for(l=0; l<n; l++)d+=xv[l*m+i]*xxv[l*m+j];
		t[i*m2+j]=d;
	}
#endif
	for(i=0; i<m; i++) {
		for(j=i+1; j<m; j++)t[j*m2+i]=t[i*m2+j];
		t[i*m2+i+m]=1;
	}
	if(solve(t,m,m2)==0)return SINGULAR;
	for(i=0; i<m; i++)for(j=0; j<m; j++)inv[i*m+j]=t[i*m2+j+m];
	vvv=0;
	for(i=0; i<m; i++)vvv+=inv[i*m+i];
	if(grad==0)return vvv;
gradonly:
	for(i=0; i<m; i++) {
		for(j=i; j<m; j++) {
			d=0;
			for(i2=0; i2<m; i2++)d+=inv[i*m+i2]*inv[i2*m+j];
			t[i*m+j]=d;
			t[j*m+i]=d;
		}
	}
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i1,i2) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
	for(l=0; l<n; l++) {
		aa=a+l*k;
#if SAMPLECV
		for(i=0; i<m; i++)x[i]=xxv[l*m+i];
#else
		for(i=0; i<m; i++)x[i]=0;
		z= -1;
#include "./define.h"
#endif
		for(id=0; id<k; id++) {
			for(i=0; i<m; i++)y[i]=0;
			z= -1;
#include "./undef.h"
#define F0(v,i) ++z
#define F1(v,i1) ++z
#define D(v,i) if(id==i)y[z]+=v
#define F2(v,i1,i2) ++z
#define F3(v,i1,i2,i3) ++z
#define L1V2(v1,v2,i) ++z
#define L1V3(v1,v2,v3,i) ++z
#define A(i) aa[i]
#include "./define.h"
			d=0;
			for(i=0; i<m; i++)for(j=i+1; j<m; j++) {
				d+=(x[i]*y[j]+x[j]*y[i])*t[i*m+j];
			}
			for(i=0; i<m; i++)d+=x[i]*y[i]*t[i*m+i];
			grad[l*k+id]=d;
		}
	}
	return vvv;
}

/* entry to rescale a[] to user coords, for a-optimal */
double atrace(a,k,n,grad)
double *a,*grad;
{
	static double *aa;
	static int naa;
	int i,j,l;
	double result;
	if(k==0) { n/=K; k=K; }
	if(naa<k*n) {
		if(!aa) { /* sort X1v[][] */
			for(i=0; i<NV; i++) {
				for(j=i; j<NV; j++) {
					for(l=0; l<NW-1; l++)if(l!=i&&X1v[j][l]!=0)break;
					if(l<NW-1)continue;
					for(l=0; l<NW; l++) {
						result=X1v[i][l]; X1v[i][l]=X1v[j][l]; X1v[j][l]=result;
					}
				}
				if(0) { for(l=0; l<NW; l++)fprintf(stderr," %.6f",X1v[i][l]); fprintf(stderr,"\n"); }
			}
		}
		if(aa)free(aa);
		aa=(double*)malloc(k*n*sizeof*aa);
		naa=k*n;
	}
	if(a) {
		for(i=0; i<n; i++) {
			for(j=0; j<k; j++)aa[i*k+j]=a[i*k+j]*X1v[j][j]+X1v[j][NW-1];
		}
		result=X1atrace(aa,k,n,grad);
	}
	else result=X1atrace(a,k,n,grad);
	if(grad) {
		for(i=0; i<n; i++) {
			for(j=0; j<k; j++)grad[i*k+j]*=X1v[j][j];
		}
	}
	return result;
}

#define PACKEDSCALE 1
#include "./samplecv.h"
#define SINGULAR (-1e35)
double mindist,potbias,rzero,potwell,pothole,firstwell,*tscale;
double xpotential(a,m,n,grad,upot)
double *a,*grad;
{
	int i,j,k,l;
	double sum[40];
	int ns[40];
	static double *rgrad,opot;
	double v[100]; static double w[100]; /* max dimension */
	double term,tempg,dmz,d,dsq,e,dmzsq;
	double termg,phdsq,phd,phq;
	static int on,om,mn;
	double geomean;
#if PACKSCALE
	static double *alta;
#endif
	if(m==0) {
		m=K;
		n/=K;
	}
	if(on!=n||om!=m) {
		on=n; om=m; mn=m*n;
		if(m>100)fprintf(stderr,"can't do more than 100 dimension\n"),exit(1);
		if(rgrad)free(rgrad);
#if PACKSCALE
		rgrad=(double*)malloc(2*m*n*sizeof*rgrad);
		alta=rgrad+m*n;
#else
		rgrad=(double*)malloc(m*n*sizeof*rgrad);
#endif
		if(rgrad==0)fprintf(stderr,"can't malloc rgrad\n"),exit(1);
	}
	if(grad) {
		for(i=0; i<mn; i++)grad[i]=rgrad[i];
		if(upot)return opot;
#include "./undef.h"
#define F0(v,i)
#define F1(v,i)
#define D(v1,i) v[i]=1
#define F2(v,i1,i2)
#define F3(v,i1,i2,i3)
#define L1V2(v1,v2,i)
#define L1V3(v1,v2,v3,i)
#define A(i) 0
		for(i=0; i<m; i++)v[i]=0;
#include "./define.h"
		for(k=0; k<n; k++)for(i=0; i<m; i++)grad[k*m+i]*=v[i];
		return opot;
	}
#if PACKSCALE
	for(k=0; k<n; k++)for(i=0; i<m; i++)alta[k*m+i]=a[k*m+i]*pscale[i];
	a=alta;
#endif
	geomean=0; for(i=0; i<m; i++)geomean+=log(pscale[i]);
	geomean=exp(geomean/m);
	geomean*=geomean;
	l=0; ns[0]=0; sum[0]=0;
	for(i=0; i<mn; i++)rgrad[i]=0;
	mindist=1e30;
	if(tscale)for(k=0; k<n; k++)tscale[k]=mindist;
	for(k=0; k<n; k++)for(j=k+1; j<n; j++) {
		dsq=0;
		for(i=0; i<m; i++) {
			e=v[i]=a[k*m+i]-a[j*m+i];
			dsq+=e*e;
		}
		d=sqrt(dsq);
		if(d<mindist)mindist=d;
		if(tscale) {
			if(d<tscale[k])tscale[k]=d;
			if(d<tscale[j])tscale[j]=d;
		}
		dmz=d-rzero;
		if(dmz<=0) {
			opot= SINGULAR; return opot;
		}
		dmzsq=dmz*dmz;
		phq=1./(dmzsq*d);
		term=1/dmz-potbias;
		if(pothole) {
			phdsq=geomean+dsq;
			phd=sqrt(phdsq);
			term+=pothole/phd;
			phq+=pothole/(phdsq*phd);
		}
		if(ns[l]<=1) {
			sum[l]+=term; ns[l]++;
			while(l>0&&ns[l]>=ns[l-1]) {
				sum[l-1]+=sum[l];
				ns[l-1]+=ns[l];
				--l;
			}
		}
		else {
			sum[++l]=term; ns[l]=1;
		}
		for(i=0; i<m; i++) {
			termg=v[i]*phq;
			rgrad[j*m+i]-=termg;
			rgrad[k*m+i]+=termg;
		}
	}
	if(potwell) {
		if(firstwell==0) {
			firstwell=1;
			for(i=0; i<m; i++)w[i]=0;
			for(k=0; k<n; k++) {
				for(i=0; i<m; i++)w[i]+=a[k*m+i];
			}
			for(i=0; i<m; i++)w[i]/=n;
		}
		for(k=0; k<n; k++) {
			dsq=1;
			for(i=0; i<m; i++) {
				e=v[i]=a[k*m+i]-w[i];
				dsq+=e*e;
			}
			d=sqrt(dsq);
			term=potwell/d;
			if(ns[l]<=1) {
				sum[l]+=term; ns[l]++;
				while(l>0&&ns[l]>=ns[l-1]) {
					sum[l-1]+=sum[l];
					ns[l-1]+=ns[l];
					--l;
				}
			}
			else {
				sum[++l]=term; ns[l]=1;
			}
			term=potwell/(dsq*d);
			for(i=0; i<m; i++)rgrad[k*m+i]+=term*v[i];
		}
	}
	while(l>0) {
		sum[l-1]+=sum[l];
		l--;
	}
	if(tscale)for(k=0; k<n; k++) {
		d=(tscale[k]-rzero)/tscale[k];
		for(i=0; i<m; i++)rgrad[k*m+i]*=d;
	}
	return opot=sum[0];
}

double potential(a,m,n,grad)
double *a,*grad;
{
	return xpotential(a,m,n,grad,0);
}

double upotential(a,m,n,grad)
double *a,*grad;
{
	return xpotential(a,m,n,grad,1);
}

setbias(a,m,n)
double *a;
{
	potbias=0;
	firstwell=0;
	potbias=potential(a,m,n,0)/((n*(n-1))/2);
}

setrzero(a,m,n)
double *a;
{
	potential(a,m,n,0);
	rzero+=.5*(mindist-rzero);
}

double packdist(a,m,n,grad)
double *a,*grad;
{
	double save=rzero;
	rzero=0;
	if(potential(a,m,n,grad)<=SINGULAR) {
		rzero=save;
		return SINGULAR;
	}
	rzero=save;
#if PACKSCALE
	return 1/mindist;
#else
	return 1/(mindist*pscale[0]);
#endif
}

int moviecount;
movie(a,m,n)
double *a;
{
	int i,j,k;
	static int frame=0;
	FILE *f;
	char in[1024];
	if(frame>=moviecount)return Void;
	sprintf(in,"movie.%d",frame++);
	f=fopen(in,"w");
	if(f==0)return Void;
	for(k=0; k<n; k++)for(i=0; i<m; i++)fprintf(f,"%.8f\n",a[k*m+i]);
	fclose(f);
}
double sumpower=0; /* infinite if zero, else vvv^sumpower */
double sumtrace(a,k,n,grad,funct)
double *a,*grad;
double (*funct)();
{
	int i,j,l;
	double vvv,ret,vvvmax,scale,rat;
	static double *x,*g;
	static int on;
	if(k==0) { k=K; n/=k; }
	if(on!=n) {
		if(x)free(x);
		x=(double*)malloc(k*n*2*sizeof*x);
		if(x==0)fprintf(stderr,"can't malloc x\n"),exit(1);
		g=x+n*k;
		on=n;
	}
	vvv=0;
	if(grad)for(i=0; i<n; i++)for(j=0; j<k; j++)grad[i*k+j]=0;
	vvvmax=0;
	scale=0;
	for(l=0; l<n; l++) {
#if SAMPLECV
		omit=l+1;
#endif
		for(i=0; i<l; i++)for(j=0; j<k; j++)x[i*k+j]=a[i*k+j];
		for(i=l+1; i<n; i++)for(j=0; j<k; j++)x[(i-1)*k+j]=a[i*k+j];
		(*funct)(0,l,n,0);
		if(grad==0)ret=(*funct)(x,k,n-1,0);
		else ret=(*funct)(x,k,n-1,g);
		(*funct)(0,l,-n,0);
		if(ret==SINGULAR)return ret;
		if(ret>vvvmax)vvvmax=ret;
		if(scale==0)scale=ret;
		if(ret>scale) {
			rat=exp(sumpower*log(scale/ret));
			vvv*=rat;
			if(grad)for(i=0; i<n; i++)for(j=0; j<k; j++)grad[i*k+j]*=rat;
			scale=ret;
		}
		ret/=scale;
		if(sumpower) {
			vvv+=exp(sumpower*log(ret));
			ret=exp((sumpower-1)*log(ret))/scale;
		}
		if(grad) {
			for(i=0; i<l; i++)for(j=0; j<k; j++)grad[i*k+j]+=ret*g[i*k+j];
			for(i=l+1; i<n; i++)for(j=0; j<k; j++)grad[i*k+j]+=ret*g[(i-1)*k+j];
		}
	}
#if SAMPLECV
	omit=0;
#endif
	if(sumpower==0)return vvvmax;
	return exp(log(vvv/n)/sumpower+log(scale));
}
double jtrace(a,k,n,grad)
double *a,*grad;
{
	return sumtrace(a,k,n,grad,trace);
}
double btrace(a,k,n,grad)
double *a,*grad;
{
	return sumtrace(a,k,n,grad,atrace);
}
double ctrace(a,k,n,grad)
double *a,*grad;
{
	return sumtrace(a,k,n,grad,dtrace);
}
double ftrace(a,k,n,grad)
double *a,*grad;
{
	double etrace();
	return sumtrace(a,k,n,grad,etrace);
}

qsolve(a,n,n2)
double *a;
{
	int i,j;
#if SAMPLECV==1
	return solve(a,n,n2);
#else
	for(i=0; i<n; i++)for(j=0; j<n; j++)a[i*n2+j+n]=a[i*n2+j];
	return 1;
#endif
}

/* e-optimal stuff */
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

double epower(inv,t,mom,m)
double *inv,*t,*mom;
{
	int i,j,k,l,mm;
	double max;
	double d;
	double scale;
	double count;
	scale=0;
	mm=m*m;
	l=sumpower;
	count=1;
	for(i=0; i<mm; i++)mom[i]=inv[i];
	while((l/=2)>=1) {
		count*=2;
		max=0;
		for(i=0; i<mm; i++) {
			t[i]=mom[i];
			if(t[i]>max||t[i]<-max) {
				max=t[i];
				if(max<0)max= -max;
			}
		}
		scale+=log(max);
		scale*=2;
		for(i=0; i<mm; i++)t[i]/=max;
		for(i=0; i<m; i++)for(j=i; j<m; j++) {
			d=0;
			for(k=0; k<m; k++)d+=t[i*m+k]*t[k*m+j];
			mom[i*m+j]=mom[j*m+i]=d;
		}
	}
	d=0;
	for(i=0; i<m; i++)d+=mom[i*m+i];
	d/=m;
	return exp((log(d)+scale)/count);
}

double etrace(a,k,n,grad)
double *a,*grad;
{
	int i,j,l,i2,id;
	int z;
	double d;
	double *aa;
	static double *mom,*b,*t,*inv,*x,*y,vvv;
	static int oldk,m,mm,m2,mm2,k2;
	static double *c,*xv,*xxv;
	static int on, n2;
	if(a==0) {
		static struct trace {
			double *mom,*b,*t,*inv,*x,*y,vvv;
			int oldk,m,mm,m2,mm2,k2;
			double *c,*xv,*xxv;
			int on,n2;
		} *save,zs;
		static nsave;
		l=n; if(n<0)n= -n;
		if(nsave!=n) {
			if(save)free(save);
			save=(struct trace*)malloc(n*sizeof*save);
			if(save==0)fprintf(stderr,"can't malloc save\n"),exit(1);
			nsave=n;
			for(i=0; i<n; i++)save[i]=zs;
		}
		if(l>0) {
			GET(mom,b,t,inv);
			GET(x,y,vvv,oldk);
			GET(m,mm,m2,mm2);
			GET(k2,c,xv,xxv);
			on=save[k].on; n2=save[k].n2;
		}
		else {
			PUT(mom,b,t,inv);
			PUT(x,y,vvv,oldk);
			PUT(m,mm,m2,mm2);
			PUT(k2,c,xv,xxv);
			save[k].on=on; save[k].n2=n2;
		}
		return SINGULAR;
	}
	if(k==0) {
		k=K; n/=k;
	}
	if(GRADONLY&&grad!=0)goto gradonly;
	if(oldk!=k) {
		m=MOM;
		mm=m*m;
		oldk=k;
		if(oldk!=K) {
			fprintf(stderr,"trace called with k=%d not %d\n",k,K);
			exit(1);
		}
		m2=m*2;
		mm2=mm*2;
		if(mom)free(mom);
		mom=(double*)malloc((6*mm+1)*sizeof*mom);
		if(mom==0) {
			fprintf(stderr,"can't malloc %dx%d\n",m,m);
			exit(1);
		}
		b=mom+mm;
		t=b+mm;
		inv=t+2*mm;
		x=inv+mm;
		y=x+m;
		for(i=0; i<m; i++)for(j=0; j<m; j++)mom[i*m+j]=mcmom[i][j];
	}
#if SAMPLECV
	if(n!=on) {
		on=n;
		if(c)free(c);
		n2=n*2;
		i=n*n*2;
		j=n*n+2*m*n;
		if(j<i)j=i;
		c=(double*)malloc(j*sizeof*c);
		if(c==0) {
			fprintf(stderr,"can't malloc c array\n");
			exit(1);
		}
		xv=c+n*n;
		xxv=xv+m*n;
		for(i=0; i<n; i++)for(j=0; j<n; j++)c[i*n2+j]=scv(i,j,n);
		for(i=0; i<n; i++)for(j=0; j<i; j++)if(NZ(c[i*n2+j]-c[j*n2+i])) {
			fprintf(stderr,"can't deal with samplecv, matrix not symmetric.\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=n; j<n2; j++)c[i*n2+j]=0;
		for(i=0; i<n; i++)c[i*n2+i+n]=1;
		if(qsolve(c,n,n2)==0) {
			fprintf(stderr,"can't invert samplecv\n");
			exit(1);
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)c[i*n+j]=c[i*n2+j+n];
	}
#endif
	for(i=0; i<mm2; i++)t[i]=0;
	for(l=0; l<n; l++) {
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i,j) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
		z= -1;
		aa=a+l*k;
#include "./define.h"
#if SAMPLECV
		for(i=0; i<m; i++)xv[l*m+i]=x[i];
#else 
		for(i=0; i<m; i++)for(j=i; j<m; j++)t[i*m2+j]+=x[i]*x[j];
#endif
	}
#if SAMPLECV
	for(l=0; l<n; l++) {
		for(i=0; i<m; i++) {
			d=0; for(j=0; j<n; j++)d+=c[l*n+j]*xv[j*m+i];
			xxv[l*m+i]=d;
		}
	}
	for(i=0; i<m; i++)for(j=i; j<m; j++) {
		d=0;
		for(l=0; l<n; l++)d+=xv[l*m+i]*xxv[l*m+j];
		t[i*m2+j]=d;
	}
#endif
	for(i=0; i<m; i++) {
		for(j=i+1; j<m; j++)t[j*m2+i]=t[i*m2+j];
		t[i*m2+i+m]=1;
	}
	if(sumpower==0) {
		for(i=0; i<m; i++)for(j=0; j<m; j++)mom[i*m+j]=t[i*m2+j];
		hhh(mom,m);
		d=smalleigen(mom,m);
		if(d<1e-10)return SINGULAR;
		return 1./d;
	}
	if(solve(t,m,m2)==0)return SINGULAR;
	for(i=0; i<m; i++)for(j=0; j<m; j++)inv[i*m+j]=t[i*m2+j+m];
	vvv=epower(inv,t,mom,m);
	if(grad==0)return vvv;
gradonly:
	for(i=0; i<m; i++) {
		for(j=i; j<m; j++) {
			d=0;
			for(i2=0; i2<m; i2++)d+=mom[i*m+i2]*inv[i2*m+j];
			t[i*m+j]=d;
			t[j*m+i]=d;
		}
	}
#include "./undef.h"
#define F0(v,i) x[++z]=v
#define F1(v,i) x[++z]=v
#define D(v,i)
#define F2(v,i1,i2) x[++z]=v
#define F3(v,i,j,k) x[++z]=v
#define L1V2(v1,v2,i) x[++z]=A(i)
#define L1V3(v1,v2,v3,i) x[++z]=A(i)
#define A(i) aa[i]
	for(l=0; l<n; l++) {
		aa=a+l*k;
#if SAMPLECV
		for(i=0; i<m; i++)x[i]=xxv[l*m+i];
#else
		for(i=0; i<m; i++)x[i]=0;
		z= -1;
#include "./define.h"
#endif
		for(id=0; id<k; id++) {
			for(i=0; i<m; i++)y[i]=0;
			z= -1;
#include "./undef.h"
#define F0(v,i) ++z
#define F1(v,i1) ++z
#define D(v,i) if(id==i)y[z]+=v
#define F2(v,i1,i2) ++z
#define F3(v,i1,i2,i3) ++z
#define L1V2(v1,v2,i) ++z
#define L1V3(v1,v2,v3,i) ++z
#define A(i) aa[i]
#include "./define.h"
			d=0;
			for(i=0; i<m; i++)for(j=i+1; j<m; j++) {
				d+=(x[i]*y[j]+x[j]*y[i])*t[i*m+j];
			}
			for(i=0; i<m; i++)d+=x[i]*y[i]*t[i*m+i];
			grad[l*k+id]=d;
		}
	}
	return vvv;
}

/* write smallest eigenvalue of moments matrix. */
writeigen()
{
	double d;
	int i,j;
	hhh(mcmom,MOM);
	d=smalleigen(mcmom,MOM);
	printf("\tmoments.h: %d samples; smallest eigenvalue %.8e\n",SAMPLES,d);
	if(d<0)exit(1);
	exit(0);
}

#ifdef SMALLEIGEN
double smalleval=SMALLEIGEN;
#else
double smalleval=1;
#endif
