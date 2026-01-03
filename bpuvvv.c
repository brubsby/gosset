#define SINGULAR (-1e35)
#define NZ(x) ((x)<-1e-10||(x)>1e-10)
#define MOMENTS 0
static
#include "./moments.h"
/* prevent multiple defs from interp.h vs. gv.c */
#define v X2v
#define s X2s
#define t X2t
#define dtag X2dtag
#define sph X2sph
#define pcon X2pcon
#define pcontxt X2pcontxt
#include "./interp.h"
#undef v
#undef s
#undef t
#undef dtag
#undef sph
#undef pcon
#undef pcontxt
#define GRADONLY 1  /* if GRADONLY is 1 then grad call assumes same a[][] */
#include <stdio.h>
#include "./samplecv.h"
#if SAMPLECV
double scv();
#endif
#include "./math.h"
#define GET(a,b,c,d) a=save[k].a; b=save[k].b; c=save[k].c; d=save[k].d
#define PUT(a,b,c,d) save[k].a=a; save[k].b=b; save[k].c=c; save[k].d=d
double utrace(a,k,n,grad)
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
#include "./udefine.h"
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
#include "./udefine.h"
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
#include "./udefine.h"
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
#define ZERODET (-1e35)

extern double logdet();
extern int detneg;
extern double *dtc;
extern int dton;
double udtrace(a,m,n,grad)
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
		ugdtrace(a,m,n,grad);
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
#include "./udefine.h"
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

ugdtrace(a,m,n,grad)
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
#include "./udefine.h"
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
#include "./udefine.h"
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
#include "./udefine.h"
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

double X2uatrace(a,k,n,grad)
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
		static int nsave;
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
#include "./udefine.h"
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
#include "./udefine.h"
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
#include "./udefine.h"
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
double uatrace(a,k,n,grad)
double *a,*grad;
{
	static double *aa;
	static int naa;
	int i,j,l;
	double result;
	if(k==0) { n/=K; k=K; }
	if(naa<k*n) {
		if(!aa) { /* sort X2v[][] */
			for(i=0; i<NV; i++) {
				for(j=i; j<NV; j++) {
					for(l=0; l<NW-1; l++)if(l!=i&&X2v[j][l]!=0)break;
					if(l<NW-1)continue;
					for(l=0; l<NW; l++) {
						result=X2v[i][l]; X2v[i][l]=X2v[j][l]; X2v[j][l]=result;
					}
				}
			}
		}
		if(aa)free(aa);
		aa=(double*)malloc(k*n*sizeof*aa);
		naa=k*n;
	}
	if(a) {
		for(i=0; i<n; i++) {
			for(j=0; j<k; j++)aa[i*k+j]=a[i*k+j]*X2v[j][j]+X2v[j][NW-1];
		}
		result=X2uatrace(aa,k,n,grad);
	}
	else result=X2uatrace(a,k,n,grad);
	if(grad) {
		for(i=0; i<n; i++) {
			for(j=0; j<k; j++)grad[i*k+j]*=X2v[j][j];
		}
	}
	return result;
}
double sumtrace();
double ujtrace(a,k,n,grad)
double *a,*grad;
{
	return sumtrace(a,k,n,grad,utrace);
}
double ubtrace(a,k,n,grad)
double *a,*grad;
{
	return sumtrace(a,k,n,grad,uatrace);
}
double uctrace(a,k,n,grad)
double *a,*grad;
{
	return sumtrace(a,k,n,grad,udtrace);
}
double uetrace(a,k,n,grad)
double *a,*grad;
{
	extern double sumpower;
	extern double epower(),smalleigen();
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
		static int nsave;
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
#include "./udefine.h"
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
#include "./udefine.h"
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
#include "./udefine.h"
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
double uftrace(a,k,n,grad)
double *a,*grad;
{
	return sumtrace(a,k,n,grad,uetrace);
}
