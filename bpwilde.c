#define Void 0
#define INTEGRATE 0
#define MOMENTS 0
static
#include "./moments.h"
#define LIMIT limit
int limit=10000; /* iteration limit */
#define HORRIBLE 1e35 /* singular sted. -1 */
#define SINGULAR (-1e35) /* new singular return from trace */
int count;
int botchflag;
#define REGRAD newregrad
#define FRACTION .1
#define NORMDEBUG 0
#define DEBUG 1
#include <stdio.h>
#include "./math.h"
#include <signal.h>
double TINY=1e-8;
#define STEP 1e-2
#define ALL(i) for(i=0; i<nm; i++)
#define A(i) aaa[i]
#define G(i) ggg[i]
#define DIST (step)
#define INDEX k
static int sigquit;
static void fpquit() {
	sigquit++;
	if(sigquit>10) {
		fprintf(stderr,"%d fp errors, exit\n",sigquit);
		exit(1);
	}
	signal(SIGFPE,(void(*)())fpquit);
}
static double step;
static int k,m;
static double *aaa,*ggg;
static int nconstr;
static double *constr,*cv,*gg,*test,*dots,*testx,*testy,*dist;
static double *acopy;
static int *out,*mark;
static double *gcopy;
char *quit();

double wilde(a,marg,n,trace)
double *a;
double (*trace)();
{
	char *qf;
	FILE *f;
	int i,j,l;
	int nm;
	int z;
	double ot,d,dd;
	double *pat,*t,*aa,*th;
	botchflag=0;
	if(marg==0) {
		marg=K;
		n/=K;
	}
	m=marg;
	nm=n*m;
	pat=(double*)malloc((nm*4+m)*sizeof*pat);
	if(pat==0) {
		fprintf(stderr,"wilde can't malloc %d\n",nm);
		exit(1);
	}
	t=pat+nm;
	aa=t+nm;
	th=aa+nm;
	acopy=th+nm;
	step=STEP;
	nconstr=0;
#undef CONSTRAINT
#undef GRADIENT
#define CONSTRAINT(v) z++
#define GRADIENT(v,i)
	for(k=0; k<n; k++) {
		aaa=a+k*m;
		z=0;
#include "./constraint.h"
		if(z>nconstr)nconstr=z;
	}
	constr=(double*)malloc(
		nconstr*m*sizeof*constr
		+nconstr*sizeof*cv
		+nconstr*(nconstr+1)*sizeof*gg
		+m*sizeof*test
		+nconstr*nconstr*sizeof*dots
		+m*sizeof*gcopy
		+m*sizeof*testx
		+m*sizeof*testy
		+nconstr*sizeof*dist
	);
	if(constr==0) {
		fprintf(stderr,"can't malloc constraint\n");
		exit(1);
	}
	cv=constr+nconstr*m;
	gg=cv+nconstr;
	test=gg+nconstr*(nconstr+1);
	dots=test+m;
	gcopy=dots+nconstr*nconstr;
	testx=gcopy+m;
	testy=testx+m;
	dist=testy+m;
	out=(int*)malloc(2*nconstr*sizeof*out+(nconstr?0:1));
	if(out==0) {
		fprintf(stderr,"can't malloc out\n");
		exit(1);
	}
	mark=out+nconstr;
	ALL(i)pat[i]=0;
	for(k=0; k<n; k++) {
		aaa=a+k*m;
#include "./renorm.h"
		if(nconstr)renorm();
	}
	if(n<MOM)ot= -1; else
	ot=(*trace)(a,m,n,0);
	if(ot<=SINGULAR)ot=HORRIBLE;
	sigquit=0;
	signal(SIGFPE,(void(*)())fpquit);
	count=0;
	while(step>TINY) {
		if(DEBUG)fprintf(stderr,"ot= %.14f\n",ot),fflush(stderr);
		if(sigquit)break;
		if(++count>LIMIT)break;
		if(qf=quit()) {
			if(*qf==0)break;
			f=fopen(qf,"w");
			if(f) {
				ALL(k)fprintf(f,"%.12f\n",a[k]);
				fclose(f);
				if(DEBUG)fprintf(stderr,"wrote=%s\n",qf);
			}
		}
		(*trace)(a,m,n,t);
		ALL(k)th[k]=t[k];
halfstep:
		for(k=0; k<n; k++) {
			aaa=a+k*m;
			ggg=t+k*m;
			if(nconstr)REGRAD();
#include "./regrad.h"
			if(nconstr)REGRAD();
		}
ohalfstep:
		d=0;
		ALL(k)d+=t[k]*t[k];
		d=sqrt(d/n);
		if(d==0)break;
		d=step/d;
		ALL(k)t[k]*=d;
		ALL(k)pat[k]+=t[k];
		ALL(k)aa[k]=pat[k]+a[k];
		for(k=0; k<n; k++) {
			aaa=aa+k*m;
#include "./renorm.h"
			if(nconstr)renorm();
		}
		d=(*trace)(aa,m,n,0);
		if(d<=SINGULAR)d=HORRIBLE;
		if(d>=ot) {
			if(DEBUG)fprintf(stderr,"d>=ot %f %f\n",d,ot);
			ALL(k)pat[k]=t[k];
			ALL(k)aa[k]=a[k]+pat[k];
			for(k=0; k<n; k++) {
				aaa=aa+k*m;
#include "./renorm.h"
				if(nconstr)renorm();
			}
			d=(*trace)(aa,m,n,0);
			if(d<=SINGULAR)d=HORRIBLE;
			if(d>=ot) {
				if(DEBUG)fprintf(stderr,"half step %f\n",step/2),fflush(stderr);
				ALL(k)pat[k]=0;
				step/=2;
				if(step<=TINY)break;
				ALL(k)t[k]=th[k];
				goto halfstep;
			}
			else ALL(k)a[k]=aa[k];
		}
 
  		else {
  			step*=1.04;
  			if(step>STEP)step=STEP;
  			ALL(k)a[k]=aa[k];
  		}


		ot=d;
	}
	free(out);
	free(constr);
	free(pat);
	if(DEBUG&&m<=n)fprintf(stderr,"wilde returns %f\n",ot);
	if(botchflag)ot= -2;
	if(ot<=SINGULAR)ot= -1;
	return ot;
}
#ifdef CRAY
#define NEGTOL (-1e-12)
#else
#define NEGTOL (-1e-14)
#endif
#define RNEGTOL (-100*NEGTOL)
static int nneg,npick,nconst;
renorm()
{
	int i,j,kk;
	double d;
rerenorm:
	kk=nconstr*m; for(i=0; i<kk; i++)constr[i]=0;
	nconst= -1;
	if(NORMDEBUG) {
		fprintf(stderr,"point %d",k);
		for(i=0; i<m; i++)fprintf(stderr,"%15.11f",A(i));
		fprintf(stderr,"\n");
	}
#undef CONSTRAINT
#undef GRADIENT
#define CONSTRAINT(v) cv[++nconst]= v
#define GRADIENT(v,i) constr[nconst*m+(i)]= v
#include "./constraint.h"
	nconst++;
	for(i=nneg=0; i<nconst; i++) {
		if(cv[i]<NEGTOL) {
			nneg++;
			mark[i]=1;
		}
		else mark[i]=0;
		if(NORMDEBUG) {
			fprintf(stderr,"%2d %15.11f %s",i,cv[i],
				mark[i]?"*":" ");
			for(j=0; j<m; j++)fprintf(stderr,"%7.3f",
				constr[i*m+j]);
			fprintf(stderr,"\n");
		}
	}
	if(nneg==0)return Void;
loop:
	for(i=0; i<nconst; i++) {
		if(mark[i]==0)continue;
		for(j=i; j<nconst; j++) {
			if(mark[j]==0)continue;
			d=0;
			for(kk=0; kk<m; kk++)d+=constr[i*m+kk]*constr[j*m+kk];
			dots[i*nconst+j]=d;
		}
	}
	for(npick=1; npick<=nneg; npick++) {
		if(pick(0,0,nneg))goto checknorm;
	}
	j=nneg;
	for(i=0; i<nconstr; i++) {
		if(gg[i]<NEGTOL&&mark[i]==0) {
			nneg++;
			mark[i]=1;
		}
	}
	if(nneg>j)goto loop;
	for(i=0; i<nconstr; i++) {
		if(mark[i]==0) {
			nneg++;
			mark[i]=1;
		}
	}
	if(NORMDEBUG||DEBUG)fprintf(stderr,"ADDED POSITIVE %d to nneg\n",nneg-j);
	if(nneg>j)goto loop;
	fprintf(stderr,"can't satisfy constraints!\n");
/*
	fprintf(stderr,"point index %d\n",k);
	for(i=0; i<m; i++)fprintf(stderr,"\t%18.12f\n",A(i));
	fprintf(stderr,"constraints and gradients:\n");
	for(i=0; i<nconstr; i++) {
		fprintf(stderr,"%d value %.18f\n",i,cv[i]);
		for(j=0; j<m; j++) {
			fprintf(stderr,"\t%18.12f\n",constr[i*m+j]);
		}
	}
	fprintf(stderr,"panic exit\n");
	exit(1);
*/
	botchflag=1;
	sigquit=1;
	return Void;

checknorm: /* may have violated the renorm.h constraints */
	for(i=0; i<m; i++)acopy[i]=A(i);
#include "./renorm.h"
	for(i=0; i<m; i++) {
		d=acopy[i]-A(i);
		if(d>RNEGTOL||d<-RNEGTOL)break;
	}
	if(i<m) {
		goto rerenorm;
	}
	return Void;
}
pick(start,nout,nnegleft)
{
	int i,j,ii,jj,kk;
	int npicko;
	double d;
	if(nout<npick) {
		if(npick-nout>nnegleft)return 0;
		for(i=start; i<nconst; i++) {
			if(mark[i]==0)continue;
			out[nout]=i;
			if(pick(i+1,nout+1,nnegleft-1))return 1;
		}
		return 0;
	}
	npicko=npick+1;
	for(ii=0; ii<npick; ii++) {
		i=out[ii];
		for(jj=ii; jj<npick; jj++) {
			j=out[jj];
			gg[ii*npicko+jj]=gg[jj*npicko+ii]=dots[i*nconst+j];
		}
		gg[ii*npicko+npick]= -cv[i];
	}
	solve(gg,npick,npicko);
	for(kk=0; kk<m; kk++) {
		d=0;
		for(ii=0; ii<npick; ii++) {
			i=out[ii];
			d+=gg[ii*npicko+npick]*constr[i*m+kk];
		}
		test[kk]=d+aaa[kk];
	}
	kk= -1;
#undef A
#undef CONSTRAINT
#undef GRADIENT
#define A(i) test[i]
#define CONSTRAINT(v) gg[++kk]= v
#define GRADIENT(v,i)
#include "./constraint.h"
	for(i=0; i<=kk; i++)if(gg[i]<NEGTOL)return 0;
	for(i=0; i<m; i++)aaa[i]=test[i];
	if(NORMDEBUG) {
		fprintf(stderr,"chose");
		for(i=0; i<nout; i++)fprintf(stderr," %d",out[i]);
		fprintf(stderr,"\n");
		for(i=0; i<nconst; i++) {
			fprintf(stderr,"%2d %15.11f\n",i,gg[i]);
		}
		fprintf(stderr,"fixed %d",k);
		for(i=0; i<m; i++)fprintf(stderr,"%15.11f",aaa[i]);
		fprintf(stderr,"\n");
	}
	return 1;
}
#undef A
#define A(i) aaa[i]
oldregrad()
{
	int i;
	double d,*aaasave,gnorm;
	gnorm=0; for(i=0; i<m; i++)gnorm+=G(i)*G(i);
	gnorm=sqrt(gnorm);
	if(gnorm<1e-10)gnorm=1e-10;
	for(i=0; i<m; i++)gcopy[i]=A(i)+DIST*G(i)/gnorm;
	aaasave=aaa; aaa=gcopy;
	renorm();
	aaa=aaasave;
	for(i=0; i<m; i++)gcopy[i]-=A(i);
	d=0; for(i=0; i<m; i++)d+=gcopy[i]*gcopy[i];
	d=sqrt(d);
	if(d<=1e-10)d=1e-10;
	for(i=0; i<m; i++)gcopy[i]/=d;
	d=0; for(i=0; i<m; i++)d+=gcopy[i]*G(i);
	for(i=0; i<m; i++)G(i)-=gcopy[i]*d;
	gnorm=0; for(i=0; i<m; i++)gnorm+=G(i)*G(i);
	gnorm=sqrt(gnorm);
	if(gnorm<1e-10)gnorm=1e-10;
	for(i=0; i<m; i++)G(i)/=gnorm;
	if(gnorm>FRACTION*d)gnorm=FRACTION*d;
	for(i=0; i<m; i++)G(i)=d*gcopy[i]+gnorm*G(i);
}
#define VIOLATE (1e-1)
#define SMALLNUM (1e-10)
newregrad()
{
	int i,j,z,nconst;
	double d,scale,e;
	double *aaasave;
#undef CONSTRAINT
#undef GRADIENT
#define CONSTRAINT(v) cv[++nconst]= v
#define GRADIENT(v,i) constr[nconst*m+(i)]= v
	nconst= -1;
	z=m*nconstr; for(i=0; i<z; i++)constr[i]=0;
#include "./constraint.h"
	nconst++;
	d=0;
	for(i=0; i<m; i++)d+=G(i)*G(i);
	d=sqrt(d);
	if(d<SMALLNUM)d=SMALLNUM;
	for(i=0; i<m; i++)gcopy[i]=G(i)/d;
	scale=d;
	for(i=0; i<nconst; i++)if(cv[i]<0)cv[i]=0;
	for(i=z=0; i<nconst; i++) {
		d=0; for(j=0; j<m; j++)d+=constr[i*m+j]*constr[i*m+j];
		d=sqrt(d);
		if(d<SMALLNUM)d=SMALLNUM;
		for(j=0; j<m; j++)constr[i*m+j]/=d;
		cv[i]/=d;
		d=0;
		for(j=0; j<m; j++)d+=constr[i*m+j]*gcopy[j];
		dist[i]=DIST;
		if(d>= -SMALLNUM)continue;
		dist[i]= -cv[i]/d;
		if(dist[i]<DIST) {
			z++;
		}
	}
	if(z==0)return Void;
	d=dist[0];
	for(i=1; i<nconst; i++)if(dist[i]<d)d=dist[i];
	for(i=0; i<m; i++)testx[i]=aaa[i]+d*gcopy[i];
	d=DIST;
	for(i=0; i<m; i++)testy[i]=aaa[i]+d*gcopy[i];
	aaasave=aaa; aaa=testy; renorm(); aaa=aaasave;
	for(i=0; i<m; i++)testy[i]-=testx[i];
	d=0;
	for(i=0; i<m; i++)d+=testy[i]*testy[i];
	d=sqrt(d); if(d<SMALLNUM)d=SMALLNUM;
	for(i=0; i<m; i++)testy[i]/=d;
	d=0;
	for(i=0; i<m; i++)d+=testy[i]*G(i);
	for(i=0; i<m; i++)testx[i]=testy[i]*d;
	for(i=0; i<m; i++)testy[i]=G(i)-testx[i];
	d=0; for(i=0; i<m; i++)d+=testx[i]*testx[i];
	e=0; for(i=0; i<m; i++)e+=testy[i]*testy[i];
	d=sqrt(d);
	e=sqrt(e);
	if(e<SMALLNUM)e=SMALLNUM;
	for(i=0; i<m; i++)testy[i]/=e;
	if(e>d*VIOLATE)e=d*VIOLATE;
	for(i=0; i<m; i++)G(i)=testx[i]+e*testy[i];
}
