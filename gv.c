#define CHOOSE 1
#define STDW 10
#define STDH 10
#define SYSMOD 4095
#define INTEGRATE 0
#define STDOUT stderr
#define RSINGULAR 100
#define MODLARGE (1e10)
#define SINGULAR (-1e35)
#define CLN(v) ((v)<=SINGULAR?-1:(v))
extern double TINY;
extern double sumpower;
extern int moviecount;
extern int quittime;
extern int limit;
double check(),fix(),lib(),readcode();
double dtrace(),udtrace();
double ctrace(),uctrace(),etrace(),uetrace(),ftrace(),uftrace();
double packdist(),pack(),potential(),upotential();
double btrace(),ubtrace(),atrace(),uatrace(),jtrace(),ujtrace();
double wilde(),uwilde();
double xcd1(),xcd2(),xcd3(),vcd(),cn1(),cn2(),cn3(),xcd4();
double trace(),utrace();
char *program="v";
double (*opt)(),(*uopt)();
char *opttype="I";
#define NSLIB 100
char *slib[NSLIB];
extern int quitflag;
#include <stdio.h>
FILE *popen();
#include <signal.h>
#include <ctype.h>
#include "./math.h"
#include "./interp.h"
#define m NPR

#define VOID char
#include "./parse.c"

double unif()
{
	static int i,j;
	j+=rand();
	i^=rand()*105; j=(j*99991+93)&32767; return ((((i>>15)^j)&32767)+1)/32769.0;
}


better(v1,v2)
double v1,v2;
{
	if(v1<=0)return 0;
	if(v2<=0||v1<v2)return 1;
	return 0;
}

#define RANDOMD 1
double randomd(good,a,n)
double *a;
{
	int i,j,k;
	static int ng;
	int err=0;
	double vvv;
	if(ng)return -1;
errloop:
	for(k=0; k<n; k++) {
		j=0;
loop:
		if((j&SYSMOD)==0&&(quit(),quitflag))return -1;
		if(j++>100000) {
			fprintf(STDOUT,"can't satisfy constraints after %d iterations in randomd\n",j);
			ng=1;
			return -1;
		}

#undef A
#define A(i) a[k*m+(i)]
#include "./random.h"
#undef CONSTRAINT
#undef GRADIENT
#define CONSTRAINT(v) if((v)<0)goto loop
#define GRADIENT(a,b)
#include "./constraint.h"

	}
	if(good==0)return -1;
	vvv=(*opt)(a,m,n,0);
	if(vvv<=0) {
		if(++err<RSINGULAR)goto errloop;
		fprintf(STDOUT,"can't find nonsingular random start after %d iterations\n",err);
		return vvv;
	}
	return vvv;
}

#undef RANDOMD
#define RANDOMD 0
double randomj(good,a,n)
double *a;
{
	int i,j,k;
	static int ng;
	int err=0;
	double vvv;
	if(ng)return -1;
errloop:
	for(k=0; k<n; k++) {
		j=0;
loop:
		if((j&SYSMOD)==0&&(quit(),quitflag))return -1;
		if(j++>100000) {
			fprintf(STDOUT,"can't satisfy constraints after %d iterations in randomj\n",j);
			ng=1;
			return -1;
		}

#undef A
#define A(i) a[k*m+(i)]
#include "./random.h"
#undef CONSTRAINT
#undef GRADIENT
#define CONSTRAINT(v) if((v)<0)goto loop
#define GRADIENT(a,b)
#include "./constraint.h"

	}
	if(good==0)return -1;
	vvv=(*opt)(a,m,n,0);
	if(vvv<=0) {
		if(unif()<.5) {
#undef A
#define A(i) a[i]
#include "./random.h"
		}
		if(++err<RSINGULAR)goto errloop;
		return randomd(good,a,n);
	}
	return vvv;
}

double randomc(good,a,n)
double *a;
{
	int i,j,k;
	double vvv;
	int err=0;
	static int ng;
	if(ng)return -1;
errloop:
	for(k=0; k<n; k++) {
		j=0;
loop:
		if((j&SYSMOD)==0&&(quit(),quitflag))return -1;
		if(j++>100000) {
			fprintf(STDOUT,"can't satisfy constraints after %d iterations in randomc\n",j);
			ng=1;
			return -1;
		}

#undef A
#define A(i) a[k*m+(i)]
#include "./urandom.h"
#undef CONSTRAINT
#undef GRADIENT
#define CONSTRAINT(v) if((v)<0)goto loop
#define GRADIENT(a,b)
#include "./uconstraint.h"

	}
	if(good==0)return -1;
	vvv=(*opt)(a,m,n,0);
	if(vvv<=0) {
		if(++err<RSINGULAR)goto errloop;
		fprintf(STDOUT,"can't find nonsingular random start after %d iterations\n",err);
	}
	return vvv;
}

void fperror() {
	signal(SIGFPE,(void(*)())fperror);
}

int *row,*col,*coldone;
permrowcol(n)
{
	int i,j,k;
	if(row==0) {
		row=(int*)qmalloc((2*m+n)*sizeof*row);
		col=row+n;
		coldone=col+m;
		for(i=0; i<n; i++)row[i]=i;
		for(j=0; j<m; j++)col[j]=j;
	}
	for(i=USEUSED; i<n; i++) {
		j=rand()%(n-i);
		k=row[i]; row[i]=row[j+i]; row[j+i]=k;
	}
	for(j=0; j<m; j++) {
		i=rand()%(m-j);
		k=col[j]; col[j]=col[j+i]; col[j+i]=k;
	}
}

main(ac,av)
char *av[];
{
	double execute();
	FILE *f;
	int i,j,k,l;
	static int n,extra;
	double vvv,v2;
	double *a,*a2;
	char in[1024];
	struct t *t;
	char stderrb[BUFSIZ];
	setbuf(stderr,stderrb);
	if(0)signal(SIGFPE,(void(*)())fperror);
	chooseone();
	srand(time(0)+getpid()*99991);
	opt=trace;
	uopt=utrace;
	while(ac>2&&*av[1]=='-') {
		if(strcmp(av[1],"-program")==0) {
			program=av[2];
		}
		else if(strcmp(av[1],"-tiny")==0) {
			TINY=atof(av[2]);
		}
		else if(strcmp(av[1],"-runs")==0) {
			n=atof(av[2]);
		}
		else if(strcmp(av[1],"-extra")==0) {
			extra=atof(av[2]);
		}
		else if(strcmp(av[1],"-lib")==0) {
			for(i=0; i<NSLIB&&slib[i]; i++);
			if(i>=NSLIB-1) {
				fprintf(STDOUT,"too many -lib's\n");
				EXIT(1);
			}
			slib[i]=av[2];
		}
		else if(strcmp(av[1],"-time")==0) {
			quittime=time(0)+atoi(av[2]);
		}
		else if(strcmp(av[1],"-steps")==0) {
			limit=atoi(av[2]);
		}
		else if(strcmp(av[1],"-type")==0) {
			if(av[2][0]=='D'||av[2][0]=='d') {
				opt=dtrace;
				uopt=udtrace;
				opttype="D";
			}
			else if(av[2][0]=='I'||av[2][0]=='i') {
				opt=trace;
				uopt=utrace;
				opttype="I";
			}
			else if (av[2][0]=='A'||av[2][0]=='a') {
				opt=atrace;
				uopt=uatrace;
				opttype="A";
			}
			else if (av[2][0]=='P'||av[2][0]=='p') {
				opt=packdist;
				uopt=packdist;
				opttype="P";
			}
			else if(av[2][0]=='C'||av[2][0]=='c') {
				opt=ctrace;
				uopt=uctrace;
				opttype="C";
			}
			else if(av[2][0]=='B'||av[2][0]=='b') {
				opt=btrace;
				uopt=ubtrace;
				opttype="B";
			}
			else if (av[2][0]=='J'||av[2][0]=='j') {
				opt=jtrace;
				uopt=ujtrace;
				opttype="J";
			}
			else if(av[2][0]=='E'||av[2][0]=='e') {
				opt=etrace;
				uopt=uetrace;
				opttype="E";
			}
			else if(av[2][0]=='F'||av[2][0]=='f') {
				opt=ftrace;
				uopt=uftrace;
				opttype="F";
			}
			else {
				fprintf(STDOUT,"can't understand %s %s\n",av[1],av[2]);
				EXIT(1);
			}
		}
		else if(strcmp(av[1],"-movie")==0) {
			moviecount=atoi(av[2]);
		}
		else {
			fprintf(STDOUT,"can't understand option %s\n",av[1]);
			EXIT(1);
		}
		ac-=2; av+=2;
	}
	fprintf(STDOUT,"type=%s\n",opttype);
	fprintf(STDOUT,"pid= %d\n",getpid());
	if(ac>1) {
		f=fopen(av[1],"r");
		if(f==0) {
			fprintf(STDOUT,"vtrace can't open %s\n",av[1]);
			EXIT(1);
		}
		for(k=0;fgets(in,sizeof in,f); k++);
		i=k%m; k/=m;
		if(i!=0) {
			fprintf(STDOUT,"%d lines in %s not multiple of %d\n",
				i,av[1],m);
			EXIT(1);
		}
		n=k;
		a=(double*)qmalloc(n*m*sizeof*a);
		fclose(f);
		f=fopen(av[1],"r");
		if(f==0) {
			fprintf(STDOUT,"vtrace can't reopen %s\n",av[1]);
			EXIT(1);
		}
		for(k=0; k<n; k++) {
			for(i=0; i<m&&fgets(in,sizeof in,f); i++) {
				a[k*m+i]=atof(in);
			}
		}
		if(i!=m||k!=n||fgets(in,sizeof in,f)) {
			fprintf(STDOUT,"vtrace i=%d k=%d %s sync error\n",
				i,k,av[1]);
			EXIT(1);
		}
		fclose(f);
		vvv=(*opt)(a,m,n,0);
	}
	else {
		if(n==0)n=NFUNCTIONS;
		if(extra)n+=extra;
		vvv= -1;
		a=(double*)qmalloc(n*m*sizeof*a);
		for(i=0; i<n*m; i++)a[i]=0;
	}
	a2=(double*)qmalloc(n*m*sizeof*a2);
	buf=program;
	t=arex();
	if(t==0) {
		diagnose("can't parse",program);
	}
	v2=execute(t,n,a,vvv,a2);
	copy(a,a2,n*m);
	vvv=v2;
	if(vvv>0) {
		char txt[1024];
		char fmt[32];
		i= -(log(TINY+1e-22)/log(10.)+.5);
		if(i<7)i=7; else if(i>20)i=20;
		sprintf(fmt,"%%.%df",i);
		for(k=0; k<n; k++) {
			for(i=0; i<m; i++) {
				sprintf(txt,fmt,a[k*m+i]);
				j=strlen(txt);
				while(--j>=0&&txt[j]=='0')txt[j]=0;
				if(txt[j]=='.')txt[j]=0;
				if(strncmp(txt,"-0.",3)==0)
					printf("-%s\n",txt+2);
				else if(strncmp(txt,"0.",2)==0)
					printf("%s\n",txt+1);
				else if(strcmp(txt,"-0")==0)
					printf("0\n");
				else printf("%s\n",txt);
			}
		}
	}
	EXIT(0);
}

double improved(a,va,b,vb,n)
double *a,va,*b,vb;
{
	if(better(vb,va)) {
		copy(a,b,n*m);
		return vb;
	}
	return va;
}

copy(a,b,n)
double *a,*b;
{
	while(--n>=0)*a++ = *b++;
}

double powerize(aout,k,n,funct,tag,xwilde)
double *aout,(*funct)(),(*xwilde)();
char *tag;
{
	int i;
	double vnew,vvvout;
	double p1,p2;
	char xtag[4];
	double ipower;
	xtag[0]=tag[0]; xtag[1]=tag[1]; xtag[2]=0;
	if(xtag[1]!='c')xtag[1]=0;
	popt(tag,tag[strlen(xtag)-1],&p1,&p2);
	if(p2==0)p2=p1;
	vvvout=1e34;
	if(p1==0) {
		if(unif()>.5)ipower=5.*(1<<(int)(unif()*10));
		else ipower=20;
	}
	for(i=0; !quitflag&&i<25; i++) {
		if(p1) {
			sumpower=p1*(1<<i);
			if(sumpower>p2)break;
		}
		else sumpower=ipower*(1<<i);
		fprintf(STDOUT,"h=%s%d\n",xtag,(int)sumpower); fflush(STDOUT);
		vnew=(*xwilde)(aout,k,n,funct);
		sumpower=0;
		vnew=(*funct)(aout,k,n,0);
		fprintf(STDOUT,"ot= %.14f\n",CLN(vnew));
		if(vnew>=vvvout||vnew<=0)break;
		vvvout=vnew;
	}
	return vvvout;
}

#define NZ(x)  ((x)>SMALL||(x)<-SMALL)
#define SMALL (1e-10)
int *cchosen,*chosen,nchosen;
chooseone()
{
	int i,j;
	double sum;
	for(i=0; pcon[i]; i++) {
		sum=2;
		for(j=0; j<m; j++) {
			if(!NZ(pcon[i][j]))continue;
			sum+=pcon[i][j];
			if(NZ(pcon[i][j]+1)||ndiscrete[j]!=2)break;
		}
		if(j<m)continue;
		if(NZ(sum-pcon[i][m]))continue;
		if(!chosen)chosen=(int*)qmalloc(m*sizeof*chosen);
		else chosen=(int*)realloc(chosen,m*(nchosen+1)*sizeof*chosen);
		if(!cchosen) {
			cchosen=(int*)qmalloc(m*sizeof*cchosen);
			for(j=0; j<m; j++)cchosen[i]=0;
		}
		for(j=0; j<m; j++) {
			if(NZ(pcon[i][j])) {
				chosen[nchosen*m+j]=1;
				cchosen[j]|=1;
			}
			else chosen[nchosen*m+j]=0;
		}
		nchosen++;
	}
}

struct state {
	int state;
	int type;
	int slib;
	FILE *index;
};
double execute(t,n,ain,vvvin,aout)
double *ain,*aout,vvvin;
struct t *t;
{
	int i,j,k;
	struct state state;
	double vvvout,vvvx,deep;
	double *x,*y;
	if(quit(),quitflag)return -1;
	x=(double*)qmalloc(n*m*sizeof*x);
	vvvout= -1;
	switch(t->op) {
	case EXPOP:
		state.type=0;
		y=(double*)qmalloc(n*m*sizeof*y);
		copy(y,ain,n*m);
		while(quitcond(&state,t->right,y,n)) {
			for(i=0; i<n*m; i++)if(ain[i]!=y[i])break;
			if(i<n*m)vvvx=(*opt)(y,m,n,0);
			else vvvx=vvvin;
			vvvx=execute(t->left,n,y,vvvx,x);
			vvvout=improved(aout,vvvout,x,vvvx,n);
		}
		break;
	case NUMBER:
		if(atof(t->val)!=1)diagnose("expect unity",t->val);
		copy(aout,ain,n*m);
		vvvout=vvvin;
		break;
	case ADDOP:
		vvvout=execute(t->left,n,ain,vvvin,aout);
		vvvx=execute(t->right,n,ain,vvvin,x);
		vvvout=improved(aout,vvvout,x,vvvx,n);
		break;
	case MULOP:
		vvvx=execute(t->left,n,ain,vvvin,x);
		vvvout=execute(t->right,n,x,vvvx,aout);
		break;
	case VARIABLE:
		if(strcmp(t->val,"v")==0) { /* simple vtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			fprintf(STDOUT,"h=v\n"); fflush(STDOUT);
			vvvout=wilde(aout,m,n,trace);
			if(opt!=trace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strcmp(t->val,"vc")==0) { /* vtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			fprintf(STDOUT,"h=vc\n"); fflush(STDOUT);
			vvvout=uwilde(aout,m,n,utrace);
			if(uopt!=utrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strcmp(t->val,"r")==0) { /* random discrete */
			fprintf(STDOUT,"h=r\n"); fflush(STDOUT);
			vvvout=randomd(1,aout,n);
			fprintf(STDOUT,"ot=%.2f\n",CLN(vvvout));
			break;
		}
		if(strcmp(t->val,"rj")==0) { /* random discrete counted out */
			fprintf(STDOUT,"h=rj\n"); fflush(STDOUT);
			vvvout=randomj(1,aout,n);
			fprintf(STDOUT,"ot=%.2f\n",CLN(vvvout));
			break;
		}
		if(strcmp(t->val,"rc")==0) { /* random continuous */
			fprintf(STDOUT,"h=rc\n"); fflush(STDOUT);
			vvvout=randomc(1,aout,n);
			fprintf(STDOUT,"ot=%.2f\n",CLN(vvvout));
			break;
		}
		if(strcmp(t->val,"xcd1")==0) { /* pick closest discrete */
			fprintf(STDOUT,"h=xcd1\n"); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=xcd1(aout,n,opt);
			break;
		}
		if(strcmp(t->val,"xcd2")==0) { /* greedy choice discrete */
			fprintf(STDOUT,"h=xcd2\n"); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=xcd2(aout,n,opt);
			break;
		}
		if(strcmp(t->val,"xcd3")==0) { /* greedy nearest 2 discrete */
			fprintf(STDOUT,"h=xcd3\n"); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=xcd3(aout,n,opt);
			break;
		}
		if(strncmp(t->val,"xcd4",4)==0) { /* anneal xcd4.04,10,.1  temperature=.04 10 iterations fade .1 total */
			double temperature,fade;
			int iter;
			fprintf(STDOUT,"h=xcd4\n"); fflush(STDOUT);
			if(!(temperature=atof(t->val+4)))temperature=.04;
			for(i=4; t->val[i]&&t->val[i]!=','; i++);
			if(!t->val[i]||!(iter=atoi(t->val+i+1)))iter=1;
			if(t->val[i]==',') {
				for(i++; t->val[i]&&t->val[i]!=','; i++);
				if(!t->val[i]||!(fade=atof(t->val+i+1)))fade=.1;
			} else fade=.1;
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=xcd4(aout,n,opt,temperature,iter,fade);
			break;
		}
		if(strncmp(t->val,"vcd",3)==0) { /* add n*.01 cos wobble to vc at discretes */
			fprintf(STDOUT,"h=%s\n",t->val); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			deep=atof(t->val+3)/100.;
			vvvout=vcd(aout,n,uopt,deep);
			break;
		}
		if(strcmp(t->val,"cn1")==0) { /* constraints */
			fprintf(STDOUT,"h=cn1\n"); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=cn1(aout,m,n);
			break;
		}
		if(strcmp(t->val,"cn2")==0) { /* closest to corrected */
			fprintf(STDOUT,"h=cn2\n"); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=cn2(aout,m,n);
			break;
		}
		if(strcmp(t->val,"cn3")==0) { /* greedy closest to corrected */
			fprintf(STDOUT,"h=cn3\n"); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=cn3(aout,m,n);
			break;
		}
		if(strcmp(t->val,"check")==0) { /* check discr, sphere, constr */
			fprintf(STDOUT,"h=check\n"); fflush(STDOUT);
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=check(aout,n,opt);
			if(vvvout>0)fprintf(STDOUT,"ot=%.18f\n",CLN(vvvout));
			break;
		}
		if(strcmp(t->val,"lib")==0) { /* best of checked lib */
			fprintf(STDOUT,"h=lib\n"); fflush(STDOUT);
			vvvout=lib(aout,n);
			break;
		}
		if(strcmp(t->val,"d")==0) { /* simple dvtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			fprintf(STDOUT,"h=d\n"); fflush(STDOUT);
			vvvout=wilde(aout,m,n,dtrace);
			if(opt!=dtrace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strcmp(t->val,"dc")==0) { /* dvtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			fprintf(STDOUT,"h=dc\n"); fflush(STDOUT);
			vvvout=uwilde(aout,m,n,udtrace);
			if(uopt!=udtrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strcmp(t->val,"a")==0) { /* simple avtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			fprintf(STDOUT,"h=a\n"); fflush(STDOUT);
			vvvout=wilde(aout,m,n,atrace);
			if(opt!=atrace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strcmp(t->val,"ac")==0) { /* avtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			fprintf(STDOUT,"h=ac\n"); fflush(STDOUT);
			vvvout=uwilde(aout,m,n,uatrace);
			if(uopt!=uatrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"bc",2)==0) { /* bvtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,ubtrace,t->val,uwilde);
			if(uopt!=ubtrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"b",1)==0) { /* simple bvtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,btrace,t->val,wilde);
			if(opt!=btrace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"ec",2)==0) { /* evtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,uetrace,t->val,uwilde);
			if(uopt!=uetrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"e",1)==0) { /* simple evtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,etrace,t->val,wilde);
			if(opt!=etrace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"fc",2)==0) { /* fvtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,uftrace,t->val,uwilde);
			if(uopt!=uftrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"f",1)==0) { /* simple fvtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,ftrace,t->val,wilde);
			if(opt!=ftrace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"cc",2)==0) { /* cvtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,uctrace,t->val,uwilde);
			if(uopt!=uctrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"c",1)==0) { /* simple cvtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,ctrace,t->val,wilde);
			if(opt!=ctrace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"jc",2)==0) { /* jvtrace continuous variables */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,ujtrace,t->val,uwilde);
			if(uopt!=ujtrace) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(strncmp(t->val,"j",1)==0) { /* simple jvtrace inactive discretes */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			vvvout=powerize(aout,m,n,jtrace,t->val,wilde);
			if(opt!=jtrace) {
				vvvout=(*opt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		if(*t->val=='p'||*t->val=='P') { /* packing p, pc, p.5,.999999  etc. */
			vvvout=vvvin;
			if(vvvout<=0)break;
			copy(aout,ain,n*m);
			fprintf(STDOUT,"h=%s\n",t->val); fflush(STDOUT);
			vvvout=pack(aout,m,n,t->val);
			if(opt!=packdist) {
				vvvout=(*uopt)(aout,m,n,0);
				fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
			}
			break;
		}
		diagnose("bad function",t->val);
	default:
		diagnose("bad operator","");
	}
	free(x);
	if(vvvout<=0)fprintf(STDOUT,"ot=%.6f\n",CLN(vvvout));
	fflush(STDOUT);
	return vvvout;
}

double xcd1(a,n,trace)
double *a,(*trace)();
{
	int i,j,k;
	double vvv;
	if(ANYDISCRETE==0) {
		vvv=(*trace)(a,m,n,0);
		fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
		return vvv;
	}
	for(k=USEUSED; k<n; k++) {
		for(i=0; i<m; i++) {
			if(ndiscrete[i]==0)continue;
			for(j=1; j<ndiscrete[i]-1; j++) {
				if(discrete[i][j]>=a[k*m+i])break;
			}
			if(discrete[i][j]-a[k*m+i]>a[k*m+i]-discrete[i][j-1])
				j--;
			a[k*m+i]=discrete[i][j];
		}
	}
	vvv=(*trace)(a,m,n,0);
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	return vvv;
}

double xcd2(a,n,trace)
double *a,(*trace)();
{
	int i,j,k,l;
	int ii,kk;
	double vvv,v;
	if(ANYDISCRETE==0) {
		vvv=(*trace)(a,m,n,0);
		fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
		return vvv;
	}
	permrowcol(n);
	for(kk=USEUSED; kk<n; kk++) {
		k=row[kk];
		for(i=0; i<m; i++)coldone[i]=0;
		for(ii=0; ii<m; ii++) {
			i=col[ii];
			if(ndiscrete[i]==0)continue;
			if(CHOOSE&&nchosen&&cchosen[i]) {
				int l,lbest;
				if(coldone[i])continue;
				for(j=0; j<nchosen; j++)if(chosen[j*m+i])break;
				for(l=0; l<m; l++)if(chosen[j*m+l]) {
					a[k*m+l]= -1;
					coldone[l]=1;
				}
				v=(*trace)(a,m,n,0);
				lbest= -1;
				for(l=0; l<m; l++)if(chosen[j*m+l]) {
					a[k*m+l]=1;
					vvv=(*trace)(a,m,n,0);
					if(better(vvv,v)) {
						v=vvv;
						lbest=l;
					}
					a[k*m+l]= -1;
				}
				if(lbest>=0)a[k*m+lbest]=1;
				continue;
			}
			vvv= -1; l=0;
			for(j=0; j<ndiscrete[i]; j++) {
				a[k*m+i]=discrete[i][j];
				v=(*trace)(a,m,n,0);
				if(better(v,vvv)) {
					l=j;
					vvv=v;
				}
			}
			a[k*m+i]=discrete[i][l];
			fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
			fflush(STDOUT);
			if(quit(),quitflag) {
				vvv= -1;
				break;
			}
		}
	}
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	return vvv;
}

double xcd3(a,n,trace)
double *a,(*trace)();
{
	int i,j,k;
	int ii,kk;
	double vvv,v;
	if(ANYDISCRETE==0) {
		vvv=(*trace)(a,m,n,0);
		fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
		return vvv;
	}
	permrowcol(n);
	for(kk=USEUSED; kk<n; kk++) {
		k=row[kk];
		for(i=0; i<m; i++)coldone[i]=0;
		for(ii=0; ii<m; ii++) {
			i=col[ii];
			if(ndiscrete[i]==0)continue;
			if(CHOOSE&&nchosen&&cchosen[i]) {
				int l,lbest;
				if(coldone[i])continue;
				for(j=0; j<nchosen; j++)if(chosen[j*m+i])break;
				for(l=0; l<m; l++)if(chosen[j*m+l]) {
					a[k*m+l]= -1;
					coldone[l]=1;
				}
				v=(*trace)(a,m,n,0);
				lbest= -1;
				for(l=0; l<m; l++)if(chosen[j*m+l]) {
					a[k*m+l]=1;
					vvv=(*trace)(a,m,n,0);
					if(better(vvv,v)) {
						v=vvv;
						lbest=l;
					}
					a[k*m+l]= -1;
				}
				if(lbest>=0)a[k*m+lbest]=1;
				continue;
			}
			for(j=1; j<ndiscrete[i]-1; j++) {
				if(discrete[i][j]>=a[k*m+i])break;
			}
			a[k*m+i]=discrete[i][j]; vvv=(*trace)(a,m,n,0);
			a[k*m+i]=discrete[i][j-1]; v=(*trace)(a,m,n,0);
			if(better(vvv,v)) {
				a[k*m+i]=discrete[i][j];
				v=vvv;
			}
			fprintf(STDOUT,"ot=%.6f\n",CLN(v));
			fflush(STDOUT);
			if(quit(),quitflag) {
				return -1;
			}
		}
	}
	vvv=(*trace)(a,m,n,0);
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	return vvv;
}

static double (*tracefunct)(),*grad,depth;

double tracevcd(a,dim,n,grad)
double *a,*grad;
{
	double s,c,scale,vvv,tpi,arg;
	int i,j,k;
	vvv=(*tracefunct)(a,m,n,grad);
	tpi=atan(1.)*8;
	for(k=USEUSED; k<n; k++) {
		for(j=0; j<m; j++) {
			if(ndiscrete[j]==0)continue;
			for(i=1; i<ndiscrete[j]-1; i++) {
				if(discrete[j][i]>=a[k*m+j])break;
			}
			scale=tpi/(discrete[j][i]-discrete[j][i-1]);
			arg=(a[k*m+j]-discrete[j][i-1])*scale;
			c=cos(arg);
			vvv+=depth*(1-(1+c)*.5);
			if(grad) {
				s=sin(arg);
				grad[k*m+j]-=s*.25*depth*scale;
			}
		}
	}
	return vvv;
}

double vcd(a,n,tf,deep)
double *a,(*tf)(),deep;
{
	double vvv;
	depth=deep;
	tracefunct=tf;
	if(grad)free(grad);
	grad=(double*)qmalloc(m*n*sizeof*grad);
	uwilde(a,m,n,tracevcd);
	vvv=(*tf)(a,m,n,0);
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	return vvv;
}

FILE *art(s)
char *s;
{
	char cmd[100];
	if(s==0||*s==0)return 0;
	sprintf(cmd,"ar t %s",s);
	return popen(cmd,"r");
}

FILE *arp(s,mem)
char *s,*mem;
{
	char cmd[100];
	if(s==0||*s==0)return 0;
	sprintf(cmd,"ar p %s %s",s,mem);
	return popen(cmd,"r");
}

quitcond(state,t,a,n)
struct t *t;
struct state *state;
double *a;
{
	int i;
	double v;
	FILE *f;
	char in[900],cmd[1024];
	if(state->type==0) {
		if(t->op==UMINUS&&t->left->op==NUMBER) {
			state->type= -1;
			state->state=atof(t->left->val);
			if(state->state<=0)diagnose("bad time",t->left->val);
			state->state+=time(0);
			if(state->state<=0)diagnose("bad time",t->left->val);
		}
		else if(t->op==NUMBER) {
			state->type=1;
			state->state=atof(t->val);
		}
		else if(t->op==VARIABLE&&strcmp(t->val,"lib")==0) {
			state->slib=0;
			state->index=art(slib[state->slib]);
			state->type=2;
		}
		else diagnose("expect 'lib' or iteration count or -seconds","");
	}
	quit();
	if(quitflag)return 0;
	if(state->type== -1&&time(0)>=state->state)return 0;
	if(state->type==1&&state->state--<=0)return 0;
	if(state->type==2) {
		if(state->index==0)return 0;
loop:
		while(fgets(in,sizeof in,state->index)==0) {
			pclose(state->index);
			state->index=art(slib[++state->slib]);
			if(state->index==0)return 0;
		}
		if(*in)in[strlen(in)-1]=0;
		if(wrongpoints(in,n))goto loop;
		fprintf(STDOUT,"h=lib %s\n",in); fflush(STDOUT);
		f=arp(slib[state->slib],in);
		if(f==0)goto loop;
		v=readcode(a,n,f);
		pclose(f);
		if(v<=0)goto loop;
	}
	return 1;
}

EXIT(n) { fflush(STDOUT); exit(n); }
execequal(){}
diagnose(s1,s2)
char *s1,*s2;
{
	fprintf(STDOUT,"can't continue: %s %s\n",s1,s2);
	fprintf(STDOUT,"%s\n",program);
	EXIT(1);
}
nodef(){}
double varval() { return 0; }

double cn1(a,dim,n)
double *a;
{
	double s,vvv;
	s=TINY;
	TINY=1;
	vvv=wilde(a,dim,n,opt);
	TINY=s;
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	return vvv;
}

double cn2(a,dim,n)
double *a;
{
	double s,vvv,sum,dsq,d;
	int i,j,k,l,nn;
	double b[m],*c;
	int q[m];
	double (*r)();
	c=0;
	for(i=0,sum=1; i<m; i++)if(ndiscrete[i])sum*=ndiscrete[i];
	if(sum<n*32) {
		nn=sum;
		r=randomj;
	}
	else {
		nn=n*32;
		r=randomd;
	}
	s=TINY;
	TINY=1;
	for(i=0; i<m; i++) {
		q[i]=0;
		for(j=0; pcon[j]; j++)if(pcon[j][i])q[i]++;
	}
	for(k=USEUSED; k<n; k++) {
		for(j=0; pcon[j]; j++) {
			sum=pcon[j][m];
			for(i=0; i<m; i++)sum+=pcon[j][i]*a[k*m+i];
			if(sum<-1e-12)break;
		}
		if(pcon[j]==0)continue;
		for(i=0; i<m; i++)b[i]=a[k*m+i];
		uwilde(b,m,1,uopt);
		if(c==0) {
			c=(double*)qmalloc(nn*m*sizeof*c);
			(*r)(0,c,nn);
		}
		dsq=1e35;
		for(i=j=0; i<nn; i++) {
			sum=0; for(l=0; l<m; l++) {
				if(q[l]==0)continue;
				d=c[i*m+l]-b[l];
				sum+=d*d;
			}
			if(dsq>=sum) {
				dsq=sum;
				j=i;
			}
		}
		for(i=0; i<m; i++)if(q[i])a[k*m+i]=c[j*m+i];
		randomd(0,c+j*m,1);
	}
	if(c)free(c);
	vvv=(*opt)(a,m,n,0);
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	TINY=s;
	return vvv;
}

struct cs {
	double *c;
	double dsq;
};
#define CN3 10
double cn3(a,dim,n)
double *a;
{
	double s,vvv,sum,dsq,d;
	struct cs *cs;
	int i,j,k,l,nn,lb;
	double b[m],*c;
	int q[m];
	double (*r)();
	int cssort();
	int ibest;
	double best;
	c=0;
	for(i=0,sum=1; i<m; i++)if(ndiscrete[i])sum*=ndiscrete[i];
	if(sum<n*32) {
		nn=sum;
		r=randomj;
	}
	else {
		nn=n*32;
		r=randomd;
	}
	s=TINY;
	TINY=1;
	for(i=0; i<m; i++) {
		q[i]=0;
		for(j=0; pcon[j]; j++)if(pcon[j][i])q[i]++;
	}
	for(k=USEUSED; k<n; k++) {
		for(j=0; pcon[j]; j++) {
			sum=pcon[j][m];
			for(i=0; i<m; i++)sum+=pcon[j][i]*a[k*m+i];
			if(sum<-1e-12)break;
		}
		if(pcon[j]==0)continue;
		for(i=0; i<m; i++)b[i]=a[k*m+i];
		uwilde(b,m,1,uopt);
		if(c==0) {
			c=(double*)qmalloc(nn*m*sizeof*c);
			cs=(struct cs*)qmalloc(nn*sizeof*cs);
			(*r)(0,c,nn);
		}
		for(i=0; i<nn; i++)cs[i].c=c+i*m;
		for(i=0; i<nn; i++) {
			sum=0; for(l=0; l<m; l++) {
				if(q[l]==0)continue;
				d=c[i*m+l]-b[l];
				sum+=d*d;
			}
			cs[i].dsq=sum;
		}
		qsort(cs,nn,sizeof*cs,cssort);
		best= -1; ibest=0;
		for(j=l=0; l<nn&&j<CN3; l++) {
			for(lb=l-1; lb>=0&&cs[lb].dsq>cs[l].dsq-1e-5; lb--) {
				for(i=0; i<m; i++) {
					if(q[i]==0)continue;
					dsq=cs[l].c[i]-cs[lb].c[i];
					if(dsq*dsq>1e-10)break;
				}
				if(i==m)goto next;
			}
			j++;
			for(i=0; i<m; i++)if(q[i])a[k*m+i]=cs[l].c[i];
			vvv=(*opt)(a,m,n,0);
			if(better(vvv,best)) {
				ibest=l;
				best=vvv;
			}
next:;
		}
		for(i=0; i<m; i++)if(q[i])a[k*m+i]=cs[ibest].c[i];
		fprintf(STDOUT,"ot=%.6f\n",CLN(best));
		fflush(STDOUT);
		if(quit(),quitflag) {
			if(c) {
				free(c);
				free(cs);
			}
			return -1;
		}
	}
	if(c) {
		free(c);
		free(cs);
	}
	vvv=(*opt)(a,m,n,0);
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	TINY=s;
	return vvv;
}

cssort(a,b)
struct cs *a,*b;
{
	if(a->dsq<b->dsq)return -1;
	if(a->dsq>b->dsq)return 1;
	return 0;
}

double lib(a,n)
double *a;
{
	FILE *index,*codes;
	double readcode();
	double v;
	char in[1024];
	int l;
	double vvv;
	double *x;
	vvv= -1;
	x=(double*)qmalloc(n*m*sizeof*x);
	for(l=0; index=art(slib[l]); l++) {
		while(fgets(in,sizeof in,index)) {
			if(quit(),quitflag)break;
			if(*in)in[strlen(in)-1]=0;
			if(*in==0)continue;
			if(wrongpoints(in,n))continue;
			fprintf(STDOUT,"h=lib %s\n",in); fflush(STDOUT);
			codes=arp(slib[l],in);
			if(codes) {
				if((v=readcode(x,n,codes))>0) {
					v=check(x,n,opt);
					if(v>0)fprintf(STDOUT,"ot=%.15f\n",CLN(v));
					fflush(STDOUT);
					if(better(v,vvv)) {
						copy(a,x,n*m);
						vvv=v;
					}
				}
				pclose(codes);
			}
		}
		pclose(index);
	}
	free(x);
	return vvv;
}

double readcode(a,n,f)
double *a;
FILE *f;
{
	char in[1024];
	int i,j,k;
	for(k=0; k<n*m&&fgets(in,sizeof in,f); k++) {
		a[k]=atof(in);
	}
	if(k<n*m||fgets(in,sizeof in,f))return -1;
	return (*opt)(a,m,n,0);
}

double check(a,n,funct)
double *a;
double (*funct)();
{
	int i,j,k;
	double dsq,d;
	double *x;
	int *u,*v;
	u=(int*)qmalloc(USEUSED*sizeof*u);
	v=(int*)qmalloc(n*sizeof*v);
	x=(double*)qmalloc(USEUSED*m*n*sizeof*x);
	for(k=0; k<USEUSED; k++) {
		u[k]=0;

#undef A
#define A(i) x[k*m+i]
#include "./random.h"

	}

	for(k=0; k<n; k++)v[k]=0;
	for(j=0; j<USEUSED; j++) {
		for(k=0; k<n; k++) {
			if(v[k]==1)continue;
			dsq=0;
			for(i=0; i<m; i++) {
				d=a[k*m+i]-x[j*m+i];
				dsq+=d*d;
			}
			if(dsq<1e-12) {
				u[j]=1;
				v[k]=1;
				break;
			}
		}
	}
	for(j=0; j<USEUSED; j++) {
		if(u[j]!=1) {
			fprintf(STDOUT,"missing USE point index %d\n",j);
			goto ng;
		}
	}
	for(k=0; k<n; k++) {
		if(v[k])continue;
		for(i=0; i<m; i++) {
			if(ndiscrete[i]==0)continue;
			for(j=0; j<ndiscrete[i]; j++) {
				d=a[k*m+i]-discrete[i][j];
				if(d<1e-6&&d>-1e-6)break;
			}
			if(j==ndiscrete[i]) {
				fprintf(STDOUT,"index %d bad discrete %.6f\n",
					k,a[k*m+i]);
				goto ng;
			}
		}
	}
	for(k=0; k<n; k++) {
		if(v[k])continue;
		for(j=0; sph[j]; j++) {
			dsq=0;
			for(i=0; sph[j][i]>=0; i++) {
				d=a[k*m+sph[j][i]];
				dsq+=d*d;
			}
			if(dsq>1+1e-5) {
				fprintf(STDOUT,"index %d rsq=%.7f\n",
					k,dsq);
				goto ng;
			}
		}
	}
	for(k=0; k<n; k++) {
		if(v[k])continue;
		for(j=0; pcon[j]; j++) {
			d=pcon[j][m];
			for(i=0; i<m; i++)d+=a[k*m+i]*pcon[j][i];
			if(d<-1e-5) {
				fprintf(STDOUT,"index %d fails constraint\n",
					k);
				goto ng;
			}
		}
	}
	for(j=k=0; j<USEUSED; k++) {
		if(v[k]==0)continue;
		for(i=0; i<m; i++)x[i]=a[k*m+i];
		for(i=0; i<m; i++)a[k*m+i]=a[j*m+i];
		for(i=0; i<m; i++)a[j*m+i]=x[i];
		j++;
	}
	free(x); free(v); free(u);
	return (*funct)(a,m,n,0);
ng:
	free(x); free(v); free(u);
	return -1;
}

wrongpoints(s,n)
char *s;
{
	int i,j,k;
	int number[2];
	char *p,*q;
	for(k=0; k<2; k++) {
loop:
		while(*s&&*s!='.')s++;
		if(*s==0)break;
		for(p= ++s; isdigit(*p); p++);
		if(p==s)goto loop;
		number[k]=atoi(s);
		s=p;
		if(*p!='.')goto loop;
	}
	if(k==1&&n!=number[0])return 1;
	if(k==2&&(n!=number[1]||m!=number[0]))return 1;
	return 0;
}

double melior(lim,mm,n)
{
	double u;
	u=exp(log((double)n)/mm);
	u=2+(lim-2)*sqrt(10.)/u;
	if(u>lim)u=lim;
fprintf(stderr,"melior=%f\n",u);
	return u*unif();
}

double pack(a,mm,n,prog)
double *a;
char *prog;
{
	double sflag,sflag2,hflag,wflag,flimit,fflag;
	int pflag;
	int slimit;
	double scale;
	double vvv,frac1,frac2;
	extern double mindist,rzero,potwell,pothole,*tscale;
	char *p;
	double stdh,stdw;
	sflag=fflag=sflag2=hflag=wflag=0;
	pflag=0;
	if(prog[1]=='c')potscale(upotential,a,mm,n,&stdh,&stdw);
	else potscale(potential,a,mm,n,&stdh,&stdw);
	rzero=0;
	potential(a,mm,n,0);
	if(strcmp(prog,"p")==0) {
		prog="p0,.9999999";
	}
	else if(strcmp(prog,"P")==0) {
		prog="p.995,.9999999";
	}
	else if(strcmp(prog,"pc")==0) {
		prog="pc0,.9999999";
	}
	else if(strcmp(prog,"Pc")==0) {
		prog="pc.995,.9999999";
	}
	p=prog;
	if(*p=='p'||*p=='P')p++;
	if(*p=='c')p++;
	if(*p=='-'||*p=='.'||*p>='0'&&*p<='9')popt(p-1,p[-1],&frac1,&frac2);
	else frac1=0,frac2=.9999999;
	if(popt(p,'p',0,0))pflag=1;
	popt(p,'s',&sflag,&sflag2);
	rzero=mindist*frac1;
	slimit=limit;
	limit=5;
	if(pflag)limit=slimit;
	if(sflag)limit=sflag;
	flimit=limit;
	pothole=stdh;
	if(popt(p,'h',&hflag,0))pothole*=hflag;
	else if(pflag==0)pothole*=melior(STDH,mm,n);
	else pothole=0;
	if(popt(p,'w',&wflag,0))potwell=stdw*wflag;
	else if(pflag==0&&unif()>.5)potwell=stdw*melior(STDW,mm,n);
	else potwell=0;
	if(!popt(p,'f',&fflag,0))fflag=1;
fprintf(stderr,"p=%d frac1=%f frac2=%f potwell=%f pothole=%f limit=%d sflag2=%f\n",pflag,frac1,frac2,potwell,pothole,limit,sflag2);
	if(popt(p,'d',0,0)) {
		double dia1,dia2;
		double diameter();
		rzero=0;
		setbias(a,mm,n);
		dia1=diameter(a,mm,n);
		potwilde(prog,a,mm,n);
		dia2=diameter(a,mm,n);
		fprintf(stderr,"h=%s dia1 %f dia2 %f m %d n %d pothole %f potwell %f\n",prog,dia1,dia2,mm,n,pothole,potwell);
		return packdist(a,mm,n,0);
	}
	if(tscale)free(tscale);
	tscale=(double*)malloc(n*sizeof*tscale);
	if(tscale==0)fprintf(stderr,"can't malloc tscale\n"),exit(1);
	if(popt(p,'t',0,0)) {
		free(tscale);
		tscale=0;
	}
	do {
		frac1=rzero/mindist;
		fprintf(stderr,"h=%c%s:%.9f\n",prog[0],prog[1]=='c'?"c":"",frac1);
		if(moviecount)movie(a,mm,n);
		setbias(a,mm,n);
		potwilde(prog,a,mm,n);
		vvv=packdist(a,mm,n,0);
		fprintf(stderr,"ot= %.12f\n",CLN(vvv));
		setrzero(a,mm,n);
		if(sflag2)flimit=flimit*sflag2;
		else flimit=flimit*1.25;
		if(flimit>slimit)flimit=slimit;
		limit=flimit;
		pothole*=fflag;
		potwell*=fflag;
		if(quitflag)break;
	} while(rzero<=frac2*mindist);
	return packdist(a,mm,n,0);
}

popt(s,c,a1,a2)
char *s;
double *a1,*a2;
{
	double dummy;
	if(a1==0)a1= &dummy;
	if(a2==0)a2= &dummy;
	while(*s&&*s!=c)s++;
	if(*s==0)return 0;
	if(*++s=='-'||*s=='.'||*s>='0'&&*s<='9')*a1=atof(s);
	else *a1=0;
	while(*s&&*s!=','&&(*s=='.'||*s=='-'||*s>='0'&&*s<='9'))s++;
	if(*s==',')*a2=atof(s+1);
	else *a2=0;
	return 1;
}

double diameter(a,mm,n)
double *a;
{
	int i,j,k;
	double dsq,dsqmax,e;
	dsqmax=0;
	for(k=0; k<n; k++)for(j=k+1; j<n; j++) {
		dsq=0;
		for(i=0; i<mm; i++) {
			e=a[k*mm+i]-a[j*mm+i];
			dsq+=e*e;
		}
		if(dsq>dsqmax)dsqmax=dsq;
	}
	return sqrt(dsqmax);
}

potwilde(prog,a,mm,n)
double *a;
char *prog;
{
		if(prog[1]=='c')uwilde(a,mm,n,upotential);
		else wilde(a,mm,n,potential);
}
double rmsdiameter(a,mm,n)
double *a;
{
	double sum,e;
	int i,j,k;
	sum=0;
	for(k=0; k<n; k++)for(j=k+1; j<n; j++) {
		for(i=0; i<mm; i++) {
			e=a[k*mm+i]-a[j*mm+i];
			sum+=e*e;
		}
	}
	return sqrt(sum/((n*(n-1))/2));
}

mediancount(a,mm,n,g,gx,val)
double *a,*g,*gx,val;
{
	int i,j,k;
	int count=0;
	double sum;
fprintf(stderr,"mediancnt val=%e ",val);
	for(k=0; k<n; k++)for(j=k+1; j<n; j++) {
		sum=0;
		for(i=0; i<mm; i++)sum+=(a[k*mm+i]-a[j*mm+i])*(g[k*mm+i]-g[j*mm+i]+val*(gx[k*mm+i]-gx[j*mm+i]));
		if(sum<0)count++;
	}
fprintf(stderr,"count=%d\n",count);
	if(count>(n*(n-1))/4)return 1;
	return 0;
}

double median(a,mm,n,g,gx)
double *a,*g,*gx;
{
	int i,j,k;
	int z;
	double x,xl,xu;
	z=mediancount(a,mm,n,g,gx,0.);
	for(x= -1; mediancount(a,mm,n,g,gx,x)==z; x*=2)if(x<-1e30) {
		fprintf(stderr,"can't establish median!\n");
		exit(1);
	}
	if(x== -1) {
		for(x= -.5; mediancount(a,mm,n,g,gx,x)!=z; x/=2);
		xl=x*2;
		xu=x;
	}
	else {
		xl=x;
		xu=x/2;
	}
	for(k=0; k<10; k++) {
		x=.5*(xl+xu);
		if(mediancount(a,mm,n,g,gx,x)!=z)xl=x;
		else xu=x;
	}
	return x;
}

potscale(f,a,mm,n,ah,aw)
double (*f)();
double *a,*ah,*aw;
{
	int i,j,k;
	extern double rzero,potwell,pothole;
	double frac,dia;
	int mn=mm*n;
	double *g,*gh,*b;
	b=(double*)malloc(3*mm*n*sizeof*b);
	if(b==0)fprintf(stderr,"can't malloc potscale\n"),exit(1);
	g=b+mm*n;
	gh=g+mm*n;
	dia=rmsdiameter(a,mm,n);
	if(dia>2)frac=1/dia; else frac=.5;
fprintf(stderr,"dia=%f frac=%f\n",dia,frac);
	for(i=0; i<mm; i++)g[i]=0;
	for(k=0; k<n; k++)for(i=0; i<mm; i++)g[i]+=a[k*mm+i];
	for(i=0; i<mm; i++)g[i]/=n;
	for(k=0; k<n; k++)for(i=0; i<mm; i++)b[k*mm+i]=frac*(a[k*mm+i]-g[i])+g[i];
	rzero=0;
	potwell=0;
	pothole=0;
	setbias(b,mm,n);
	(*f)(b,mm,n,0); (*f)(b,mm,n,g);
	potwell=0;
	pothole=1;
	setbias(b,mm,n);
	(*f)(b,mm,n,0); (*f)(b,mm,n,gh);
	for(i=0; i<mn; i++)gh[i]-=g[i];
	*ah=median(b,mm,n,g,gh);
	pothole=0;
	potwell=1;
	setbias(b,mm,n);
	(*f)(b,mm,n,0); (*f)(b,mm,n,gh);
	for(i=0; i<mn; i++)gh[i]-=g[i];
	*aw=median(b,mm,n,g,gh);
	free(b);
}

dsort(a,b) double *a,*b; { if(*a>*b)return 1; if(*a<*b) return -1; return 0;}

char *unprime(s)
char *s;
{
	return s;
}

double xcd4(a,n,trace,temperature,iter,fade)
double *a,(*trace)(),temperature,fade;
{
	int i,j,k;
	int ii,kk;
	double vvv,v;
	fade=exp(log(fade)/iter);
	if(ANYDISCRETE==0) {
		vvv=(*trace)(a,m,n,0);
		fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
		return vvv;
	}
	while(--iter>=0) {
		fprintf(STDOUT,"h=xcd4/%.6f\n",temperature);
		permrowcol(n);
		for(kk=USEUSED; kk<n; kk++) {
			k=row[kk];
			for(i=0; i<m; i++)coldone[i]=0;
			for(ii=0; ii<m; ii++) {
				i=col[ii];
				if(ndiscrete[i]==0)continue;
				if(CHOOSE&&nchosen&&cchosen[i]) {
					int l,lbest;
					if(coldone[i])continue;
					for(j=0; j<nchosen; j++)if(chosen[j*m+i])break;
					for(l=0; l<m; l++)if(chosen[j*m+l]) {
						a[k*m+l]= -1;
						coldone[l]=1;
					}
					v=(*trace)(a,m,n,0);
					lbest= -1;
					for(l=0; l<m; l++)if(chosen[j*m+l]) {
						a[k*m+l]=1;
						vvv=(*trace)(a,m,n,0);
						if(bettertemp(temperature,vvv,v)) {
							v=vvv;
							lbest=l;
						}
						a[k*m+l]= -1;
					}
					if(lbest>=0)a[k*m+lbest]=1;
					continue;
				}
				for(j=1; j<ndiscrete[i]-1; j++) {
					if(discrete[i][j]>=a[k*m+i])break;
				}
				if(a[k*m+i]==discrete[i][j]&&j<ndiscrete[i]-1&&unif()<.5)j++;
				a[k*m+i]=discrete[i][j]; vvv=(*trace)(a,m,n,0);
				a[k*m+i]=discrete[i][j-1]; v=(*trace)(a,m,n,0);
				if(bettertemp(temperature,vvv,v)) {
					a[k*m+i]=discrete[i][j];
					v=vvv;
				}
				fprintf(STDOUT,"ot=%.6f\n",CLN(v));
				fflush(STDOUT);
				if(quit(),quitflag) {
					return -1;
				}
			}
		}
		temperature*=fade;
	}
	vvv=(*trace)(a,m,n,0);
	fprintf(STDOUT,"ot=%.6f\n",CLN(vvv));
	return vvv;
}

bettertemp(temperature,v1,v2)
double v1,v2,temperature;
{
	if(v1<=0)return 0;
	if(v2<=0)return 1;
	return unif()<1./(1.+exp((v1-v2)/temperature));
}
