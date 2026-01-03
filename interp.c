#define INTEGRATE 1
#define MOMENTS 0
int fieldmin=1; /* minimum fieldwidth for a column */
int precision=4;  /* digits after decimal for O(1) values */
int informat=0;   /* if !=0 print as acceptable input instead of table */
int start=0;
int invert;
char *options[] = {
	"interp options:",
	"-precision [digits after decimal for O(1) number]",
	"-fieldmin [min fieldwidth for columns]",
	"-use [linenumber]   write solution in 'use' format",
	"-start [linenumber] write solution in 'start' format",
	"-invert 1 write internal variables from interp output",
0};
#include "./interp.h"
#include <stdio.h>
#include <ctype.h>
#include "./math.h"
double atof();
char *center(s,n,over)
char *s;
{
	char *p;
	int i,j,k;
	if(s==0)s="";
	if(strlen(s)>n)p=(char*)malloc((strlen(s)+1)*sizeof*p);
	else p=(char*)malloc((n+1)*sizeof*p);
	if(p==0) {
		printf("malloc failed\n");
		exit(1);
	}
	while(*s==' ')s++;
	for(i=0; s[i]&&s[i]!=' '; i++)p[i]=s[i];
	p[i]=0;
	s=p;
	k=strlen(s);
	if(k>n)k=n;
	p=(char*)malloc((n+1)*sizeof*p);
	if(p==0) {
		fprintf(stderr,"malloc failed2\n");
		exit(1);
	}
	j=over-(k+1)/2;
	if(j<0)j=0;
	if(j+k>n)j=n-k;
	for(i=0; i<j; i++)p[i]=' ';
	for(i=0; i<k; i++)p[i+j]=s[i];
	for(i+=j; i<n; i++)p[i]=' ';
	p[i]=0;
	return p;
}

STRLEN(s)
char *s;
{
	if(s==0)return 0;
	return strlen(s);
}
#define strlen(x) STRLEN(x)
ip(v)
double v;
{
	double sum;
	sum=v;
	if(sum<0)sum= -sum;
	sum=(int)sum;
	if(sum<=0)sum=1;
	return log(sum+1e-10)/log(10.)+1+(v<0?1:0);
}
/* some compilers don't allow these on the stack in main. make global. */
char fmt[1000][20];
double data[1000],datal[1000],datah[1000];

main(ac,av)
char *av[];
{
	int prec[1000],maxf[1000];
	int run;
	int w;
	double sum;
	char in[1024];
	int i,j,k;
	int KK;
	FILE *f;
	double x[NW-1 +1];
	double max;
	int nc;
	char *sc[1000];
	char infmt[20];
	k=1<<30;
	while((ac>2&&av[1][0]=='-')||(ac>1&&strcmp(av[1],"-?")==0)) {
		if(strcmp(av[1],"-precision")==0) {
			precision=atoi(av[2]);
		}
		else if(strcmp(av[1],"-fieldmin")==0) {
			fieldmin=atoi(av[2]);
		}
		else if(strcmp(av[1],"-informat")==0
			||strcmp(av[1],"-use")==0) {
			if(atoi(av[2]))informat=atoi(av[2]);
		}
		else if(strcmp(av[1],"-start")==0) {
			if(atoi(av[2])) {
				informat=atoi(av[2]);
				start=1;
			}
		}
		else if(strcmp(av[1],"-?")==0) {
			for(i=0; options[i]; i++)printf("%s\n",options[i]);
			exit(0);
		}
		else if(strcmp(av[1],"-invert")==0) {
			invert=atoi(av[2]);
		}
		else {
			fprintf(stderr,"illegal option %s\n",av[1]);
			exit(1);
		}
		ac-=2; av+=2;
	}
	if(invert)invfile(ac,av);
	sprintf(infmt," %%s=%%.%de",precision);
	nc=0;
#define CONSTRAINT(v) if(informat==0)do { if(nc==0)printf("\n"); printf("#%d:%s\n",nc+1,CNAME); sc[nc]=(char*)malloc(sizeof*sc[nc]*(strlen(CNAME)+1)); sprintf(sc[nc],"#%d",nc+1); nc++;} while(0)
#define GRADIENT(a,b)
#include "./constraint.h"
#undef CONSTRAINT
	for(KK=1; KK<ac; KK++) {
		if(informat==0)printf("\n%s\n",av[KK]);
		f=fopen(av[KK],"r");
		if(f==0) {
			fprintf(stderr,"can't open %s\n",av[KK]);
			continue;
		}

		if(informat==0){
		for(run=1;;run++) {
			for(i=0; i<NW-1; i++) {
				if(fgets(in,sizeof in,f)==0)goto yy;
				x[i]=atof(in);
			}
			for(i=0; i<NV; i++) {
				data[i]=v[i][NW-1];
				for(w=0; w<NW-1; w++)data[i]+=v[i][w]*x[w];
			}
#define A(i) x[i]
#define CONSTRAINT(v) data[i++]=v
#include "./constraint.h"
#undef A
#undef CONSTRAINT
			if(run==1) {
				for(j=0; j<i; j++)datal[j]=datah[j]=data[j];
			}
			for(j=0; j<i; j++) {
				if(data[j]<datal[j])datal[j]=data[j];
				if(data[j]>datah[j])datah[j]=data[j];
			}
		}
yy:
		fclose(f);
		f=fopen(av[KK],"r");
		if(f==0) {
			fprintf(stderr,"can't reopen %s\n",av[KK]);
			continue;
		}
		for(i=0; i<NV+nc; i++) {
			sum=datah[i]-datal[i];
			if(sum==0)sum=1;
			prec[i]=precision+.1-log(sum*.5)/log(10.);
			maxf[i]=1+prec[i]+(ip(datal[i])>ip(datah[i])?
				ip(datal[i]):ip(datah[i]));
			if(i<NV&&dtag[i]) {
				k=0;
				for(j=0; dtag[i][j]; j++)if(strlen(dtag[i][j])>k)k=strlen(dtag[i][j]);
				maxf[i]=k;
			}
			if(i<NV)maxf[i]=maxlen(maxf[i],dtag[i],s[i],t[i]);
			else maxf[i]=maxlen(maxf[i],sc[i-NV],"","");
			if(maxf[i]<fieldmin)maxf[i]=fieldmin;
			if(i<NV) {
				if(dtag[i]) {
					prec[i]=maxf[i]/2;
					for(j=0; dtag[i][j]; j++) {
						dtag[i][j]=center(dtag[i][j],maxf[i],maxf[i]-prec[i]);
					}
					sprintf(fmt[i],"%%s");
				}
				else {
					sprintf(fmt[i],"%%%d.%df",maxf[i],prec[i]);
				}
				s[i]=center(s[i],maxf[i],maxf[i]-prec[i]);
				t[i]=center(t[i],maxf[i],maxf[i]-prec[i]);
			}
			else {
				sprintf(fmt[i],"%%%d.%df",maxf[i],prec[i]);
				sc[i-NV]=center(sc[i-NV],maxf[i],maxf[i]-prec[i]);
			}
		}
		for(i=0; i<NV; i++)printf("%s%s",i==0?"":" ",s[i]);
		for(i=0; i<nc; i++)printf(" %s",sc[i]);
		printf("\n");
		for(i=0; i<NV; i++)printf("%s%s",i==0?"":" ",t[i]);
		printf("\n\n");
		}
		for(run=1;;run++) {
			if(NW-1<=0&&run>1)break;
			for(w=0; w<NW-1; w++) {
				if(fgets(in,sizeof in,f)==0)goto xx;
				x[w]=atof(in);
			}
			if(informat) {
				if(informat>0) {
					if(start==0)printf("%d use",informat++);
					else printf("%d start",informat++);
				}
				else {
					if(start==0)printf("use");
					else printf("start");
				}
				for(i=0; i<NV; i++) {
					sum=v[i][NW-1];
					for(w=0; w<NW-1; w++)sum+=v[i][w]*x[w];
					if(dtag[i]==0)printf(infmt,s[i],sum);
					else {
						int z;
						for(z=0; dtag[i][z]; z++);
						j=(sum+1)*(z-1)*.5+.5;
						if(j>=z||j<0)printf("???");
						else printf(" %s=\"%s\"",s[i],dtag[i][j]);
					}
				}
				printf("\n");
				continue;
			}
			for(i=0; i<NV; i++) {
				sum=v[i][NW-1];
				for(w=0; w<NW-1; w++)sum+=v[i][w]*x[w];
				if(i)printf(" ");
				pc(fmt[i],sum,dtag[i]);
			}
#define A(i) x[i]
#define CONSTRAINT(v) do {printf(" "); printf(fmt[i++],v);} while(0)
#include "./constraint.h"
			printf("\n");
		}
xx:
		if(w>0) {
			fprintf(stderr,"extra lines in input!\n");
			exit(1);
		}
		fclose(f);
	}
}

pc(fmt,v,p)
char *fmt;
double v;
char **p;
{
	int i,j,k;
	char *s;
	double a;
	if(p==0)printf(fmt,v);
	else {
		for(i=0; p[i]; i++);
		a=(v+1)*(i-1)*.5;
		j=a+.5;
		if(j>=i||j<0)printf(fmt,"???");
		else {
			if(j>a+.001||j<a-.001) {
				s=(char*)malloc(strlen(p[j])+1);
				strcpy(s,p[j]);
				k=strlen(s)-1;
				for(i=0; s[i]; i++)if(s[i]==' ')k=i;
				if(*s)s[k]='?';
				printf(fmt,s);
				free(s);
			}
			else printf(fmt,p[j]);
		}
	}
}
maxlen(a,t,u,v)
char *t,*u,*v;
{
	if(strlen(t)>a)a=strlen(t);
	if(strlen(u)>a)a=strlen(u);
	if(strlen(v)>a)a=strlen(v);
	return a;
}

#define NZ(x,tol) ((x)<-tol||(x)>tol)
invfile(ac,av)
char *av[];
{
	double var[NV],outvar[NW-1];
	double tol;
	FILE *f;
	int i,j,k,ifile,valid,line;
	char in[4096],*p;
	double sum;
	char fmt[128];
	sprintf(fmt,"%%.%df\n",precision);
	tol=exp(precision*log(.1));
	tol*=10;
	for(ifile=1; ifile<ac; ifile++) {
		valid=0;
		line=0;
		f=fopen(av[ifile],"r");
		if(f==0) {
			fprintf(stderr,"can't find %s\n",av[1]);
			continue;
		}
		while(fgets(in,sizeof in,f)) {
			++line;
			p=in;
			for(k=0; k<NV; k++) {
				while(*p==' ')p++;
				if(*p==0||*p=='\n')break;
				if(dtag[k]) {
					for(i=0; dtag[k][i]; i++) {
						for(j=0; dtag[k][i][j]; j++);
						if(strncmp(dtag[k][i],p,j))continue;
						if(p[j]!=' '&&p[j]!='\n')continue;
						break;
					}
					if(dtag[k][i]==0) {
						if(valid) {
							fprintf(stderr,"%s: point %d: invalid tag %s",av[ifile],line,p);
							goto newfile;
						}
						break;
					}
					for(j=i; dtag[k][j]; j++);
					var[k]=2*i/(j-1.)-1;
				}
				else {
					if(*p=='+')p++;
					if(*p!='-'&&(*p<'0'||*p>'9'))break;
					var[k]=atof(p);
				}
				while(*p&&*p!=' '&&*p!='\n')p++;
			}
			if(k<NV)continue;
			for(k=0; k<NW-1; k++) {
				for(i=0; i<NV; i++) {
					for(j=0; j<NW-1; j++) {
						if(k==j)continue;
						if(NZ(v[i][j],.0))break;
					}
					if(j<NW-1)continue;
					if(!NZ(v[i][k],.0))continue;
					outvar[k]=(var[i]-v[i][NW-1])/v[i][k];
					break;
				}
				if(i==NV) {
					fprintf(stderr,"%s: line %d: interp botch\n",av[ifile],line);
					goto newfile;
				}
			}
			for(k=0; k<NV; k++) {
				sum=v[k][NW-1];
				for(i=0; i<NW-1; i++)sum+=v[k][i]*outvar[i];
				if(0&&NZ(sum-var[k],tol)) {
					fprintf(stderr,"%s: point %d bad value\n",av[ifile],line);
				}
			}
			for(k=0; k<NW-1; k++)printf(fmt,outvar[k]);
			valid++;
		}
newfile:
		fclose(f);
	}
	exit(0);
}

