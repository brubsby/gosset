/* this program sets up moments.h file for pure mixture
   with quadratic model.

	if SHIFTCUBE is zero then it's on 0,1, otherwise on -1,1
	a.out 5 > moments.h    (for 5 dimensions)
*/
/* more:
	a.out 5 clq   does constant linear and quadratic terms  c,l,q
*/
#define SHIFTCUBE 1
#include <stdio.h>
#include <math.h>
#if SHIFTCUBE
#define A (-1.0)
#define MUL (2.0)
#else
#define A (0.0)
#define MUL (1.0)
#endif
#define MAXDEG 4
#define MAX 28
double fact[MAX],dfact[MAXDEG+1];
int qt=1,lt=1,ct=1;
setup() {
	int i;
	fact[0]=dfact[0]=1;
	for(i=1; i<MAX; i++) {
		fact[i]=i*fact[i-1];
	}
	for(i=1; i<=4; i++) {
		dfact[i]=MUL*i*dfact[i-1];
	}
}
double shiftmom(p,m,x)
int *p;
{
	int i,ps,s;
	double sum,a;
skip:
	if(!SHIFTCUBE||x>=m) {
		for(i=s=0; i<m; i++)s+=p[i];
		sum=fact[m]/fact[s+m];
		for(i=0; i<m; i++)sum*=dfact[p[i]];
		return sum;
	}
	ps=p[x];
	if(ps==0) {
		x++;
		goto skip;
	}
	a=1;
	sum=shiftmom(p,m,x+1);
	i=0;
	while(p[x]>=1) {
		a*=(A*p[x]--)/++i;
		sum+=a*shiftmom(p,m,x+1);
	}
	p[x]=ps;
	return sum;
}
zmom(a,m)
double *a;
{
	int i,j,k,n,mm;
	int *p,*q,s;
	mm=1+m+(m*(m+1))/2;
	p=(int*)malloc(m*(mm+1)*sizeof*p);
	q=p+mm*m;
	for(i=0; i<mm*m; i++)p[i]=0;
	for(i=0; i<m; i++)p[m+i*m+i]=1;
	n=m*(m+1);
	for(k=0; k<m; k++)for(j=k; j<m; j++)for(i=0; i<m; i++)
		p[n++]=(i==j)+(i==k);
	for(k=0; k<mm; k++)for(j=k; j<mm; j++) {
		for(i=0; i<m; i++)q[i]=p[k*m+i]+p[j*m+i];
		a[k*mm+j]=a[j*mm+k]=shiftmom(q,m,0);
	}
	free(p);
}
main(ac,av)
char *av[];
{
	int i,j,k,m,mm;
	double *a;
	setup();
	if(ac>1)m=atoi(av[1]);
	else m=2;
	if(ac>2) {
		qt=lt=ct=0;
		for(i=0; av[2][i]; i++) {
			if(av[2][i]=='q')qt=1;
			else if(av[2][i]=='l')lt=1;
			else if(av[2][i]=='c')ct=1;
			else if(av[2][i]=='-')continue;
			else fprintf(stderr,"illegal option %c use qlc\n",av[2][i]),
				exit(1);
		}
	}
	mm=1+m+(m*(m+1))/2;
	a=(double*)malloc(mm*mm*sizeof*a);
	zmom(a,m);
	printf("#define SAMPLES 0\n");
	printf("#define MOM %d\n",ct+m*lt+((m*(m+1))/2)*qt);
	printf("#define K %d\n",m);
	printf("#define M %d\n",m);
	printf("double mcmom[MOM][MOM]={\n");
	for(i=0; i<mm; i++) {
#define USE(i) ((i==0&&ct)||(i>=1&&i<=m&&lt)||(i>m&&qt))
		if(!USE(i))continue;
		printf("{");
		for(j=0; j<mm; j++)if(USE(j))printf("%.15e%s",a[i*mm+j],
			j==(qt?mm-1:lt?m:0)?"}":",");
		if(i==mm-1)printf("\n"); else printf(",\n");
	}
	printf("};\n");
}
