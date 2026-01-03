#include "./Mheader.h"
progregrad(f)
FILE *f;
{
	int i,j,k,l,m,n;
	struct symtab *st;
	if(useused) {
		fprintf(f,"if(");
		usecond(f,1);
		fprintf(f,") {\n");
		for(i=0; i<npr; i++)fprintf(f,"\tG(%d)=0;\n",i);
		fprintf(f,"}\nelse {\n");
	}
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(st->index<0)continue;
		if(st->index>=npr)continue;
		switch(st->type) {
		case DISCTXT:
		case DISCNUM:
			if(discrunif()==0)continue;
		case RANGE:
			j=st->index;
			fprintf(f,"{ static double _d;\n");
			fprintf(f,"\t_d=1.-DIST;\n");
			fprintf(f,"\tif(A(%d)>_d&&G(%d)>0)G(%d)*=1e-10;\n",
				j,j,j);
			fprintf(f,"\telse if(A(%d)<-_d&&G(%d)<0)G(%d)*=1e-10;\n",
				j,j,j);
			fprintf(f,"\n}\n");
			continue;
		case SPHERE:
			for(i=0; i<st->nsphere; i++) {
				if(st->sphere[i]-symtab<k)break;
			}
			if(i<st->nsphere)continue;
			fprintf(f,"{static double _d,_f;\n");
			fprintf(f,"\t_d=");
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]-symtab;
				j=symtab[j].index;
				if(j<0)botch();
				if(i)fprintf(f,"+");
				fprintf(f,"A(%d)*A(%d)",j,j);
			}
			fprintf(f,";\n");
			fprintf(f,"\tif(_d>1.-DIST*2) {\n");
			fprintf(f,"\t\t_f=");
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]-symtab;
				j=symtab[j].index;
				if(i)fprintf(f,"+");
				fprintf(f,"A(%d)*G(%d)",j,j);
			}
			fprintf(f,";\n");
			fprintf(f,"\t\tif(_f>0) {\n\t\t\t_d=(1-1e-10)*_f;\n");
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]-symtab;
				j=symtab[j].index;
				fprintf(f,"\t\t\tG(%d)-=_d*A(%d);\n",
					j,j);
			}
			fprintf(f,"\t}\t}\n}\n");
			continue;
		}
	}
	if(useused)fprintf(f,"}\n");
}

dumpdiscr(f)
FILE *f;
{
	int i,j,k;
	struct symtab *st;
	int nd[NFIELDS];
	fprintf(f,"#define USEUSED %d\n",useused);
	for(i=0; i<npr; i++)nd[i]=0;
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(st->index<0||st->index>=npr)continue;
		if(st->type==DISCNUM||st->type==DISCTXT) {
			nd[st->index]=st->ndiscrete;
		}
	}
	for(i=0; i<npr; i++) {
		if(nd[i]==0)continue;
		fprintf(f,"static double discr%d[%d]={\n",i,nd[i]);
		for(k=0; k<nsymtab; k++) {
			st=symtab+k;
			if(st->index!=i)continue;
			if(st->type!=DISCNUM&&st->type!=DISCTXT)continue;
			for(j=0; j<st->ndiscrete; j++) {
				fprintf(f,"\t%.18e%s\n",
					st->discrete[j].val,
					j==st->ndiscrete-1?"":",");
			}
			fprintf(f,"};\n");
			break;
		}
	}
	if(npr==0) {
		fprintf(f,"static double *discrete[1]; static int ndiscrete[1];\n");
		goto xx;
	}
	fprintf(f,"static double *discrete[%d]={\n",npr);
	for(i=0; i<npr; i++) {
		if(nd[i]==0)fprintf(f,"\t0");
		else fprintf(f,"\tdiscr%d",i);
		if(i<npr-1)fprintf(f,",\n"); else fprintf(f,"\n");
	}
	fprintf(f,"};\n");
	fprintf(f,"static int ndiscrete[%d]={\n",npr);
	for(i=0; i<npr; i++) {
		fprintf(f,"\t%d",nd[i]);
		if(i==npr-1)fprintf(f,"\n"); else fprintf(f,",\n");
	}
	fprintf(f,"\n};\n");
xx:
	for(i=j=0; i<npr; i++)if(nd[i])j++;
	fprintf(f,"#define ANYDISCRETE %d\n",j);
	fprintf(f,"#define NPR %d\n",npr);
}
