#include "./Mheader.h"
progrenorm(f)
FILE *f;
{
	int i,j,k,l,m,n;
	struct symtab *st;
	if(useused) {
		fprintf(f,"if(");
		usecond(f,0);
		fprintf(f,") {\n");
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
			fprintf(f,"if(A(%d)<-1)A(%d)= -1; else if(A(%d)>1)A(%d)=1;\n",st->index,st->index,st->index,st->index);
			continue;
		case SPHERE:
			for(i=0; i<st->nsphere; i++) {
				if(st->sphere[i]-symtab<k)break;
			}
			if(i<st->nsphere)continue;
			fprintf(f,"{static double _d;\n");
			fprintf(f,"\t_d=");
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]-symtab;
				j=symtab[j].index;
				if(j<0)botch();
				if(i)fprintf(f,"+");
				fprintf(f,"A(%d)*A(%d)",j,j);
			}
			fprintf(f,";\n");
			fprintf(f,"\tif(_d>1) {\n");
			fprintf(f,"\t\t_d=sqrt(_d);\n");
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]-symtab;
				j=symtab[j].index;
				fprintf(f,"\t\tA(%d)/=_d;\n",j);
			}
			fprintf(f,"\t}\n}\n");
			continue;
		}
	}
	if(useused)fprintf(f,"}\n");
}

usecond(f,flag)
FILE *f;
{
	if(flag)fprintf(f,"k<%d",useused);
	else fprintf(f,"k>=%d",useused);
}
