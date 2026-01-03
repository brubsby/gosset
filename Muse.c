#include "./Mheader.h"
cuse()
{
	if(pass==0)useused++;
	return Void;
}

cstart()
{
	if(pass==0)startused++;
}

struct t *equote(s)
char *s;
{
	char *p;
	int i;
	struct t *t;
	struct symtab *st;
	s=STRDUP(s);
	for(p=s; *p&&*p!='"'; p++);
	if(*p==0)goto ret;
	if(p<=s||p[-1]!='=')goto ret;
	if(p[strlen(p)-1]!='"')goto ret;
	p[strlen(p)-1]=0;
	p[-1]=0;
	if(*++p==0)goto ret;
	st=lookup(s);
	if(st==0)goto ret;
	if(st->type!=DISCTXT)goto ret;
	for(i=0; i<st->ndiscrete; i++) {
		if(STRCMP(p,st->discrete[i].tag)==0)break;
	}
	if(i==st->ndiscrete)goto ret;
	t=gett();
	t->op=EQ; t->left=gett(); t->right=gett();
	t->left->op=VARIABLE; t->left->val=s;
	t->right->op=NUMBER; t->right->val=(char*)qmalloc(50);
	sprintf(t->right->val,"%.16e",st->discrete[i].val);
	return t;
ret:
	free(s);
	return 0;
}

proguse(ff)
FILE *ff;
{
	int i,j,k;
	for(i=k=0; i<2; i++)for(compline=0; compline<NLINES; compline++) {
		if(lines[compline]==0)continue;
		breakout(lines[compline]);
		if(STRCMP(f[0],i==0?"use":"start")!=0)continue;
		fprintf(ff,"\tcase %d:\n",k++);
		execuse(ff);
		fprintf(ff,"\t\tbreak;\n");
	}
	compline=NLINES;
}

execuse(ff)
FILE *ff;
{
	struct lin *a;
	struct t *t;
	int i,j,k,l;
	double val[NFIELDS],sum;
	struct symtab *st;
	for(k=0; k<nsymtab; k++)symtab[k].mark=0;
	parsecmd=0;
	for(k=1; f[k]; k++) {
		t=expr(f[k]);
		if(t==0)t=equote(f[k]);
		if(t==0||t->op!=EQ) {
			diagnose("illegal use expression",f[k]);
			if(t)freet(t);
			return Void;
		}
		if(t->left->op!=VARIABLE) {
			diagnose("left side must be variable",f[k]);
			freet(t);
			return Void;
		}
		st=lookup(t->left->val);
		if(st==0||!isvar(st)) {
			diagnose("left side must be variable",f[k]);
			freet(t);
			return Void;
		}
		a=linform(t->right); freet(t);
		if(a->nvar>0) {
			diagnose("right side must be constant expression",
				f[k]);
			freelin(a);
			return Void;
		}
		if(primedvar&&primed(st->name)) {
			diagnose("primed variables not allowed",f[k]);
			freelin(a);
			return Void;
		}
		st->val=a->add;
		st->mark=compline+1;
		freelin(a);
	}
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(!isvar(st))continue;
		if(primedvar&&primed(st->name))continue;
		if(st->index<0)continue;
		if(st->mark!=compline+1) {
			diagnose("no value for",st->name);
			return Void;
		}
		if(st->index>=npr)botch();
		if(st->type!=DISCTXT) {
			val[st->index]=(st->val-st->add)/st->mul;
		}
		else {
			val[st->index]=st->val;
		}
		fprintf(ff,"\t\tA(%d)= %.16e;\n",st->index,val[st->index]);
	}
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(st->index>=0)continue;
		if(st->mark!=compline+1)continue;
		if(!isvar(st))continue;
		if(primedvar&&primed(st->name))continue;
		if(st->wts==0)botch();
		sum=st->wts[npr+(primedvar?npr:0)];
		for(i=0; i<npr; i++)sum+=st->wts[i]*val[i];
		sum=sum*st->mul+st->add;
		if(sum>st->val+.001||sum<st->val-.001) {
			diagnose("inconsistent value fixed for",st->name);
			comperr--;
		}
	}
}
