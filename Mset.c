#include "./Mheader.h"
struct set *progset;

struct set *getset(pow,n)
int *pow;
{
	struct set *set;
	int i;
	set=(struct set*)qmalloc(sizeof*set);
	set->pow=(int*)qmalloc(n*npf*sizeof*set->pow);
	set->n=n;
	for(i=0; i<n*npf; i++)set->pow[i]=pow[i];
	free(pow);
	return set;
}

freeset(set)
struct set *set;
{
	free(set->pow);
	free(set);
}

struct set *dupset(u)
struct set *u;
{
	int *pow,i,n;
	struct set *emptyset();
	if(u==0) {
		fprintf(STDOUT,"dupset(0)\n");
		fprintf(STDOUT,"empty dup:\n");
		dumpst();
		fprintf(STDOUT,"end empty dup\n");
		fflush(STDOUT);
		abort();
	}
	n=u->n;
	pow=(int*)qmalloc(n*npf*sizeof*pow);
	for(i=0; i<n*npf; i++)pow[i]=u->pow[i];
	return getset(pow,n);
}

struct set *addset(u,v)
struct set *u,*v;
{
	struct set *set;
	int *pow;
	int i,j,k,l,m,n;
	n=u->n+v->n;
	pow=(int*)qmalloc(n*npf*sizeof*pow);
	for(i=0; i<u->n; i++)copyelement(pow+i*npf,u->pow+i*npf);
	for(k=0; k<v->n; k++) {
		for(l=0; l<i; l++)if(eqset(pow+l*npf,v->pow+k*npf))break;
		if(l==i) {
			copyelement(pow+i*npf,v->pow+k*npf);
			i++;
		}
	}
	freeset(u); freeset(v);
	return getset(pow,i);
}

copyelement(a,b)
int *a,*b;
{
	int i;
	for(i=0; i<npf; i++)a[i]=b[i];
}

eqset(a,b)
int *a,*b;
{
	int i;
	for(i=0; i<npf; i++)if(a[i]!=b[i])return 0;
	return 1;
}

struct set *subset(u,v)
struct set *u,*v;
{
	struct set *set;
	int *pow;
	int i,j,k,l,m,n;
	n=u->n;
	pow=(int*)qmalloc(n*npf*sizeof*pow);
	m=0;
	for(i=0; i<u->n; i++) {
		for(j=0; j<v->n; j++)if(eqset(u->pow+i*npf,v->pow+j*npf))
			break;
		if(j<v->n)continue;
		copyelement(pow+m*npf,u->pow+i*npf);
		m++;
	}
	freeset(u); freeset(v);
	return getset(pow,m);
}

struct set *mulset(u,v)
struct set *u,*v;
{
	struct set *set;
	int *pow;
	int i,j,k,l,m,n;
	n=u->n*v->n;
	pow=(int*)qmalloc(n*npf*sizeof*pow);
	m=0;
	for(i=0; i<u->n; i++) {
		for(j=0; j<v->n; j++) {
			for(k=0; k<npf; k++) {
				pow[m*npf+k]=u->pow[i*npf+k]+
						v->pow[j*npf+k];
			}
			for(k=0; k<m; k++)if(eqset(pow+m*npf,pow+k*npf))
				break;
			if(k==m)m++;
		}
	}
	freeset(u); freeset(v);
	return getset(pow,m);
}

struct set *emptyset()
{
	struct set *set;
	set=(struct set*)qmalloc(sizeof*set);
	set->pow=(int*)qmalloc(0);
	set->n=0;
	return set;
}

struct set *constset()
{
	struct set *set;
	int i;
	set=(struct set*)qmalloc(sizeof*set);
	set->pow=(int*)qmalloc(npf*sizeof*set->pow);
	for(i=0; i<npf; i++)set->pow[i]=0;
	set->n=1;
	return set;
}

struct set *setset(i)
{
	struct set *set;
	set=constset();
	set->pow[i]=1;
	return set;
}

struct set *evalset(t)
struct t *t;
{
	struct set *set;
	double d;
	struct symtab *st,u;
	int i,j,k;
	if(EVALDEBUG) {
		fprintf(STDOUT,"evalset(");
		dumpt(t);
		fprintf(STDOUT,"\n");
	}
	if(t==0)return emptyset();
	switch(t->op) {
	case MULOP:
		return mulset(evalset(t->left),evalset(t->right));
	case ADDOP:
		return addset(evalset(t->left),evalset(t->right));
	case SUBOP:
		return subset(evalset(t->left),evalset(t->right));
	case EXPOP:
		d=evalt(t->right);
		i=d;
		if(NZ(d-i)||NZ(i-d)||d<-SMALL||i>99) {
			diagnose("bad exponent in set operation","");
			return emptyset();
		}
		if(i==0)return constset();
		set=evalset(t->left);
		for(k=1; k<i; k++)set=mulset(evalset(t->left),set);
		return set;
	case NUMBER:
		if(NZ(atof(t->val)))return constset();
		return emptyset();
	case VARIABLE:
		st=lookup(t->val);
		if(st==0) {
			diagnose("undefined set or variable",t->val);
			return emptyset();
		}
		if(st->type==SET)return dupset(st->set);
		if(isvar(st))return dupset(st->set);
		if(st->type==VALUE)return constset();
		diagnose("illegal name in set-expression",t->val);
		return emptyset();
	case EQ:
		if(t->left->op!=VARIABLE) {
			diagnose("bad set assignment","");
			return emptyset();
		}
		u=zsymtab;
		u.name=STRDUP(t->left->val);
		u.type=SET;
		u.set=evalset(t->right);
		st=lookup(t->left->val);
		if(st) {
			if(st->type!=u.type)goto dup;
			if(st->set->n!=u.set->n)goto dup;
			set=addset(u.set,st->set);
			if(set->n>u.set->n) {
				freeset(set);
				goto dup;
			}
			free(u.name);
			return u.set;
		dup:
			diagnose("duplicate definition for",st->name);
			free(u.name);
			return u.set;
		}
		{struct symtab *craybug; craybug=newst(); *craybug=u; }
		return dupset(u.set);
	case CALL:
		for(i=0; i<nfuncts; i++)
			if(sametree(t,functs[i].tf))return setset(i+npr);
		fprintf(STDOUT,"missing call botch %s\n",t->left->val);
		EXIT(1);
	default:
		diagnose("undefined set operation","");
		return emptyset();
	}
}

gensets()
{
	struct set *set,*set2;
	int *pow;
	int i,j,k;
	char *s; struct symtab *st;
	for(k=0; k<nsymtab; k++) {
		if(!isvar(symtab+k))continue;
		st=symtab+k;
		if(primedvar&&!primed(st->name)) {
			s=prime(STRDUP(st->name));
			st=lookup(s);
			free(s);
			if(st==0)botch();
		}
		if(st->index>=0) {
			set=constset();
			set->pow[st->index]=1;
			if(0&&NZ(st->add)) {
				set=addset(set,constset());
			}
		}
		else {
			set=constset();
			i=0;
			for(j=0; j<npr; j++) {
				if(NZ(st->wts[j])) {
					if(i++==0) {
						set->pow[j]=1;
						continue;
					}
					set2=constset();
					set2->pow[j]=1;
					set=addset(set,set2);
				}
			}
			if(i==0&&!NZ(st->wts[npr])) {
				set->n=0;
			}
		}
		symtab[k].set=set;
	}
}

dumpset(u)
struct set *u;
{
	int i,j;
	fprintf(STDOUT,"\tset.n=%d\n",u->n);
	for(i=0; i<u->n; i++) {
		fprintf(STDOUT," ");
		for(j=0; j<npf; j++)fprintf(STDOUT,"%d",u->pow[i*npf+j]);
	}
	fprintf(STDOUT,"\n");
}

cset()
{
	int i,j,k;
	struct t *t;
	if(pass==PASSFUNCT)countfunct();
	if(pass!=PASSSET)return Void;
	parsecmd=0;
	for(k=1; f[k]; k++) {
		functok=1;
		t=expr(f[k]);
		functok=0;
		if(t==0) {
			diagnose("can't parse expression",f[k]);
			return Void;
		}
		freeset(evalset(t));
		freet(t);
	}
}

setle(a,b)
int *a,*b;
{
	int i,j,k;
	for(k=j=i=0; i<npf; i++) {
		j+=a[i];
		k+=b[i];
	}
	if(j<k)return -1;
	if(j>k)return 1;
	for(i=0; i<npf; i++) {
		if(a[i]>b[i])return -1;
		if(a[i]<b[i])return 1;
	}
	return 0;
}

sortset(u)
struct set *u;
{
	qsort(u->pow,u->n,sizeof u->pow[0]*npf,setle);
}

countfunct()
{
	int k;
	struct t *t;
	parsecmd=0;
	for(k=1; f[k]; k++) {
		functok=1;
		t=expr(f[k]);
		functok=0;
		addfunct(t);
		freet(t);
	}
}

addfunct(t)
struct t *t;
{
	struct t *p;
	int i;
	if(!t)return Void;
	if(t->op==CALL) {
		for(i=0; i<nfuncts; i++)if(sametree(t,functs[i].tf))break;
		if(i==nfuncts) {
			if(!functs)functs=(struct tf*)malloc(sizeof*functs);
			else functs=(struct tf*)realloc(functs,(nfuncts+1)*sizeof*functs);
			functs[nfuncts++].tf=duptree(t);
		}
	}
	addfunct(t->left);
	addfunct(t->right);
}
