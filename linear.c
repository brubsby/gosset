#define LINDEBUG 0
#define NONLIN 1e-15

struct symtab *newst();
struct lin {
	int nvar;
	double add;
	struct linlist {
		char *val;
		double mul;
	} *v;
} zlin;

struct lin *getlin()
{
	struct lin *p;
	p=(struct lin*)qmalloc(sizeof*p);
	p->v=0;
	p->nvar=0;
	p->add=0;
	return p;
}

freelin(p)
struct lin *p;
{
	int i;
	if(p) {
		for(i=0; i<p->nvar; i++)if(p->v[i].val)free(p->v[i].val);
		if(p->v)free(p->v);
		free(p);
	}
}

linvar(t,a)
struct lin *a;
struct t *t;
{
	struct linlist *ll;
	int i;
	struct symtab *st;
	if(t==0)return 0;
	if(t->op==VARIABLE) {
		st=lookup(t->val);
		if(st==0||st->type!=VALUE) {
			for(i=0; i<a->nvar; i++) {
				if(strcmp(t->val,a->v[i].val)==0)break;
			}
			if(i==a->nvar) {
				ll=(struct linlist*)qmalloc((i+1)*sizeof*ll);
				for(i=0; i<a->nvar; i++)ll[i]=a->v[i];
				if(a->v)free(a->v);
				a->nvar++;
				a->v=ll;
				a->v[i].val=STRDUP(t->val);
				a->v[i].mul=0;
				if(LINDEBUG)fprintf(STDOUT,"linvar %s\n",t->val);
			}
		}
	}
	linvar(t->left,a);
	if(t->op==EQ&&t->right->op==VARIABLE&&lookup(t->right->val)==0
		&&(parsecmd&SYNONYM)) {
		if(t->left->op==VARIABLE)return a->nvar;
	}
	linvar(t->right,a);
	return a->nvar;
}

fixed(t)
struct t *t;
{
	struct symtab *st;
	if(t==0)return 1;
	if(t->op==EQ&&t->right->op==VARIABLE&&lookup(t->right->val)==0
		&&(parsecmd|SYNONYM)) {
		if(t->left->op==VARIABLE)return fixed(t->left);
	}
	if(t->op==VARIABLE) {
		st=lookup(t->val);
		if(st==0||st->type!=VALUE)return 0;
	}
	return fixed(t->left)&&fixed(t->right);
}

struct lin *linform(t)
struct t *t;
{
	struct lin *a;
	int i,j,k,l,n,ll;
	double norm,sum;
	struct symtab *st;
	a=getlin();
	linvar(t,a);
	n=a->nvar;
	for(i=0; i<n; i++) {
		st=lookup(a->v[i].val);
		if(st==0) {
			st=newst();
			st->name=STRDUP(a->v[i].val);
			st->type=LINFORM;
		}
		st->val=0;
	}
	a->add=evalt(t);
	for(i=0; i<n; i++) {
		st=lookup(a->v[i].val);
		st->val=1;
		a->v[i].mul=evalt(t)-a->add;
		st->val=0;
	}
	k=100;
	norm=a->add*a->add;
	if(!skiplinear)for(ll=0; ll<10; ll++) {
		for(i=0; i<n; i++)norm+=a->v[i].mul*a->v[i].mul;
		for(i=0; i<n; i++)for(j=0; j<n; j++) {
			st=lookup(a->v[i].val);
			st->val=k; k=(k*97)%983;
			st=lookup(a->v[j].val);
			st->val=k; k=(k*97)%983;
			sum=a->add-evalt(t);
			for(l=0; l<n; l++)sum+=a->v[l].mul*lookup(a->v[l].val)->val;
			if(sum*sum>NONLIN*norm) {
				diagnose("not a linear form","");
				goto xx;
			}
		}
	}
xx:
	for(i=0; i<n; i++)lookup(a->v[i].val)->val=0;
	for(i=0; i<n; i++) {
		st=lookup(a->v[i].val);
		if(st->type==LINFORM)clearst(st);
	}
	if(LINDEBUG) {
		fprintf(STDOUT,"linform %d vars add= %f\n",a->nvar,a->add);
		for(i=0; i<a->nvar; i++)fprintf(STDOUT,"\t%f %s\n",
			a->v[i].mul,a->v[i].val);
		dumpt(t);
		fprintf(STDOUT,"\n");
	}
	return a;
}

execequal(t)
struct t *t;
{
	struct symtab *st,u;
	struct lin *a;
	if(parsecmd==0)return;
	a=linform(t->left);
	if(a->nvar!=1) { freelin(a); return; }
	u=zsymtab;
	if(fixed(t->right)) {
		if((parsecmd&ASSIGN)==0) {
			freelin(a); return;
		}
		u.name=STRDUP(a->v[0].val);
		u.type=VALUE;
		u.val=evalt(t->right)-a->add;
		if(a->v[0].mul==0) {
			diagnose("division by zero",u.name);
			a->v[0].mul=1;
		}
		u.val/=a->v[0].mul;
		st=lookup(u.name);
		if(st) {
			if(st->longname||
				st->type!=u.type||
				st->val!=u.val) {
					diagnose("dupl. defn",u.name);
			}
			free(u.name);
			freelin(a); return;
		}
		{struct symtab *craybug; craybug=newst(); *craybug=u; }
		freelin(a); return;
	}
	if(parsecmd&SYNONYM) {
		if(t->right->op!=VARIABLE) { freelin(a); return; }
		u.name=STRDUP(a->v[0].val);
		u.longname=STRDUP(t->right->val);
		u.type=EXECEQUAL;
		st=lookup(u.name);
		if(st) {
			if(STRCMP(st->longname,u.longname)) {
				diagnose("dupl. defn",u.name);
			}
			free(u.name);
			free(u.longname);
			freelin(a); return;
		}
		{struct symtab *craybug; craybug=newst(); *craybug=u; }
		freelin(a); return;
	}
	freelin(a);
}
